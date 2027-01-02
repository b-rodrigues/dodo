//! Core power/ciwidth methods for means, proportions, variances, correlations.

use std::collections::HashMap;

use crate::pss::common::*;
use crate::pss::math::*;
use crate::regression::{ln_gamma, nct_cdf};
use crate::pss::parse::{expand_combos, parse_numlist, Opt};
use crate::pss::result::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    SampleSize,
    Power,
    EffectSize,
}

pub fn mode_for(c: &Common) -> Mode {
    if c.compute.is_some() {
        return Mode::SampleSize;
    }
    if c.n.is_some() || c.n1.is_some() || c.n2.is_some() {
        if c.power_given {
            Mode::EffectSize
        } else {
            Mode::Power
        }
    } else {
        Mode::SampleSize
    }
}

pub fn effective_dir_upper(c: &Common, signed_effect: f64) -> bool {
    if c.direction_given {
        c.direction != "lower"
    } else {
        signed_effect >= 0.0
    }
}

fn power_from_t(
    delta_signed: f64,
    n: f64,
    df_factor: f64, // n - 1 for one-sample
    alpha: f64,
    onesided: bool,
    dir_upper: bool,
    noncentral: bool,
) -> f64 {
    let df = n - df_factor;
    if df <= 0.0 || n <= 0.0 {
        return 0.0;
    }
    if !noncentral {
        let z = if onesided {
            inv_normal(1.0 - alpha)
        } else {
            inv_normal(1.0 - alpha / 2.0)
        };
        let w = delta_signed * n.sqrt();
        if onesided {
            if dir_upper {
                norm_cdf(w - z)
            } else {
                norm_cdf(-w - z)
            }
        } else {
            (norm_cdf(w - z) + norm_cdf(-w - z)).clamp(0.0, 1.0)
        }
    } else {
        let ncp = delta_signed * n.sqrt();
        if onesided {
            let crit = t_inv(1.0 - alpha, df);
            if dir_upper {
                (1.0 - nct_cdf(df, ncp, crit)).clamp(0.0, 1.0)
            } else {
                nct_cdf(df, ncp, -crit).clamp(0.0, 1.0)
            }
        } else {
            let crit = t_inv(1.0 - alpha / 2.0, df);
            let hi = 1.0 - nct_cdf(df, ncp, crit);
            let lo = nct_cdf(df, ncp, -crit);
            (hi + lo).clamp(0.0, 1.0)
        }
    }
}

fn solve_n_one_sample<F: Fn(f64) -> f64>(
    power_fn: F,
    target: f64,
    nfractional: bool,
    min_n: f64,
    s: SolverOpts,
) -> Result<f64, String> {
    let lo = min_n;
    if power_fn(lo) >= target {
        return Ok(if nfractional { lo } else { lo.ceil() });
    }
    let mut hi = s.init.filter(|v| v.is_finite() && *v > min_n).unwrap_or(min_n + 10.0);
    while power_fn(hi) < target && hi < 1e8 {
        hi *= 2.0;
    }
    let root = solve_root_with(|n| power_fn(n) - target, lo, hi, s)?;
    if nfractional {
        Ok(root)
    } else {
        Ok(root.ceil())
    }
}

fn solve_delta_abs<F: Fn(f64) -> f64>(
    power_fn: F,
    target: f64,
    s: SolverOpts,
) -> Result<f64, String> {
    // power increases with delta (for two-sided/upper/lower with abs delta)
    let mut hi = 0.1;
    while power_fn(hi) < target && hi < 1e4 {
        hi *= 2.0;
    }
    let lo = 0.0;
    if power_fn(lo) >= target {
        return Ok(0.0);
    }
    solve_root_with(|d| power_fn(d) - target, lo, hi, s)
}

fn standard_dim(
    dims: &mut Vec<(String, Vec<f64>)>,
    name: &str,
    vals: &[f64],
    include: bool,
) {
    if include && vals.len() > 1 {
        dims.push((name.to_string(), vals.to_vec()));
    }
}

fn push_common_dims(
    c: &Common,
    mode: Mode,
    dims: &mut Vec<(String, Vec<f64>)>,
    two_sample: bool,
) {
    standard_dim(dims, "alpha", &c.alpha, c.alpha.len() > 1);
    match mode {
        Mode::SampleSize => {
            standard_dim(dims, "power", &c.power, c.power.len() > 1);
        }
        Mode::Power => {
            if let Some(ref n) = c.n {
                standard_dim(dims, "N", n, n.len() > 1);
            }
            if let Some(ref n) = c.n1 {
                standard_dim(dims, "N1_in", n, n.len() > 1);
            }
            if let Some(ref n) = c.n2 {
                standard_dim(dims, "N2_in", n, n.len() > 1);
            }
        }
        Mode::EffectSize => {
            standard_dim(dims, "power", &c.power, c.power.len() > 1);
            if let Some(ref n) = c.n {
                standard_dim(dims, "N", n, n.len() > 1);
            }
            if let Some(ref n) = c.n1 {
                standard_dim(dims, "N1_in", n, n.len() > 1);
            }
            if let Some(ref n) = c.n2 {
                standard_dim(dims, "N2_in", n, n.len() > 1);
            }
        }
    }
    if two_sample {
        standard_dim(dims, "nratio", &c.nratio, c.nratio.len() > 1);
    }
}

fn scenario_base(c: &Common, mode: Mode, two_sample: bool) -> HashMap<String, f64> {
    let mut base = HashMap::new();
    base.insert("alpha".into(), c.alpha[0]);
    base.insert("power".into(), c.power[0]);
    if two_sample {
        base.insert("nratio".into(), c.nratio[0]);
    }
    match mode {
        Mode::Power => {
            if let Some(ref n) = c.n {
                base.insert("N".into(), n[0]);
            }
            if let Some(ref n) = c.n1 {
                base.insert("N1_in".into(), n[0]);
            }
            if let Some(ref n) = c.n2 {
                base.insert("N2_in".into(), n[0]);
            }
        }
        Mode::EffectSize => {
            if let Some(ref n) = c.n {
                base.insert("N".into(), n[0]);
            }
            if let Some(ref n) = c.n1 {
                base.insert("N1_in".into(), n[0]);
            }
            if let Some(ref n) = c.n2 {
                base.insert("N2_in".into(), n[0]);
            }
        }
        _ => {}
    }
    base
}

fn split_n(n: f64, nratio: f64, nfractional: bool) -> (f64, f64, bool) {
    if nfractional {
        let n1 = n / (1.0 + nratio);
        let n2 = n - n1;
        (n1, n2, false)
    } else {
        let n1 = (n / (1.0 + nratio)).floor().max(1.0);
        let mut n2 = (nratio * n1).floor().max(1.0);
        if n >= 2.0 && n1 + n2 > n {
            n2 = (n - n1).floor().max(1.0);
        }
        let adjusted = (n1 + n2 - n).abs() > 1e-9;
        (n1, n2, adjusted)
    }
}

struct TwoSampleN {
    n1: f64,
    n2: f64,
    study_n: Option<f64>,
    study_n1: Option<f64>,
    study_n2: Option<f64>,
    adjusted: bool,
}

fn resolve_two_sample_n(
    sc: &HashMap<String, f64>,
    nratio: f64,
    nfractional: bool,
) -> Result<TwoSampleN, String> {
    if let Some(n) = sc.get("N").copied() {
        let (n1, n2, adjusted) = split_n(n, nratio, nfractional);
        Ok(TwoSampleN { n1, n2, study_n: Some(n), study_n1: None, study_n2: None, adjusted })
    } else if let Some(n1) = sc.get("N1_in").copied() {
        if let Some(n2) = sc.get("N2_in").copied() {
            Ok(TwoSampleN { n1, n2, study_n: Some(n1 + n2), study_n1: None, study_n2: None, adjusted: false })
        } else {
            let n2_raw = nratio * n1;
            if nfractional {
                Ok(TwoSampleN { n1, n2: n2_raw, study_n: None, study_n1: Some(n1), study_n2: None, adjusted: false })
            } else {
                let n2 = n2_raw.floor().max(1.0);
                let adjusted = (n2 - n2_raw).abs() > 1e-9;
                Ok(TwoSampleN { n1, n2, study_n: None, study_n1: Some(n1), study_n2: None, adjusted })
            }
        }
    } else if let Some(n2) = sc.get("N2_in").copied() {
        let n1_raw = n2 / nratio;
        if nfractional {
            Ok(TwoSampleN { n1: n1_raw, n2, study_n: None, study_n1: None, study_n2: Some(n2), adjusted: false })
        } else {
            let n1 = n1_raw.floor().max(1.0);
            let adjusted = (n1 - n1_raw).abs() > 1e-9;
            Ok(TwoSampleN { n1, n2, study_n: None, study_n1: None, study_n2: Some(n2), adjusted })
        }
    } else {
        Err("n() or n1() or n2() required".into())
    }
}

fn push_study_two_sample_n(
    study: &mut Vec<(String, f64)>,
    ts: &TwoSampleN,
    nratio: f64,
    nratio_given: bool,
) {
    if let Some(n_req) = ts.study_n {
        study.push(("N".into(), n_req));
        if !ts.adjusted {
            push_study_group_sizes(study, ts.n1, ts.n2);
        }
    } else if let Some(n1_req) = ts.study_n1 {
        study.push(("N1".into(), n1_req));
        if nratio_given || (nratio - 1.0).abs() > 1e-9 {
            study.push(("N2/N1".into(), nratio));
        }
        if !ts.adjusted {
            study.push(("N2".into(), ts.n2));
        }
    } else if let Some(n2_req) = ts.study_n2 {
        study.push(("N2".into(), n2_req));
        if nratio_given || (nratio - 1.0).abs() > 1e-9 {
            study.push(("N2/N1".into(), nratio));
        }
        if !ts.adjusted {
            study.push(("N1".into(), ts.n1));
        }
    }
}

fn push_actual_two_sample(row: &mut PssRow, n1: f64, n2: f64, adjusted: bool) {
    if adjusted {
        row.actual.push(("N".into(), n1 + n2));
        if (n1 - n2).abs() < 1e-9 {
            row.actual.push(("N per group".into(), n1));
        } else {
            row.actual.push(("N1".into(), n1));
            row.actual.push(("N2".into(), n2));
        }
    }
}

fn push_study_group_sizes(study: &mut Vec<(String, f64)>, n1: f64, n2: f64) {
    if (n1 - n2).abs() < 1e-9 {
        study.push(("N per group".into(), n1));
    } else {
        study.push(("N1".into(), n1));
        study.push(("N2".into(), n2));
    }
}

fn push_common_row_fields(row: &mut PssRow, alpha: f64, power: f64) {
    row.put("alpha", alpha);
    row.put("power", power);
    row.put("beta", 1.0 - power);
}

fn finish_meta(res: &mut PssResult, c: &Common, mode: Mode, columns: &[&str]) {
    c.apply_common(res);
    res.default_columns = columns.iter().map(|s| s.to_string()).collect();
    let _ = mode;
    res.supports_graph = true;
}

// ---------------------------------------------------------------------------
// power onemean
// ---------------------------------------------------------------------------

pub fn eval_onemean(
    args: &str,
    opts: &[Opt],
    c: &Common,
    cluster: bool,
) -> Result<PssResult, String> {
    let pos = parse_positional(args);
    if cluster {
        return eval_onemean_cluster(args, opts, c);
    }
    let mode = mode_for(c);
    let knownsd = has_opt_in(opts, &["knownsd"]);
    let sd_list = opt_f64_list(opts, &["sd"])?.unwrap_or_else(|| vec![1.0]);
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let fpc_list = opt_f64_list(opts, &["fpc"])?;
    let mut base_m0 = 0.0;
    let mut base_ma = None;
    if !pos.is_empty() {
        let first = parse_numlist(&pos[0])?;
        base_m0 = first[0];
    }
    if pos.len() >= 2 {
        let second = parse_numlist(&pos[1])?;
        base_ma = Some(second[0]);
    }
    let mut arg_dims: Vec<(String, Vec<f64>)> = Vec::new();
    if !pos.is_empty() {
        let v = parse_numlist(&pos[0])?;
        standard_dim(&mut arg_dims, "m0", &v, v.len() > 1);
    }
    if pos.len() >= 2 {
        let v = parse_numlist(&pos[1])?;
        standard_dim(&mut arg_dims, "ma", &v, v.len() > 1);
    }
    if let Some(ref d) = diff_list {
        standard_dim(&mut arg_dims, "diff", d, d.len() > 1);
    }
    standard_dim(&mut arg_dims, "sd", &sd_list, sd_list.len() > 1);
    if let Some(ref f) = fpc_list {
        standard_dim(&mut arg_dims, "fpc", f, f.len() > 1);
    }
    let mut dims = arg_dims;
    push_common_dims(c, mode, &mut dims, false);

    let mut base = scenario_base(c, mode, false);
    base.insert("m0".into(), base_m0);
    if let Some(ma) = base_ma {
        base.insert("ma".into(), ma);
    }
    if let Some(ref d) = diff_list {
        base.insert("diff".into(), d[0]);
    }
    base.insert("sd".into(), sd_list[0]);
    if let Some(ref f) = fpc_list {
        base.insert("fpc".into(), f[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        if knownsd { "z test" } else { "t test" },
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: m = m0 versus Ha: m != m0",
            (true, "lower") => "H0: m = m0 versus Ha: m < m0",
            (true, _) => "H0: m = m0 versus Ha: m > m0",
        },
        "onemean",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a one-sample mean test".into(),
        Mode::Power => "Estimated power for a one-sample mean test".into(),
        Mode::EffectSize => "Estimated target mean for a one-sample mean test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target mean:".into(),
    };
    if mode == Mode::EffectSize {
        res.hypothesis = match c.direction.as_str() {
            "lower" => "H0: m = m0 versus Ha: m != m0; ma < m0".into(),
            _ => "H0: m = m0 versus Ha: m != m0; ma > m0".into(),
        };
    }

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let m0 = sc["m0"];
        let sd = sc["sd"];
        let fpc_pop = sc.get("fpc").copied();
        let diff_opt = sc.get("diff").copied();
        let ma_in = sc.get("ma").copied();
        let n_in = sc.get("N").copied();
        let dir_upper = c.direction != "lower";
        let one = c.onesided;
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("m0", m0);
        row.put("sd", sd);
        if let Some(d) = diff_opt {
            row.put("diff", d);
        }
        if let Some(f) = fpc_pop {
            row.put("fpc", f);
        }
        let sd_at_n = |n: f64| -> f64 {
            if let Some(f) = fpc_pop {
                if f > 0.0 {
                    let rate = if f > 1.0 {
                        if n >= f {
                            1.0
                        } else {
                            n / f
                        }
                    } else {
                        f
                    };
                    return sd * (1.0 - rate).max(0.0).sqrt();
                }
            }
            sd
        };
        match mode {
            Mode::SampleSize => {
                let ma = ma_in.unwrap_or_else(|| m0 + diff_opt.unwrap_or(0.0));
                let delta = (ma - m0) / sd;
                if delta == 0.0 {
                    return Err("m0 and ma must differ".into());
                }
                let dir_u = effective_dir_upper(c, delta);
                if one && ((dir_u && delta < 0.0) || (!dir_u && delta > 0.0)) {
                    return Err("effect size direction disagrees with direction() option".into());
                }
                dir_tracker.record(dir_u);
                let power_fn = |n: f64| -> f64 {
                    let s = sd_at_n(n);
                    power_from_t(delta * sd / s, n, 1.0, alpha, one, dir_u, !knownsd)
                };
                let n = solve_n_one_sample(power_fn, power_t, c.nfractional, 2.0001, c.solver_opts())?;
                row.put("N", n);
                row.put("delta", delta);
                row.put("ma", ma);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), delta),
                    ("m0".into(), m0),
                    ("ma".into(), ma),
                ];
                if let Some(d) = diff_opt {
                    row.study.push(("diff".into(), d));
                }
                row.study.push(("sd".into(), sd));
                if let Some(f) = fpc_pop {
                    row.study.push(("fpc".into(), f));
                }
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![
                    ("N".into(), n),
                    ("delta".into(), delta),
                    ("ma".into(), ma),
                    ("m0".into(), m0),
                    ("sd".into(), sd),
                ];
                if knownsd {
                    row.r_scalars.push(("knownsd".into(), 1.0));
                }
            }
            Mode::Power => {
                let tot_n = n_in.unwrap_or(2.0);
                let ma = ma_in.unwrap_or_else(|| m0 + diff_opt.unwrap_or(0.0));
                let delta = (ma - m0) / sd;
                let dir_u = effective_dir_upper(c, delta);
                dir_tracker.record(dir_u);
                let s = sd_at_n(tot_n);
                let pw = power_from_t(delta * sd / s, tot_n, 1.0, alpha, one, dir_u, !knownsd);
                row.put("N", tot_n);
                row.put("delta", delta);
                row.put("ma", ma);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), tot_n),
                    ("delta".into(), delta),
                    ("m0".into(), m0),
                    ("ma".into(), ma),
                ];
                if let Some(d) = diff_opt {
                    row.study.push(("diff".into(), d));
                }
                row.study.push(("sd".into(), sd));
                if let Some(f) = fpc_pop {
                    row.study.push(("fpc".into(), f));
                }
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![
                    ("power".into(), pw),
                    ("N".into(), tot_n),
                    ("delta".into(), delta),
                    ("ma".into(), ma),
                ];
            }
            Mode::EffectSize => {
                let tot_n = n_in.unwrap_or(2.0);
                let s = sd_at_n(tot_n);
                let sign = if dir_upper { 1.0 } else { -1.0 };
                let d_abs = if knownsd {
                    let z = if one {
                        inv_normal(1.0 - alpha)
                    } else {
                        inv_normal(1.0 - alpha / 2.0)
                    };
                    let zb = inv_normal(power_t);
                    if one {
                        (z + zb) / tot_n.sqrt()
                    } else {
                        let guess = (z + zb) / tot_n.sqrt();
                        solve_delta_abs(
                            |d| power_from_t(d * sd / s, tot_n, 1.0, alpha, false, true, false),
                            power_t,
                            c.solver_opts(),
                        )
                        .unwrap_or(guess)
                    }
                } else {
                    solve_delta_abs(
                        |d| power_from_t(d * sd / s, tot_n, 1.0, alpha, one, true, true),
                        power_t,
                        c.solver_opts(),
                    )?
                };
                let delta = sign * d_abs;
                let ma = m0 + delta * sd;
                row.put("N", tot_n);
                row.put("delta", delta);
                row.put("ma", ma);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), tot_n),
                    ("m0".into(), m0),
                ];
                row.study.push(("sd".into(), sd));
                row.result = vec![("delta".into(), delta), ("ma".into(), ma)];
                row.r_scalars = vec![
                    ("delta".into(), delta),
                    ("ma".into(), ma),
                    ("N".into(), tot_n),
                ];
            }
        }
        res.rows.push(row);
    }
    let cols: Vec<&str> = if diff_list.is_some() {
        vec!["alpha", "power", "N", "delta", "m0", "ma", "diff", "sd", "fpc"]
    } else if fpc_list.is_some() {
        vec!["alpha", "power", "N", "delta", "m0", "ma", "sd", "fpc"]
    } else {
        vec!["alpha", "power", "N", "delta", "m0", "ma", "sd"]
    };
    let cols: Vec<&str> = cols
        .into_iter()
        .filter(|k| !(*k == "diff" && diff_list.is_none()) && !(*k == "fpc" && fpc_list.is_none()))
        .collect();
    if mode != Mode::EffectSize {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: m = m0 versus Ha: m != m0",
            "H0: m = m0 versus Ha: m > m0",
            "H0: m = m0 versus Ha: m < m0",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

fn eval_onemean_cluster(
    args: &str,
    opts: &[Opt],
    c: &Common,
) -> Result<PssResult, String> {
    let pos = parse_positional(args);
    let mut base_m0 = 0.0;
    let mut base_ma = None;
    if !pos.is_empty() {
        base_m0 = parse_numlist(&pos[0])?[0];
    }
    if pos.len() >= 2 {
        base_ma = Some(parse_numlist(&pos[1])?[0]);
    }
    let sd_list = opt_f64_list(opts, &["sd"])?.unwrap_or_else(|| vec![1.0]);
    let rho_list = opt_f64_list(opts, &["rho"])?.unwrap_or_else(|| vec![0.05]);
    let m_list = opt_f64_list(opts, &["m", "m1", "m2"])?;
    let k_list = opt_f64_list(opts, &["k", "k1", "k2"])?;
    let cv_list = opt_f64_list(opts, &["cvcluster"])?;
    let diff_list = opt_f64_list(opts, &["diff"])?;

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    if !pos.is_empty() {
        let v = parse_numlist(&pos[0])?;
        standard_dim(&mut dims, "m0", &v, v.len() > 1);
    }
    if pos.len() >= 2 {
        let v = parse_numlist(&pos[1])?;
        standard_dim(&mut dims, "ma", &v, v.len() > 1);
    }
    standard_dim(&mut dims, "sd", &sd_list, sd_list.len() > 1);
    standard_dim(&mut dims, "rho", &rho_list, rho_list.len() > 1);
    if let Some(ref v) = m_list {
        standard_dim(&mut dims, "M", v, v.len() > 1);
    }
    if let Some(ref v) = k_list {
        standard_dim(&mut dims, "K_in", v, v.len() > 1);
    }
    if let Some(ref v) = cv_list {
        standard_dim(&mut dims, "cvcluster", v, v.len() > 1);
    }
    if let Some(ref v) = diff_list {
        standard_dim(&mut dims, "diff", v, v.len() > 1);
    }
    let mode = if c.power_given && k_list.is_some() && (m_list.is_some() || c.n.is_some()) {
        Mode::EffectSize
    } else if k_list.is_some() && (m_list.is_some() || c.n.is_some()) {
        Mode::Power
    } else {
        Mode::SampleSize
    };
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    base.insert("m0".into(), base_m0);
    if let Some(ma) = base_ma {
        base.insert("ma".into(), ma);
    }
    base.insert("sd".into(), sd_list[0]);
    base.insert("rho".into(), rho_list[0]);
    if let Some(ref v) = m_list {
        base.insert("M".into(), v[0]);
    }
    if let Some(ref v) = k_list {
        base.insert("K_in".into(), v[0]);
    }
    if let Some(ref v) = cv_list {
        base.insert("cvcluster".into(), v[0]);
    }
    if let Some(ref v) = diff_list {
        base.insert("diff".into(), v[0]);
    }
    if let Some(ref v) = c.n {
        base.insert("N".into(), v[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);
    let have_m_in = m_list.is_some();
    let have_k_in = k_list.is_some();

    let mut res = base_result(
        "",
        "z test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: m = m0 versus Ha: m != m0",
            (true, "lower") => "H0: m = m0 versus Ha: m < m0",
            (true, _) => "H0: m = m0 versus Ha: m > m0",
        },
        "onemean",
    );
    res.crd = true;
    res.macros.push(("design".into(), "CRD".into()));
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a one-sample mean test in a CRD".into(),
        Mode::Power => "Estimated power for a one-sample mean test in a CRD".into(),
        Mode::EffectSize => "Estimated target mean for a one-sample mean test in a CRD".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated number of clusters:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target mean:".into(),
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let m0 = sc["m0"];
        let sd = sc["sd"];
        let rho = sc["rho"];
        let cv = sc.get("cvcluster").copied().unwrap_or(0.0);
        let m_in = sc.get("M").copied();
        let k_in = sc.get("K_in").copied();
        let n_in = sc.get("N").copied();
        let ma = sc.get("ma").copied().unwrap_or_else(|| m0 + sc.get("diff").copied().unwrap_or(0.0));
        let delta_raw = (ma - m0) / sd;
        let dir_u = effective_dir_upper(c, delta_raw);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let de = |m: f64| 1.0 + rho * (m - 1.0);
        let re = |m: f64| {
            if cv == 0.0 {
                1.0
            } else {
                let lam = rho * m / (rho * m + 1.0 - rho);
                1.0 - lam * (1.0 - lam) * cv * cv
            }
        };
        let zcrit = if c.onesided { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
        let power_z = |z_signed: f64| -> f64 {
            if c.onesided {
                if dir_u { norm_cdf(z_signed - zcrit) } else { norm_cdf(-z_signed - zcrit) }
            } else {
                (norm_cdf(z_signed - zcrit) + norm_cdf(-z_signed - zcrit)).clamp(0.0, 1.0)
            }
        };
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("m0", m0);
        row.put("sd", sd);
        row.put("rho", rho);
        if cv > 0.0 {
            row.put("cvcluster", cv);
        }
        row.put("delta", delta_raw);
        row.put("ma", ma);
        match mode {
            Mode::SampleSize => {
                if delta_raw.abs() < 1e-12 {
                    return Err("m0 and ma must differ".into());
                }
                if c.onesided && ((dir_u && delta_raw < 0.0) || (!dir_u && delta_raw > 0.0)) {
                    return Err("effect size direction disagrees with direction() option".into());
                }
                if let Some(m) = m_in {
                    // Solve for K given M
                    let delta_eff = delta_raw / (de(m) / re(m)).sqrt();
                    let power_fn = |k: f64| -> f64 {
                        let n = k * m;
                        power_z(delta_eff * n.sqrt())
                    };
                    let k = solve_n_one_sample(power_fn, power_t, c.nfractional, 2.0001, c.solver_opts())?;
                    let n = k * m;
                    row.put("K", k);
                    row.put("M", m);
                    row.put("N", n);
                    row.put("delta", delta_eff);
                    row.study = vec![
                        ("alpha".into(), alpha),
                        ("power".into(), power_t),
                        ("delta".into(), delta_eff),
                        ("m0".into(), m0),
                        ("ma".into(), ma),
                        ("sd".into(), sd),
                        ("rho".into(), rho),
                        ("M".into(), m),
                    ];
                    row.result = vec![("K".into(), k), ("M".into(), m), ("N".into(), n)];
                    row.r_scalars = vec![
                        ("K".into(), k),
                        ("M".into(), m),
                        ("N".into(), n),
                        ("delta".into(), delta_eff),
                    ];
                } else if let Some(k) = k_in {
                    // Solve for M
                    let power_fn = |m: f64| -> f64 {
                        let delta_eff = delta_raw / (de(m) / re(m)).sqrt();
                        let n = k * m;
                        power_z(delta_eff * n.sqrt())
                    };
                    let mut hi = 2.0;
                    while power_fn(hi) < power_t && hi < 1e8 {
                        hi *= 2.0;
                    }
                    let m_root = solve_root_with(|m| power_fn(m) - power_t, 1.0001, hi, c.solver_opts())?;
                    let m = if c.nfractional { m_root } else { m_root.ceil() };
                    let n = k * m;
                    let delta_eff = delta_raw / (de(m) / re(m)).sqrt();
                    row.put("delta", delta_eff);
                    row.put("K", k);
                    row.put("M", m);
                    row.put("N", n);
                    row.study = vec![
                        ("alpha".into(), alpha),
                        ("power".into(), power_t),
                        ("delta".into(), delta_eff),
                        ("m0".into(), m0),
                        ("ma".into(), ma),
                        ("sd".into(), sd),
                        ("rho".into(), rho),
                        ("K".into(), k),
                    ];
                    row.result = vec![("K".into(), k), ("M".into(), m), ("N".into(), n)];
                    row.r_scalars = vec![
                        ("K".into(), k),
                        ("M".into(), m),
                        ("N".into(), n),
                        ("delta".into(), delta_raw),
                    ];
                } else if let Some(n) = n_in {
                    let mut k = 2.0_f64;
                    let k_cap = n.clamp(2.0, 1e7);
                    let mut found = false;
                    while k <= k_cap {
                        let m = n / k;
                        let delta_eff = delta_raw / (de(m) / re(m)).sqrt();
                        let pw = power_z(delta_eff * n.sqrt());
                        if pw >= power_t {
                            found = true;
                            break;
                        }
                        k += 1.0;
                    }
                    if !found {
                        return Err("could not find number of clusters achieving target power for given n()".into());
                    }
                    let m = n / k;
                    let delta_eff = delta_raw / (de(m) / re(m)).sqrt();
                    row.put("K", k);
                    row.put("M", m);
                    row.put("N", n);
                    row.put("delta", delta_eff);
                    row.study = vec![
                        ("alpha".into(), alpha),
                        ("power".into(), power_t),
                        ("delta".into(), delta_eff),
                        ("m0".into(), m0),
                        ("ma".into(), ma),
                        ("sd".into(), sd),
                        ("rho".into(), rho),
                        ("N".into(), n),
                    ];
                    row.result = vec![("K".into(), k), ("Average M".into(), m), ("N".into(), n)];
                } else {
                    return Err("power onemean cluster requires m(), k(), or n()".into());
                }
            }
            Mode::Power => {
                let k = k_in.ok_or_else(|| "k() required for power in CRD".to_string())?;
                let m = m_in.ok_or_else(|| "m() required for power in CRD".to_string())?;
                let n = k * m;
                let delta_eff = delta_raw / (de(m) / re(m)).sqrt();
                let pw = power_z(delta_eff * n.sqrt());
                row.put("K", k);
                row.put("M", m);
                row.put("N", n);
                row.put("delta", delta_eff);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), n),
                    ("delta".into(), delta_eff),
                    ("m0".into(), m0),
                    ("ma".into(), ma),
                    ("sd".into(), sd),
                    ("rho".into(), rho),
                    ("K".into(), k),
                    ("M".into(), m),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("K".into(), k), ("M".into(), m), ("N".into(), n)];
            }
            Mode::EffectSize => {
                let k = k_in.ok_or_else(|| "k() required for effect size in CRD".to_string())?;
                let m = m_in.ok_or_else(|| "m() required for effect size in CRD".to_string())?;
                let n = k * m;
                let scale = (de(m) / re(m)).sqrt();
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_delta_abs(
                    |d| power_z(sign * d * n.sqrt()),
                    power_t,
                    c.solver_opts(),
                )?;
                let delta = sign * d_abs;
                let ma = m0 + delta * sd * scale;
                row.put("K", k);
                row.put("M", m);
                row.put("N", n);
                row.put("delta", delta);
                row.put("ma", ma);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), n),
                    ("m0".into(), m0),
                    ("sd".into(), sd),
                    ("rho".into(), rho),
                    ("K".into(), k),
                    ("M".into(), m),
                ];
                row.result = vec![("delta".into(), delta), ("ma".into(), ma)];
                row.r_scalars = vec![
                    ("delta".into(), delta),
                    ("ma".into(), ma),
                    ("K".into(), k),
                    ("M".into(), m),
                    ("N".into(), n),
                ];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "K", "M", "N", "delta"];
    let _ = (have_m_in, have_k_in);
    dir_tracker.apply(
        &mut res,
        c,
        "H0: m = m0 versus Ha: m != m0",
        "H0: m = m0 versus Ha: m > m0",
        "H0: m = m0 versus Ha: m < m0",
    );
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power twomeans
// ---------------------------------------------------------------------------

pub fn eval_twomeans(
    args: &str,
    opts: &[Opt],
    c: &Common,
) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let knownsds = has_opt_in(opts, &["knownsds"]);
    let sd_list = opt_f64_list(opts, &["sd"])?;
    let sd1_list = opt_f64_list(opts, &["sd1"])?;
    let sd2_list = opt_f64_list(opts, &["sd2"])?;
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let mut base_m1 = 0.0;
    let mut base_m2 = None;
    if !pos.is_empty() {
        base_m1 = parse_numlist(&pos[0])?[0];
    }
    if pos.len() >= 2 {
        base_m2 = Some(parse_numlist(&pos[1])?[0]);
    }
    let mut dims = Vec::new();
    if !pos.is_empty() {
        let v = parse_numlist(&pos[0])?;
        standard_dim(&mut dims, "m1", &v, v.len() > 1);
    }
    if pos.len() >= 2 {
        let v = parse_numlist(&pos[1])?;
        standard_dim(&mut dims, "m2", &v, v.len() > 1);
    }
    if let Some(ref v) = diff_list {
        standard_dim(&mut dims, "diff", v, v.len() > 1);
    }
    let mut sd_common = sd_list.clone().unwrap_or_else(|| vec![1.0]);
    if sd_list.is_none() && (sd1_list.is_some() || sd2_list.is_some()) {
        sd_common = vec![f64::NAN];
    }
    let sd1v = sd1_list.clone();
    let sd2v = sd2_list.clone();
    if let Some(ref v) = sd1v {
        standard_dim(&mut dims, "sd1", v, v.len() > 1);
    }
    if let Some(ref v) = sd2v {
        standard_dim(&mut dims, "sd2", v, v.len() > 1);
    }
    if sd1v.is_none() && sd2v.is_none() {
        standard_dim(&mut dims, "sd", &sd_common, sd_common.len() > 1);
    }
    push_common_dims(c, mode, &mut dims, true);
    let mut base = scenario_base(c, mode, true);
    base.insert("m1".into(), base_m1);
    if let Some(m2) = base_m2 {
        base.insert("m2".into(), m2);
    }
    if let Some(ref v) = diff_list {
        base.insert("diff".into(), v[0]);
    }
    if let Some(ref v) = sd1v {
        base.insert("sd1".into(), v[0]);
    } else if sd_common[0].is_finite() {
        base.insert("sd".into(), sd_common[0]);
    }
    if let Some(ref v) = sd2v {
        base.insert("sd2".into(), v[0]);
    } else if sd_common[0].is_finite() {
        base.insert("sd2".into(), sd_common[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let unequal = sd1v.is_some() || sd2v.is_some();
    let subtitle = match (knownsds, unequal) {
        (true, false) => "z test assuming sd1 = sd2 = sd",
        (true, true) => "z test",
        (false, false) => "t test assuming sd1 = sd2 = sd",
        (false, true) => "Satterthwaite's t test assuming unequal variances",
    };
    let mut res = base_result(
        "",
        subtitle,
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: m2 = m1 versus Ha: m2 != m1",
            (true, "lower") => "H0: m2 = m1 versus Ha: m2 < m1",
            (true, _) => "H0: m2 = m1 versus Ha: m2 > m1",
        },
        "twomeans",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample sizes for a two-sample means test".into(),
        Mode::Power => "Estimated power for a two-sample means test".into(),
        Mode::EffectSize => "Estimated experimental-group mean for a two-sample means test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and experimental-group mean:".into(),
    };
    if mode == Mode::EffectSize {
        res.hypothesis = match c.direction.as_str() {
            "lower" => "H0: m2 = m1 versus Ha: m2 != m1; m2 < m1".into(),
            _ => "H0: m2 = m1 versus Ha: m2 != m1; m2 > m1".into(),
        };
    }

    let power_fn_n1 = |n1: f64, n2: f64, delta_signed: f64, sd1: f64, sd2: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        if knownsds {
            let se_known = (sd1 * sd1 / n1 + sd2 * sd2 / n2).sqrt();
            power_from_t(delta_signed / se_known, 1.0, 0.0, alpha, one, dir_u, false)
        } else if !unequal {
            let sd = sd1;
            let df = n1 + n2 - 2.0;
            let se = sd * (1.0 / n1 + 1.0 / n2).sqrt();
            let ncp = delta_signed / se;
            if one {
                let crit = t_inv(1.0 - alpha, df);
                if dir_u {
                    (1.0 - nct_cdf(df, ncp, crit)).clamp(0.0, 1.0)
                } else {
                    nct_cdf(df, ncp, -crit).clamp(0.0, 1.0)
                }
            } else {
                let crit = t_inv(1.0 - alpha / 2.0, df);
                (1.0 - nct_cdf(df, ncp, crit) + nct_cdf(df, ncp, -crit)).clamp(0.0, 1.0)
            }
        } else {
            let v1 = sd1 * sd1 / n1;
            let v2 = sd2 * sd2 / n2;
            let se = (v1 + v2).sqrt();
            let df = (v1 + v2).powi(2) / (v1 * v1 / (n1 - 1.0) + v2 * v2 / (n2 - 1.0));
            let ncp = delta_signed / se;
            if one {
                let crit = t_inv(1.0 - alpha, df);
                if dir_u {
                    (1.0 - nct_cdf(df, ncp, crit)).clamp(0.0, 1.0)
                } else {
                    nct_cdf(df, ncp, -crit).clamp(0.0, 1.0)
                }
            } else {
                let crit = t_inv(1.0 - alpha / 2.0, df);
                (1.0 - nct_cdf(df, ncp, crit) + nct_cdf(df, ncp, -crit)).clamp(0.0, 1.0)
            }
        }
    };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let m1 = sc["m1"];
        let m2 = sc.get("m2").copied().unwrap_or_else(|| m1 + sc.get("diff").copied().unwrap_or(0.0));
        let delta_raw = m2 - m1;
        let sd1 = sc.get("sd1").copied().unwrap_or_else(|| sc.get("sd").copied().unwrap_or(1.0));
        let sd2 = sc.get("sd2").copied().unwrap_or_else(|| sc.get("sd").copied().unwrap_or(1.0));
        let nratio = sc.get("nratio").copied().unwrap_or(1.0);
        let dir_u = effective_dir_upper(c, delta_raw);
        dir_tracker.record(dir_u);
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("m1", m1);
        row.put("m2", m2);
        row.put("delta", delta_raw);
        if sc.contains_key("diff") {
            row.put("diff", delta_raw);
        }
        if knownsds {
            row.put("knownsds", 1.0);
        }
        if sd1v.is_none() && sd2v.is_none() {
            row.put("sd", sd1);
        } else {
            row.put("sd1", sd1);
            row.put("sd2", sd2);
        }
        if nratio != 1.0 || c.nratio_given {
            row.put("nratio", nratio);
        }
        match mode {
            Mode::SampleSize => {
                if delta_raw == 0.0 {
                    return Err("m1 and m2 must differ".into());
                }
                if c.onesided && ((dir_u && delta_raw < 0.0) || (!dir_u && delta_raw > 0.0)) {
                    return Err("effect size direction disagrees with direction() option".into());
                }
                let (n1, n2) = if c.compute.as_deref() == Some("n2") {
                    let n1_fixed = sc.get("N1_in").copied().or_else(|| c.n1.as_ref().map(|v| v[0])).ok_or("n1() required")?;
                    let f = |n2: f64| power_fn_n1(n1_fixed, n2, delta_raw, sd1, sd2, alpha, c.onesided, dir_u) - power_t;
                    let mut hi = 2.0001;
                    while f(hi) < 0.0 && hi < 1e8 {
                        hi *= 2.0;
                    }
                    let n2 = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    let n2 = if c.nfractional { n2 } else { n2.ceil() };
                    (n1_fixed, n2)
                } else if c.compute.as_deref() == Some("n1") {
                    let n2_fixed = sc.get("N2_in").copied().or_else(|| c.n2.as_ref().map(|v| v[0])).ok_or("n2() required")?;
                    let f = |n1: f64| power_fn_n1(n1, n2_fixed, delta_raw, sd1, sd2, alpha, c.onesided, dir_u) - power_t;
                    let mut hi = 2.0001;
                    while f(hi) < 0.0 && hi < 1e8 {
                        hi *= 2.0;
                    }
                    let n1 = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    let n1 = if c.nfractional { n1 } else { n1.ceil() };
                    (n1, n2_fixed)
                } else {
                    let f = |n1: f64| {
                        power_fn_n1(n1, nratio * n1, delta_raw, sd1, sd2, alpha, c.onesided, dir_u) - power_t
                    };
                    let mut hi = 2.0001;
                    while f(hi) < 0.0 && hi < 1e8 {
                        hi *= 2.0;
                    }
                    let n1_frac = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    if c.nfractional {
                        (n1_frac, nratio * n1_frac)
                    } else {
                        (n1_frac.ceil(), (nratio * n1_frac).ceil())
                    }
                };
                let total = n1 + n2;
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                if (nratio - 1.0).abs() < 1e-12 {
                    row.put("N_per_group", total / 2.0);
                } else {
                    row.put("nratio", nratio);
                    row.put("N1", n1);
                    row.put("N2", n2);
                }
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), delta_raw),
                    ("m1".into(), m1),
                    ("m2".into(), m2),
                ];
                if sc.contains_key("diff") {
                    study.push(("diff".into(), delta_raw));
                }
                if sd1v.is_none() && sd2v.is_none() {
                    study.push(("sd".into(), sd1));
                } else {
                    study.push(("sd1".into(), sd1));
                    study.push(("sd2".into(), sd2));
                }
                if nratio != 1.0 {
                    study.push(("N2/N1".into(), nratio));
                }
                if c.compute.is_some() {
                    if c.compute.as_deref() == Some("n2") {
                        study.push(("N1".into(), n1));
                    } else {
                        study.push(("N2".into(), n2));
                    }
                }
                row.study = study;
                if c.compute.is_some() {
                    if c.compute.as_deref() == Some("n2") {
                        row.result = vec![("N".into(), total), ("N2".into(), n2)];
                    } else {
                        row.result = vec![("N".into(), total), ("N1".into(), n1)];
                    }
                } else if (nratio - 1.0).abs() < 1e-12 {
                    row.result = vec![
                        ("N".into(), total),
                        ("N per group".into(), n1),
                    ];
                } else {
                    row.result = vec![
                        ("N".into(), total),
                        ("N1".into(), n1),
                        ("N2".into(), n2),
                    ];
                }
                row.r_scalars = vec![
                    ("N".into(), total),
                    ("N1".into(), n1),
                    ("N2".into(), n2),
                    ("delta".into(), delta_raw),
                    ("m1".into(), m1),
                    ("m2".into(), m2),
                ];
            }
            Mode::Power => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let pw = power_fn_n1(n1, n2, delta_raw, sd1, sd2, alpha, c.onesided, dir_u);
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("power", pw);
                let mut study = vec![("alpha".into(), alpha)];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("delta".into(), delta_raw));
                study.push(("m1".into(), m1));
                study.push(("m2".into(), m2));
                if sc.contains_key("diff") {
                    study.push(("diff".into(), delta_raw));
                }
                if sd1v.is_none() && sd2v.is_none() {
                    study.push(("sd".into(), sd1));
                } else {
                    study.push(("sd1".into(), sd1));
                    study.push(("sd2".into(), sd2));
                }
                row.study = study;
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![
                    ("power".into(), pw),
                    ("N".into(), total),
                    ("N1".into(), n1),
                    ("N2".into(), n2),
                    ("delta".into(), delta_raw),
                ];
            }
            Mode::EffectSize => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_delta_abs(
                    |d| power_fn_n1(n1, n2, sign * d, sd1, sd2, alpha, c.onesided, sign > 0.0),
                    power_t,
                    c.solver_opts(),
                )?;
                let delta = sign * d_abs;
                let m2_target = m1 + delta;
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("delta", delta);
                row.put("m2", m2_target);
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                ];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("m1".into(), m1));
                if sd1v.is_none() && sd2v.is_none() {
                    study.push(("sd".into(), sd1));
                } else {
                    study.push(("sd1".into(), sd1));
                    study.push(("sd2".into(), sd2));
                }
                row.study = study;
                row.result = vec![("delta".into(), delta), ("m2".into(), m2_target)];
                row.r_scalars = vec![
                    ("delta".into(), delta),
                    ("m2".into(), m2_target),
                    ("N".into(), total),
                    ("N1".into(), n1),
                    ("N2".into(), n2),
                ];
            }
        }
        res.rows.push(row);
    }
    let mut cols = vec!["alpha", "power", "N", "N1", "N2", "delta", "m1", "m2"];
    if sd1v.is_some() || sd2v.is_some() {
        cols.push("sd1");
        cols.push("sd2");
    } else {
        cols.push("sd");
    }
    if c.nratio_given {
        cols.push("nratio");
    }
    if diff_list.is_some() {
        // Stata puts diff after m2 only in study params; table uses delta
    }
    if mode != Mode::EffectSize {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: m2 = m1 versus Ha: m2 != m1",
            "H0: m2 = m1 versus Ha: m2 > m1",
            "H0: m2 = m1 versus Ha: m2 < m1",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power pairedmeans
// ---------------------------------------------------------------------------

pub fn eval_pairedmeans(
    args: &str,
    opts: &[Opt],
    c: &Common,
) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let ma1_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let ma2_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let altdiff_list = opt_f64_list(opts, &["altdiff"])?;
    let nulldiff_list = opt_f64_list(opts, &["nulldiff"])?;
    let sddiff_list = opt_f64_list(opts, &["sddiff"])?;
    let sd_list = opt_f64_list(opts, &["sd"])?;
    let sd1_list = opt_f64_list(opts, &["sd1"])?;
    let sd2_list = opt_f64_list(opts, &["sd2"])?;
    let corr_list = opt_f64_list(opts, &["corr"])?;
    let knownsd = has_opt_in(opts, &["knownsd"]);

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    if let Some(v) = ma1_in {
        let vals = parse_numlist(&pos[0])?;
        standard_dim(&mut dims, "ma1", &vals, vals.len() > 1);
        let _ = v;
    }
    if let Some(v) = ma2_in {
        let vals = parse_numlist(&pos[1])?;
        standard_dim(&mut dims, "ma2", &vals, vals.len() > 1);
        let _ = v;
    }
    if let Some(ref v) = altdiff_list {
        standard_dim(&mut dims, "altdiff", v, v.len() > 1);
    }
    if let Some(ref v) = nulldiff_list {
        standard_dim(&mut dims, "nulldiff", v, v.len() > 1);
    }
    if let Some(ref v) = sddiff_list {
        standard_dim(&mut dims, "sddiff", v, v.len() > 1);
    }
    if let Some(ref v) = sd_list {
        standard_dim(&mut dims, "sd", v, v.len() > 1);
    }
    if let Some(ref v) = sd1_list {
        standard_dim(&mut dims, "sd1", v, v.len() > 1);
    }
    if let Some(ref v) = sd2_list {
        standard_dim(&mut dims, "sd2", v, v.len() > 1);
    }
    if let Some(ref v) = corr_list {
        standard_dim(&mut dims, "corr", v, v.len() > 1);
    }
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    if let Some(v) = ma1_in {
        base.insert("ma1".into(), v);
    }
    if let Some(v) = ma2_in {
        base.insert("ma2".into(), v);
    }
    if let Some(ref v) = altdiff_list {
        base.insert("altdiff".into(), v[0]);
    }
    if let Some(ref v) = nulldiff_list {
        base.insert("nulldiff".into(), v[0]);
    }
    if let Some(ref v) = sddiff_list {
        base.insert("sddiff".into(), v[0]);
    }
    if let Some(ref v) = sd_list {
        base.insert("sd".into(), v[0]);
    }
    if let Some(ref v) = sd1_list {
        base.insert("sd1".into(), v[0]);
    }
    if let Some(ref v) = sd2_list {
        base.insert("sd2".into(), v[0]);
    }
    if let Some(ref v) = corr_list {
        base.insert("corr".into(), v[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let subtitle = if knownsd {
        if sd_list.is_some() { "Paired z test assuming sd1 = sd2 = sd" } else { "Paired z test" }
    } else if sd_list.is_some() {
        "Paired t test assuming sd1 = sd2 = sd"
    } else {
        "Paired t test"
    };
    let mut res = base_result(
        "",
        subtitle,
        "H0: d = d0 versus Ha: d != d0",
        "pairedmeans",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a two-sample paired-means test".into(),
        Mode::Power => "Estimated power for a two-sample paired-means test".into(),
        Mode::EffectSize => "Estimated target parameters for a two-sample paired-means test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target difference:".into(),
    };
    if mode == Mode::EffectSize {
        res.hypothesis = match c.direction.as_str() {
            "lower" => "H0: d = d0 versus Ha: d != d0; da < d0".into(),
            _ => "H0: d = d0 versus Ha: d != d0; da > d0".into(),
        };
    }

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let nulldiff = sc.get("nulldiff").copied().unwrap_or(0.0);
        let ma1 = sc.get("ma1").copied();
        let ma2 = sc.get("ma2").copied();
        let da = sc
            .get("altdiff")
            .copied()
            .or(match (ma1, ma2) {
                (Some(a), Some(b)) => Some(b - a),
                _ => None,
            })
            .unwrap_or(0.0);
        let corr = sc.get("corr").copied();
        let sd_in = sc.get("sd").copied();
        let sd1 = sc.get("sd1").copied();
        let sd2 = sc.get("sd2").copied();
        let sddiff = if let Some(v) = sc.get("sddiff").copied() {
            v
        } else if let Some(corr) = corr {
            if let Some(s) = sd_in {
                (2.0 * s * s * (1.0 - corr)).max(0.0).sqrt()
            } else if let (Some(s1), Some(s2)) = (sd1, sd2) {
                (s1 * s1 + s2 * s2 - 2.0 * corr * s1 * s2).max(0.0).sqrt()
            } else {
                return Err("pairedmeans requires sddiff() or sd()/sd1()/sd2() and corr()".into());
            }
        } else if let Some(s) = sd_in {
            s
        } else {
            return Err("pairedmeans requires sddiff()".into());
        };
        let delta = (da - nulldiff) / sddiff;
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, delta);
        dir_tracker.record(dir_u);
        let n_in = sc.get("N").copied();
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("delta", delta);
        row.put("d0", nulldiff);
        row.put("da", da);
        row.put("sd_d", sddiff);
        if let Some(corr) = corr {
            row.put("corr", corr);
        }
        if let Some(s) = sd_in {
            row.put("sd", s);
        }
        if let Some(s) = sd1 {
            row.put("sd1", s);
        }
        if let Some(s) = sd2 {
            row.put("sd2", s);
        }
        let base_study = |row: &mut PssRow, with_n: Option<f64>| {
            let mut st = Vec::new();
            st.push(("alpha".into(), alpha));
            if mode != Mode::Power && mode != Mode::EffectSize {
                st.push(("power".into(), power_t));
            } else if mode == Mode::Power {
                if let Some(n) = with_n {
                    st.push(("N".into(), n));
                }
            }
            if let Some(n) = with_n {
                if mode == Mode::EffectSize {
                    st.push(("N".into(), n));
                }
            }
            if mode == Mode::Power || mode == Mode::SampleSize {
                st.push(("delta".into(), delta));
            }
            if let Some(a) = ma1 {
                st.push(("ma1".into(), a));
            }
            if let Some(b) = ma2 {
                st.push(("ma2".into(), b));
            }
            st.push(("d0".into(), nulldiff));
            if mode != Mode::Power {
                st.push(("da".into(), da));
            }
            if mode == Mode::EffectSize {
                st.push(("N".into(), with_n.unwrap_or(0.0)));
            }
            st.push(("sd_d".into(), sddiff));
            if let Some(corr) = corr {
                st.push(("corr".into(), corr));
            }
            if let Some(s) = sd1 {
                st.push(("sd1".into(), s));
            }
            if let Some(s) = sd2 {
                st.push(("sd2".into(), s));
            }
            if let Some(s) = sd_in {
                st.push(("sd".into(), s));
            }
            row.study = st;
            let _ = row;
        };
        match mode {
            Mode::SampleSize => {
                if delta == 0.0 {
                    return Err("effect size must be nonzero".into());
                }
                let power_fn = |n: f64| -> f64 {
                    power_from_t(delta, n, 1.0, alpha, one, dir_u, !knownsd)
                };
                let n = solve_n_one_sample(power_fn, power_t, c.nfractional, 2.0001, c.solver_opts())?;
                row.put("N", n);
                base_study(&mut row, None);
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta), ("sd_d".into(), sddiff)];
            }
            Mode::Power => {
                let n = n_in.ok_or("n() required")?;
                let pw = power_from_t(delta, n, 1.0, alpha, one, dir_u, !knownsd);
                row.put("N", n);
                row.put("power", pw);
                base_study(&mut row, Some(n));
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta)];
            }
            Mode::EffectSize => {
                let n = n_in.ok_or("n() required")?;
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_delta_abs(
                    |d| power_from_t(sign * d, n, 1.0, alpha, one, sign > 0.0, !knownsd),
                    power_t,
                    c.solver_opts(),
                )?;
                let delta_out = sign * d_abs;
                let da_out = nulldiff + delta_out * sddiff;
                row.put("N", n);
                row.put("delta", delta_out);
                row.put("da", da_out);
                base_study(&mut row, Some(n));
                row.result = vec![("delta".into(), delta_out), ("da".into(), da_out)];
                row.r_scalars = vec![
                    ("delta".into(), delta_out),
                    ("da".into(), da_out),
                    ("N".into(), n),
                ];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "N", "delta", "d0", "da", "sd_d", "corr"];
    if mode != Mode::EffectSize {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: d = d0 versus Ha: d != d0",
            "H0: d = d0 versus Ha: d > d0",
            "H0: d = d0 versus Ha: d < d0",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power oneproportion
// ---------------------------------------------------------------------------

fn binom_test_power(n: i64, p0: f64, pa: f64, alpha: f64, onesided: bool, dir_upper: bool) -> (f64, f64, i64, i64) {
    let nf = n as f64;
    let mut reject = vec![false; (n + 1) as usize];
    let mut cl = 0i64;
    let mut cu = n;
    let mut any_low = false;
    let mut any_high = false;
    for k in 0..=n {
        let pf = k as f64;
        let upper_p = binom_sf(pf, nf, p0);
        let lower_p = binom_cdf(pf, nf, p0);
        let rej = if onesided {
            if dir_upper {
                upper_p <= alpha + 1e-15
            } else {
                lower_p <= alpha + 1e-15
            }
        } else {
            let pv = (2.0 * upper_p.min(lower_p)).min(1.0);
            pv <= alpha + 1e-15
        };
        reject[k as usize] = rej;
        if rej {
            if (!any_low || pf < cl as f64) && !(onesided && dir_upper) {
                cl = k;
                any_low = true;
            }
            if onesided && dir_upper {
                if !any_low || k < cu {
                    cu = k;
                    any_low = true;
                }
            } else if onesided && !dir_upper {
                if k > cl {
                    cl = k;
                }
                any_high = true;
            } else if pf > cu as f64 || !any_high {
                cu = k;
                any_high = true;
            }
        }
    }
    // For upper one-sided, rejection is k >= cu (cl not used); for lower, k <= cl.
    if onesided && dir_upper {
        let mut c = n;
        for k in 0..=n {
            if reject[k as usize] {
                c = k;
                break;
            }
        }
        cu = c;
        cl = 0;
    } else if onesided && !dir_upper {
        let mut c = 0;
        for k in (0..=n).rev() {
            if reject[k as usize] {
                c = k;
                break;
            }
        }
        cl = c;
        cu = n;
    }
    let mut power_sum = 0.0;
    let mut alpha_sum = 0.0;
    for k in 0..=n {
        if reject[k as usize] {
            let pf = k as f64;
            power_sum += binom_pmf(pf, nf, pa);
            alpha_sum += binom_pmf(pf, nf, p0);
        }
    }
    (power_sum, alpha_sum, cl, cu)
}

pub fn eval_oneproportion(
    args: &str,
    opts: &[Opt],
    c: &Common,
    cluster: bool,
) -> Result<PssResult, String> {
    if cluster {
        return eval_oneproportion_cluster(args, opts, c);
    }
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let p0_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let pa_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let test = if let Some(t) = opt_str(opts, &["test"]) {
        if t.starts_with("wald") { "wald" } else if t.starts_with("binom") { "binomial" } else { "score" }
    } else {
        "score"
    };
    let continuity = has_opt_in(opts, &["continuity"]);
    let critvalues = has_opt_in(opts, &["critvalues"]);

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    if let Some(v) = p0_in {
        let vals = parse_numlist(&pos[0])?;
        standard_dim(&mut dims, "p0", &vals, vals.len() > 1);
        let _ = v;
    }
    if let Some(v) = pa_in {
        let vals = parse_numlist(&pos[1])?;
        standard_dim(&mut dims, "pa", &vals, vals.len() > 1);
        let _ = v;
    }
    if let Some(ref v) = diff_list {
        standard_dim(&mut dims, "diff", v, v.len() > 1);
    }
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    if let Some(v) = p0_in {
        base.insert("p0".into(), v);
    }
    if let Some(v) = pa_in {
        base.insert("pa".into(), v);
    }
    if let Some(ref v) = diff_list {
        base.insert("diff".into(), v[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let subtitle = match test {
        "wald" => "Wald z test",
        "binomial" => "Binomial test",
        _ => "Score z test",
    };
    let mut res = base_result(
        "",
        subtitle,
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: p = p0 versus Ha: p != p0",
            (true, "lower") => "H0: p = p0 versus Ha: p < p0",
            (true, _) => "H0: p = p0 versus Ha: p > p0",
        },
        "oneproportion",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a one-sample proportion test".into(),
        Mode::Power => "Estimated power for a one-sample proportion test".into(),
        Mode::EffectSize => "Estimated target proportion for a one-sample proportion test".into(),
    };
    res.result_heading = match (mode, test) {
        (Mode::SampleSize, _) => "Estimated sample size:".into(),
        (Mode::Power, "binomial") => "Estimated power and alpha:".into(),
        (Mode::Power, _) => "Estimated power:".into(),
        (Mode::EffectSize, _) => "Estimated effect size and target proportion:".into(),
    };
    if mode == Mode::EffectSize {
        res.hypothesis = match c.direction.as_str() {
            "lower" => "H0: p = p0 versus Ha: p != p0; pa < p0".into(),
            _ => "H0: p = p0 versus Ha: p != p0; pa > p0".into(),
        };
    }

    let score_power = |n: f64, p0: f64, pa: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        let diff = pa - p0;
        let sd_a = (pa * (1.0 - pa)).sqrt();
        let cc = if continuity { 1.0 / (2.0 * n.sqrt()) } else { 0.0 };
        let eta = if test == "wald" {
            1.0
        } else {
            (p0 * (1.0 - p0) / (pa * (1.0 - pa))).sqrt()
        };
        let z = if one {
            inv_normal(1.0 - alpha)
        } else {
            inv_normal(1.0 - alpha / 2.0)
        };
        let u = (n.sqrt() * diff - cc) / sd_a - z * eta;
        let l = (-n.sqrt() * diff - cc) / sd_a - z * eta;
        if one {
            if dir_u { norm_cdf(u) } else { norm_cdf(l) }
        } else {
            (norm_cdf(u) + norm_cdf(l)).clamp(0.0, 1.0)
        }
    };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let p0 = sc.get("p0").copied().unwrap_or(0.0);
        let pa = sc.get("pa").copied().unwrap_or_else(|| p0 + sc.get("diff").copied().unwrap_or(0.0));
        let diff = pa - p0;
        let dir_u = effective_dir_upper(c, diff);
        dir_tracker.record(dir_u);
        let n_in = sc.get("N").copied();
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("p0", p0);
        row.put("pa", pa);
        row.put("delta", diff);
        if sc.contains_key("diff") {
            row.put("diff", diff);
        }
        match mode {
            Mode::SampleSize => {
                if diff.abs() < 1e-12 {
                    return Err("p0 and pa must differ".into());
                }
                if c.onesided && ((dir_u && diff < 0.0) || (!dir_u && diff > 0.0)) {
                    return Err("effect size direction disagrees with direction() option".into());
                }
                let n = if test == "binomial" {
                    let mut n_guess = 2i64;
                    let mut found = false;
                    while n_guess <= 1_000_000 {
                        let (pw, _, _, _) = binom_test_power(n_guess, p0, pa, alpha, c.onesided, dir_u);
                        if pw >= power_t {
                            found = true;
                            break;
                        }
                        n_guess += 1;
                    }
                    if !found {
                        return Err("binomial exact sample size search exceeded upper bound".into());
                    }
                    n_guess as f64
                } else {
                    let power_fn = |n: f64| score_power(n, p0, pa, alpha, c.onesided, dir_u);
                    solve_n_one_sample(power_fn, power_t, c.nfractional, 1.0, c.solver_opts())?
                };
                row.put("N", n);
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), diff),
                    ("p0".into(), p0),
                    ("pa".into(), pa),
                ];
                if sc.contains_key("diff") {
                    study.push(("diff".into(), diff));
                }
                row.study = study;
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), diff), ("p0".into(), p0), ("pa".into(), pa)];
            }
            Mode::Power => {
                let n = n_in.ok_or("n() required")?;
                let (pw, alpha_a, cl, cu) = if test == "binomial" {
                    let (pw, aa, cl, cu) = binom_test_power(n.round() as i64, p0, pa, alpha, c.onesided, dir_u);
                    (pw, Some(aa), Some(cl), Some(cu))
                } else {
                    (score_power(n, p0, pa, alpha, c.onesided, dir_u), None, None, None)
                };
                row.put("N", n);
                row.put("power", pw);
                if let Some(aa) = alpha_a {
                    row.put("alpha_a", aa);
                    if let Some(cl) = cl {
                        row.put("C_l", cl as f64);
                        row.put("C_u", cu.unwrap_or(0) as f64);
                    }
                }
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), n),
                    ("delta".into(), diff),
                    ("p0".into(), p0),
                    ("pa".into(), pa),
                ];
                if test == "binomial" {
                    row.result = vec![("power".into(), pw)];
                    if let Some(aa) = alpha_a {
                        row.result.push(("actual alpha".into(), aa));
                    }
                } else {
                    row.result = vec![("power".into(), pw)];
                }
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), diff)];
                if let Some(aa) = alpha_a {
                    row.r_scalars.push(("alpha_a".into(), aa));
                }
                if critvalues {
                    row.r_scalars.push(("C_l".into(), cl.unwrap_or(0) as f64));
                    row.r_scalars.push(("C_u".into(), cu.unwrap_or(0) as f64));
                }
            }
            Mode::EffectSize => {
                let n = n_in.ok_or("n() required")?;
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = if test == "binomial" {
                    // Search target proportion for exact binomial test.
                    let mut hi = 0.001;
                    let eval = |pa: f64| {
                        let pp = if sign > 0.0 { p0 + pa } else { p0 - pa };
                        if !(pp > 0.0 && pp < 1.0) { return 0.0; }
                        let (pw, _, _, _) = binom_test_power(n.round() as i64, p0, pp, alpha, c.onesided, sign > 0.0);
                        pw
                    };
                    while eval(hi) < power_t && hi < 0.999 {
                        hi = (hi * 2.0).min(0.999);
                    }
                    let mut lo = 0.0;
                    for _ in 0..80 {
                        let mid = 0.5 * (lo + hi);
                        if eval(mid) < power_t { lo = mid; } else { hi = mid; }
                    }
                    0.5 * (lo + hi)
                } else {
                    solve_delta_abs(
                        |d| score_power(n, p0, p0 + sign * d, alpha, c.onesided, sign > 0.0),
                        power_t,
                        c.solver_opts(),
                    )?
                };
                let diff_out = sign * d_abs;
                let pa_out = p0 + diff_out;
                row.put("N", n);
                row.put("delta", diff_out);
                row.put("pa", pa_out);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), n),
                    ("p0".into(), p0),
                ];
                row.result = vec![("delta".into(), diff_out), ("pa".into(), pa_out)];
                row.r_scalars = vec![("delta".into(), diff_out), ("pa".into(), pa_out), ("N".into(), n)];
            }
        }
        if test == "binomial" && critvalues {
            // ensure columns for critvalues table
        }
        res.rows.push(row);
    }
    let mut cols = vec!["alpha", "power", "N", "delta", "p0", "pa"];
    if test == "binomial" {
        cols = vec!["alpha", "alpha_a", "power", "N", "delta", "p0", "pa"];
        if critvalues {
            cols.push("C_l");
            cols.push("C_u");
        }
    }
    if mode != Mode::EffectSize {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: p = p0 versus Ha: p != p0",
            "H0: p = p0 versus Ha: p > p0",
            "H0: p = p0 versus Ha: p < p0",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

fn eval_oneproportion_cluster(
    args: &str,
    opts: &[Opt],
    c: &Common,
) -> Result<PssResult, String> {
    let pos = parse_positional(args);
    let p0 = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let pa = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let m_list = opt_f64_list(opts, &["m", "m1", "m2"])?;
    let k_list = opt_f64_list(opts, &["k", "k1", "k2"])?;
    let rho_list = opt_f64_list(opts, &["rho"])?.unwrap_or_else(|| vec![0.05]);
    let cv_list = opt_f64_list(opts, &["cvcluster"])?;
    let mode = if k_list.is_some() && (m_list.is_some() || c.n.is_some()) {
        if c.power_given { Mode::EffectSize } else { Mode::Power }
    } else {
        Mode::SampleSize
    };
    let mut dims = Vec::new();
    if let Some(v) = p0 { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "p0", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = pa { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "pa", &vals, vals.len() > 1); let _=v; }
    if let Some(ref v) = diff_list { standard_dim(&mut dims, "diff", v, v.len() > 1); }
    if let Some(ref v) = m_list { standard_dim(&mut dims, "M", v, v.len() > 1); }
    if let Some(ref v) = k_list { standard_dim(&mut dims, "K_in", v, v.len() > 1); }
    standard_dim(&mut dims, "rho", &rho_list, rho_list.len() > 1);
    if let Some(ref v) = cv_list { standard_dim(&mut dims, "cvcluster", v, v.len() > 1); }
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    if let Some(v) = p0 { base.insert("p0".into(), v); }
    if let Some(v) = pa { base.insert("pa".into(), v); }
    if let Some(ref v) = diff_list { base.insert("diff".into(), v[0]); }
    if let Some(ref v) = m_list { base.insert("M".into(), v[0]); }
    if let Some(ref v) = k_list { base.insert("K_in".into(), v[0]); }
    base.insert("rho".into(), rho_list[0]);
    if let Some(ref v) = cv_list { base.insert("cvcluster".into(), v[0]); }
    if let Some(ref v) = c.n { base.insert("N".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);
    let mut res = base_result(
        "",
        "Cluster randomized design, Wald z test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: p = p0 versus Ha: p != p0",
            (true, "lower") => "H0: p = p0 versus Ha: p < p0",
            (true, _) => "H0: p = p0 versus Ha: p > p0",
        },
        "oneproportion",
    );
    res.crd = true;
    res.macros.push(("design".into(), "CRD".into()));
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a one-sample proportion test in a CRD".into(),
        Mode::Power => "Estimated power for a one-sample proportion test in a CRD".into(),
        Mode::EffectSize => "Estimated target proportion for a one-sample proportion test in a CRD".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated number of clusters:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target proportion:".into(),
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let p0v = sc.get("p0").copied().unwrap_or(0.0);
        let pav = sc.get("pa").copied().unwrap_or_else(|| p0v + sc.get("diff").copied().unwrap_or(0.0));
        let rho = sc["rho"];
        let cv = sc.get("cvcluster").copied().unwrap_or(0.0);
        let m_in = sc.get("M").copied();
        let k_in = sc.get("K_in").copied();
        let n_in = sc.get("N").copied();
        let diff = pav - p0v;
        let dir_u = effective_dir_upper(c, diff);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let peff = |m: f64| -> f64 {
            let de = 1.0 + rho * (m - 1.0);
            let lam = rho * m / (rho * m + 1.0 - rho);
            let re = if cv == 0.0 { 1.0 } else { 1.0 - lam * (1.0 - lam) * cv * cv };
            de / re
        };
        let power_wald = |n: f64, m: f64| -> f64 {
            let de_adj = peff(m);
            let pstd = diff / (pav * (1.0 - pav) * de_adj).sqrt();
            power_from_t(pstd, n, 0.0, alpha, c.onesided, dir_u, false)
        };
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("p0", p0v);
        row.put("pa", pav);
        row.put("delta", diff);
        row.put("rho", rho);
        if let Some(cv) = Some(cv).filter(|&x| x > 0.0) { row.put("cvcluster", cv); }
        match mode {
            Mode::SampleSize => {
                let (k, m, n) = if let Some(m) = m_in {
                    let f = |k: f64| power_wald(k * m, m) - power_t;
                    let mut hi = 2.0001;
                    while f(hi) < 0.0 && hi < 1e9 { hi *= 2.0; }
                    let k = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    let k = if c.nfractional { k } else { k.ceil() };
                    (k, m, k * m)
                } else if let Some(k) = k_in {
                    if let Some(m) = m_in {
                        (k, m, k * m)
                    } else {
                        let f = |m: f64| power_wald(k * m, m) - power_t;
                        let mut hi = 2.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        let m = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                        let m = if c.nfractional { m } else { m.ceil() };
                        (k, m, k * m)
                    }
                } else if let Some(n) = n_in {
                    // solve K with sample size n; Stata's formula K = n*(pa-p0)^2/(rho*pa(1-pa)*zsum^2) -1/rho +1
                    let zsum = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 })
                        + inv_normal(power_t);
                    let k = n * diff * diff / (rho * pav * (1.0 - pav) * zsum * zsum) - 1.0 / rho + 1.0;
                    let k = if c.nfractional { k } else { k.ceil() };
                    let m = n / k;
                    (k, m, n)
                } else {
                    return Err("power oneproportion cluster requires m(), k(), or n()".into());
                };
                row.put("K", k);
                row.put("M", m);
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), diff),
                    ("p0".into(), p0v),
                    ("pa".into(), pav),
                    ("rho".into(), rho),
                ];
                if let Some(k) = k_in { row.study.push(("K".into(), k)); }
                if let Some(m) = m_in { row.study.push(("M".into(), m)); }
                if let Some(n) = n_in { row.study.push(("N".into(), n)); }
                row.result = vec![("K".into(), k), ("M".into(), m), ("N".into(), n)];
                row.r_scalars = vec![("K".into(), k), ("M".into(), m), ("N".into(), n), ("delta".into(), diff)];
            }
            Mode::Power => {
                let k = k_in.ok_or("k() required")?;
                let m = m_in.ok_or("m() required")?;
                let n = k * m;
                let pw = power_wald(n, m);
                row.put("K", k);
                row.put("M", m);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), n),
                    ("delta".into(), diff),
                    ("p0".into(), p0v),
                    ("pa".into(), pav),
                    ("rho".into(), rho),
                    ("K".into(), k),
                    ("M".into(), m),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("K".into(), k), ("M".into(), m), ("N".into(), n)];
            }
            Mode::EffectSize => {
                let k = k_in.ok_or("k() required")?;
                let m = m_in.ok_or("m() required")?;
                let n = k * m;
                let de_adj = peff(m);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_delta_abs(
                    |d| {
                        let pav_alt = p0v + sign * d;
                        if !(pav_alt > 0.0 && pav_alt < 1.0) { return 0.0; }
                        let sd = (pav_alt * (1.0 - pav_alt)).sqrt();
                        let pstd = (sign * d) / (sd * de_adj.sqrt());
                        power_from_t(pstd, n, 0.0, alpha, c.onesided, sign > 0.0, false)
                    },
                    power_t,
                    c.solver_opts(),
                )?;
                let diff_out = sign * d_abs;
                let pav_out = p0v + diff_out;
                row.put("K", k);
                row.put("M", m);
                row.put("N", n);
                row.put("delta", diff_out);
                row.put("pa", pav_out);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), n),
                    ("p0".into(), p0v),
                    ("rho".into(), rho),
                    ("K".into(), k),
                    ("M".into(), m),
                ];
                row.result = vec![("delta".into(), diff_out), ("pa".into(), pav_out)];
                row.r_scalars = vec![
                    ("delta".into(), diff_out),
                    ("pa".into(), pav_out),
                    ("K".into(), k),
                    ("M".into(), m),
                    ("N".into(), n),
                ];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "K", "M", "N", "delta", "p0", "pa", "rho"];
    dir_tracker.apply(
        &mut res,
        c,
        "H0: p = p0 versus Ha: p != p0",
        "H0: p = p0 versus Ha: p > p0",
        "H0: p = p0 versus Ha: p < p0",
    );
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power twoproportions
// ---------------------------------------------------------------------------

pub(crate) fn fisher_power(
    n1: i64,
    n2: i64,
    p1: f64,
    p2: f64,
    alpha: f64,
    onesided: bool,
    dir_upper: bool,
) -> f64 {
    if n1 <= 0 || n2 <= 0 {
        return 0.0;
    }
    let total_n = n1 + n2;
    let mut power = 0.0;
    for m in 0..=total_n {
        let l = 0i64.max(m - n1);
        let u = n2.min(m);
        let len = (u - l + 1) as usize;
        // Null hypergeometric log-PMF for k2 in l..=u (up to constant)
        let mut log_w = Vec::with_capacity(len);
        let mut max_lw = f64::NEG_INFINITY;
        for k2 in l..=u {
            let k1 = m - k2;
            let lw = ln_gamma(n2 as f64 + 1.0)
                - ln_gamma(k2 as f64 + 1.0)
                - ln_gamma((n2 - k2) as f64 + 1.0)
                + ln_gamma(n1 as f64 + 1.0)
                - ln_gamma(k1 as f64 + 1.0)
                - ln_gamma((n1 - k1) as f64 + 1.0);
            if lw > max_lw {
                max_lw = lw;
            }
            log_w.push(lw);
        }
        let mut w_sum = 0.0;
        let mut h = Vec::with_capacity(len);
        for &lw in &log_w {
            let w = (lw - max_lw).exp();
            h.push(w);
            w_sum += w;
        }
        if w_sum <= 0.0 {
            continue;
        }
        for prob in &mut h {
            *prob /= w_sum;
        }
        let mut rej = vec![false; len];
        if onesided {
            if dir_upper {
                let mut tail = 0.0;
                for idx in (0..len).rev() {
                    tail += h[idx];
                    if tail <= alpha + 1e-15 {
                        rej[idx] = true;
                    } else {
                        break;
                    }
                }
            } else {
                let mut tail = 0.0;
                for idx in 0..len {
                    tail += h[idx];
                    if tail <= alpha + 1e-15 {
                        rej[idx] = true;
                    } else {
                        break;
                    }
                }
            }
        } else {
            // Stata two-sided exact test: probability ordering, grouping ties within 1e-15.
            let mut order: Vec<usize> = (0..len).collect();
            order.sort_by(|&a, &b| h[a].total_cmp(&h[b]));
            let mut cum = 0.0;
            let mut start = 0usize;
            while start < len {
                let p_ref = h[order[start]];
                let mut end = start + 1;
                let mut grp_sum = p_ref;
                while end < len && (h[order[end]] - p_ref).abs() <= 1e-15 {
                    grp_sum += h[order[end]];
                    end += 1;
                }
                if cum + grp_sum <= alpha + 1e-15 {
                    for &idx in &order[start..end] {
                        rej[idx] = true;
                    }
                    cum += grp_sum;
                    start = end;
                } else {
                    break;
                }
            }
        }
        for (idx, &is_rej) in rej.iter().enumerate() {
            if is_rej {
                let k2 = l + idx as i64;
                let k1 = m - k2;
                power += binom_pmf(k2 as f64, n2 as f64, p2)
                    * binom_pmf(k1 as f64, n1 as f64, p1);
            }
        }
    }
    power.clamp(0.0, 1.0)
}

pub fn eval_twoproportions(
    args: &str,
    opts: &[Opt],
    c: &Common,
) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let p1_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let p2_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let diff_list = opt_f64_list(opts, &["diff", "rdiff"])?;
    let rrisk_list = opt_f64_list(opts, &["rrisk", "ratio"])?;
    let oratio_list = opt_f64_list(opts, &["oratio"])?;
    let effect = opt_str(opts, &["effect"]).unwrap_or_else(|| "diff".into());
    let test = if let Some(t) = opt_str(opts, &["test"]) {
        if t.starts_with("lr") { "lrchi2" } else if t.starts_with("fisher") || t == "exact" { "fisher" } else { "chi2" }
    } else { "chi2" };
    let continuity = has_opt_in(opts, &["continuity"]);

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    if let Some(v) = p1_in { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "p1", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = p2_in { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "p2", &vals, vals.len() > 1); let _=v; }
    if let Some(ref v) = diff_list { standard_dim(&mut dims, "diff", v, v.len() > 1); }
    if let Some(ref v) = rrisk_list { standard_dim(&mut dims, "rrisk", v, v.len() > 1); }
    if let Some(ref v) = oratio_list { standard_dim(&mut dims, "oratio", v, v.len() > 1); }
    push_common_dims(c, mode, &mut dims, true);
    let mut base = scenario_base(c, mode, true);
    if let Some(v) = p1_in { base.insert("p1".into(), v); }
    if let Some(v) = p2_in { base.insert("p2".into(), v); }
    if let Some(ref v) = diff_list { base.insert("diff".into(), v[0]); }
    if let Some(ref v) = rrisk_list { base.insert("rrisk".into(), v[0]); }
    if let Some(ref v) = oratio_list { base.insert("oratio".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let subtitle = match test {
        "lrchi2" => "Likelihood-ratio test",
        "fisher" => "Fisher's exact test",
        _ => "Pearson's chi-squared test",
    };
    let mut res = base_result(
        "",
        subtitle,
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: p2 = p1 versus Ha: p2 != p1",
            (true, "lower") => "H0: p2 = p1 versus Ha: p2 < p1",
            (true, _) => "H0: p2 = p1 versus Ha: p2 > p1",
        },
        "twoproportions",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample sizes for a two-sample proportions test".into(),
        Mode::Power => "Estimated power for a two-sample proportions test".into(),
        Mode::EffectSize => "Estimated target proportion for a two-sample proportions test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target proportion:".into(),
    };
    res.macros.push(("test".into(), test.into()));
    res.macros.push(("effect".into(), effect.clone()));

    let resolve_p2 = |p1: f64, sc: &HashMap<String, f64>| -> Result<f64, String> {
        if let Some(p2) = sc.get("p2").copied() { return Ok(p2); }
        if let Some(d) = sc.get("diff").copied() { return Ok(p1 + d); }
        if let Some(rr) = sc.get("rrisk").copied() { return Ok(p1 * rr); }
        if let Some(or) = sc.get("oratio").copied() {
            // or = p2(1-p1)/(p1(1-p2)) => p2 = or*p1/(1-p1+or*p1)
            return Ok(or * p1 / (1.0 - p1 + or * p1));
        }
        Err("p2 or effect option required".into())
    };

    let pearson_power = |p1: f64, p2: f64, n1: f64, n2: f64, alpha: f64, one: bool, dir_u: bool, cont: bool| -> f64 {
        let delta = p2 - p1;
        let p = (n1 * p1 + n2 * p2) / (n1 + n2);
        let sd_d = (p1 * (1.0 - p1) / n1 + p2 * (1.0 - p2) / n2).sqrt();
        let sd_p = (p * (1.0 - p) * (1.0 / n1 + 1.0 / n2)).sqrt();
        let cc = if cont {
            let w1 = n1 / (n1 + n2);
            let w2 = n2 / (n1 + n2);
            1.0 / (2.0 * (n1 + n2) * w1 * w2)
        } else { 0.0 };
        let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
        let u = (delta - cc - z * sd_p) / sd_d;
        let l = (-delta - cc - z * sd_p) / sd_d;
        if one {
            if dir_u { norm_cdf(u) } else { norm_cdf(l) }
        } else {
            (norm_cdf(u) + norm_cdf(l)).clamp(0.0, 1.0)
        }
    };
    let lr_power = |p1: f64, p2: f64, n1: f64, n2: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        let p = (n1 * p1 + n2 * p2) / (n1 + n2);
        let q1 = 1.0 - p1; let q2 = 1.0 - p2; let q = 1.0 - p;
        let term = n1 * p1 * (p1 / p).ln() + n1 * q1 * (q1 / q).ln()
            + n2 * p2 * (p2 / p).ln() + n2 * q2 * (q2 / q).ln();
        let g = (p2 - p1).signum() * (2.0 * term.max(0.0)).sqrt();
        let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
        if one {
            if dir_u { norm_cdf(g - z) } else { norm_cdf(-g - z) }
        } else {
            (norm_cdf(g - z) + norm_cdf(-g - z)).clamp(0.0, 1.0)
        }
    };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let p1 = sc.get("p1").copied().unwrap_or(0.0);
        let p2 = if mode == Mode::EffectSize { p1 } else { resolve_p2(p1, &sc)? };
        let diff = p2 - p1;
        let nratio = sc.get("nratio").copied().unwrap_or(1.0);
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, diff);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let delta_disp = match effect.as_str() {
            "oratio" | "oddsratio" | "odds" => p2 * (1.0 - p1) / (p1 * (1.0 - p2)),
            "ratio" | "rrisk" | "rr" => p2 / p1,
            _ => diff,
        };
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("p1", p1);
        row.put("p2", p2);
        row.put("diff", diff);
        row.put("delta", delta_disp);
        if nratio != 1.0 || c.nratio_given { row.put("nratio", nratio); }
        match mode {
            Mode::SampleSize => {
                if diff.abs() < 1e-12 {
                    return Err("p1 and p2 must differ".into());
                }
                if one && ((dir_u && diff < 0.0) || (!dir_u && diff > 0.0)) {
                    return Err("effect size direction disagrees with direction() option".into());
                }
                let (n1, n2) = if c.compute.as_deref() == Some("n1") {
                    let n2f = sc.get("N2_in").copied().or_else(|| c.n2.as_ref().map(|v| v[0])).ok_or("n2() required")?;
                    if test == "fisher" {
                        let n2i = n2f.round().max(1.0) as i64;
                        let fp = |n1: f64| pearson_power(p1, p2, n1, n2f, alpha, one, dir_u, true) - power_t;
                        let mut hi = 2.0;
                        while fp(hi) < 0.0 && hi < 1e6 { hi *= 2.0; }
                        let approx = solve_root(fp, 2.0, hi).unwrap_or(10.0);
                        let mut n1i = ((approx * 0.75).floor() as i64).max(1);
                        while n1i > 1 && fisher_power(n1i - 1, n2i, p1, p2, alpha, one, dir_u) >= power_t {
                            n1i -= 1;
                        }
                        while n1i < 5000 && fisher_power(n1i, n2i, p1, p2, alpha, one, dir_u) < power_t {
                            n1i += 1;
                        }
                        if fisher_power(n1i, n2i, p1, p2, alpha, one, dir_u) < power_t {
                            return Err("Fisher exact sample size search exceeded upper bound".into());
                        }
                        (n1i as f64, n2f)
                    } else {
                        let f = |n1: f64| {
                            let pw = if test == "lrchi2" {
                                lr_power(p1, p2, n1, n2f, alpha, one, dir_u)
                            } else {
                                pearson_power(p1, p2, n1, n2f, alpha, one, dir_u, continuity)
                            };
                            pw - power_t
                        };
                        let mut hi = 2.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        let n1 = solve_root_with(f, 2.0, hi, c.solver_opts())?;
                        let n1 = if c.nfractional { n1 } else { n1.ceil() };
                        (n1, n2f)
                    }
                } else if c.compute.as_deref() == Some("n2") {
                    let n1f = sc.get("N1_in").copied().or_else(|| c.n1.as_ref().map(|v| v[0])).ok_or("n1() required")?;
                    if test == "fisher" {
                        let n1i = n1f.round().max(1.0) as i64;
                        let fp = |n2: f64| pearson_power(p1, p2, n1f, n2, alpha, one, dir_u, true) - power_t;
                        let mut hi = 2.0;
                        while fp(hi) < 0.0 && hi < 1e6 { hi *= 2.0; }
                        let approx = solve_root(fp, 2.0, hi).unwrap_or(10.0);
                        let mut n2i = ((approx * 0.75).floor() as i64).max(1);
                        while n2i > 1 && fisher_power(n1i, n2i - 1, p1, p2, alpha, one, dir_u) >= power_t {
                            n2i -= 1;
                        }
                        while n2i < 5000 && fisher_power(n1i, n2i, p1, p2, alpha, one, dir_u) < power_t {
                            n2i += 1;
                        }
                        if fisher_power(n1i, n2i, p1, p2, alpha, one, dir_u) < power_t {
                            return Err("Fisher exact sample size search exceeded upper bound".into());
                        }
                        (n1f, n2i as f64)
                    } else {
                        let f = |n2: f64| {
                            let pw = if test == "lrchi2" {
                                lr_power(p1, p2, n1f, n2, alpha, one, dir_u)
                            } else {
                                pearson_power(p1, p2, n1f, n2, alpha, one, dir_u, continuity)
                            };
                            pw - power_t
                        };
                        let mut hi = 2.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        let n2 = solve_root_with(f, 2.0, hi, c.solver_opts())?;
                        let n2 = if c.nfractional { n2 } else { n2.ceil() };
                        (n1f, n2)
                    }
                } else if test == "fisher" {
                    let fp = |n1: f64| pearson_power(p1, p2, n1, nratio * n1, alpha, one, dir_u, true) - power_t;
                    let mut hi = 2.0;
                    while fp(hi) < 0.0 && hi < 1e6 { hi *= 2.0; }
                    let approx = solve_root(fp, 2.0, hi).unwrap_or(10.0);
                    let mut n1i = ((approx * 0.75).floor() as i64).max(2);
                    while n1i > 2 {
                        let prev = n1i - 1;
                        let prev2 = ((prev as f64) * nratio).ceil().max(1.0) as i64;
                        if fisher_power(prev, prev2, p1, p2, alpha, one, dir_u) >= power_t {
                            n1i = prev;
                        } else {
                            break;
                        }
                    }
                    let mut n2i = ((n1i as f64) * nratio).ceil().max(1.0) as i64;
                    while n1i < 5000 && fisher_power(n1i, n2i, p1, p2, alpha, one, dir_u) < power_t {
                        n1i += 1;
                        n2i = ((n1i as f64) * nratio).ceil().max(1.0) as i64;
                    }
                    if fisher_power(n1i, n2i, p1, p2, alpha, one, dir_u) < power_t {
                        return Err("Fisher exact sample size search exceeded upper bound".into());
                    }
                    (n1i as f64, n2i as f64)
                } else {
                    let f = |n1: f64| {
                        let n2 = nratio * n1;
                        let pw = if test == "lrchi2" {
                            lr_power(p1, p2, n1, n2, alpha, one, dir_u)
                        } else {
                            pearson_power(p1, p2, n1, n2, alpha, one, dir_u, continuity)
                        };
                        pw - power_t
                    };
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let n1_frac = solve_root_with(f, 2.0, hi, c.solver_opts())?;
                    if c.nfractional {
                        (n1_frac, nratio * n1_frac)
                    } else {
                        (n1_frac.ceil(), (nratio * n1_frac).ceil())
                    }
                };
                let total = n1 + n2;
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), delta_disp),
                    ("p1".into(), p1),
                    ("p2".into(), p2),
                ];
                if nratio != 1.0 { study.push(("N2/N1".into(), nratio)); }
                if c.compute.is_some() {
                    if c.compute.as_deref() == Some("n1") { study.push(("N2".into(), n2)); }
                    else { study.push(("N1".into(), n1)); }
                }
                row.study = study;
                if c.compute.is_some() {
                    if c.compute.as_deref() == Some("n1") {
                        row.result = vec![("N".into(), total), ("N1".into(), n1)];
                    } else {
                        row.result = vec![("N".into(), total), ("N2".into(), n2)];
                    }
                } else if (nratio - 1.0).abs() < 1e-12 {
                    row.result = vec![("N".into(), total), ("N per group".into(), n1)];
                } else {
                    row.result = vec![("N".into(), total), ("N1".into(), n1), ("N2".into(), n2)];
                }
                row.r_scalars = vec![
                    ("N".into(), total),
                    ("N1".into(), n1),
                    ("N2".into(), n2),
                    ("delta".into(), delta_disp),
                    ("p1".into(), p1),
                    ("p2".into(), p2),
                ];
            }
            Mode::Power => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let (pw, alpha_a) = if test == "fisher" {
                    let aa = fisher_alpha(n1.round() as i64, n2.round() as i64, p1, p2, alpha, one, dir_u);
                    let p = fisher_power(n1.round() as i64, n2.round() as i64, p1, p2, alpha, one, dir_u);
                    (p, Some(aa))
                } else if test == "lrchi2" {
                    (lr_power(p1, p2, n1, n2, alpha, one, dir_u), None)
                } else {
                    (pearson_power(p1, p2, n1, n2, alpha, one, dir_u, continuity), None)
                };
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("power", pw);
                if let Some(aa) = alpha_a { row.put("alpha_a", aa); }
                let mut study = vec![("alpha".into(), alpha)];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("delta".into(), delta_disp));
                study.push(("p1".into(), p1));
                study.push(("p2".into(), p2));
                row.study = study;
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), total), ("N1".into(), n1), ("N2".into(), n2), ("delta".into(), delta_disp)];
                if let Some(aa) = alpha_a { row.r_scalars.push(("alpha_a".into(), aa)); }
            }
            Mode::EffectSize => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let f = |p2_abs: f64| -> f64 {
                    let target = if sign > 0.0 { p1 + p2_abs } else { p1 - p2_abs };
                    if !(target > 0.0 && target < 1.0) { return 0.0; }
                    if test == "fisher" {
                        fisher_power(n1.round() as i64, n2.round() as i64, p1, target, alpha, one, sign > 0.0)
                    } else if test == "lrchi2" {
                        lr_power(p1, target, n1, n2, alpha, one, sign > 0.0)
                    } else {
                        pearson_power(p1, target, n1, n2, alpha, one, sign > 0.0, continuity)
                    }
                };
                let maxd = if sign > 0.0 { 1.0 - p1 } else { p1 };
                let cap = maxd * (1.0 - 1e-12);
                let mut hi = 0.001_f64.min(cap * 0.5);
                let mut guard = 0;
                while f(hi) < power_t && hi < cap && guard < 100 {
                    hi = (hi * 2.0).min(cap);
                    guard += 1;
                }
                let p2_out = {
                    let mut a = 0.0;
                    let mut b = hi;
                    for _ in 0..100 {
                        let mid = 0.5 * (a + b);
                        if f(mid) < power_t { a = mid; } else { b = mid; }
                    }
                    if sign > 0.0 { p1 + 0.5 * (a + b) } else { p1 - 0.5 * (a + b) }
                };
                let delta_out = match effect.as_str() {
                    "oratio" | "oddsratio" | "odds" => p2_out * (1.0 - p1) / (p1 * (1.0 - p2_out)),
                    "ratio" | "rrisk" | "rr" => p2_out / p1,
                    _ => p2_out - p1,
                };
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("p2", p2_out);
                row.put("delta", delta_out);
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                ];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("p1".into(), p1));
                row.study = study;
                row.result = vec![("delta".into(), delta_out), ("p2".into(), p2_out)];
                row.r_scalars = vec![("delta".into(), delta_out), ("p2".into(), p2_out), ("N".into(), total)];
            }
        }
        res.rows.push(row);
    }
    let mut cols = vec!["alpha", "power", "N", "N1", "N2", "delta", "p1", "p2"];
    if test == "fisher" {
        cols = vec!["alpha", "alpha_a", "power", "N", "N1", "N2", "delta", "p1", "p2"];
    }
    if c.nratio_given {
        // nratio optional not default shown in examples? Stata default table includes nratio? skip
    }
    if mode != Mode::EffectSize {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: p2 = p1 versus Ha: p2 != p1",
            "H0: p2 = p1 versus Ha: p2 > p1",
            "H0: p2 = p1 versus Ha: p2 < p1",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

fn fisher_alpha(n1: i64, n2: i64, p1: f64, _p2: f64, alpha: f64, onesided: bool, dir_upper: bool) -> f64 {
    // actual type I error for Fisher exact test under p1=p2 at null; compute using conditional distribution.
    // Approximate by calling fisher_power with both probabilities = p1 (null) -> observed alpha.
    fisher_power(n1, n2, p1, p1, alpha, onesided, dir_upper)
}

// ---------------------------------------------------------------------------
// power pairedproportions
// ---------------------------------------------------------------------------

pub fn eval_pairedproportions(
    args: &str,
    opts: &[Opt],
    c: &Common,
) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let p1_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let p2_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let corr_list = opt_f64_list(opts, &["corr"])?;
    let oratio_list = opt_f64_list(opts, &["oratio"])?;
    let prdisc_list = opt_f64_list(opts, &["prdiscordant"])?;
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let ratio_list = opt_f64_list(opts, &["ratio"])?;
    let effect = opt_str(opts, &["effect"]).unwrap_or_else(|| "diff".into());
    let have_corr = corr_list.is_some() || oratio_list.is_some();

    let mut dims = Vec::new();
    if let Some(v) = p1_in { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "p1", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = p2_in { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "p2", &vals, vals.len() > 1); let _=v; }
    if let Some(ref v) = corr_list { standard_dim(&mut dims, "corr", v, v.len() > 1); }
    if let Some(ref v) = oratio_list { standard_dim(&mut dims, "oratio", v, v.len() > 1); }
    if let Some(ref v) = prdisc_list { standard_dim(&mut dims, "prdiscordant", v, v.len() > 1); }
    if let Some(ref v) = diff_list { standard_dim(&mut dims, "diff", v, v.len() > 1); }
    if let Some(ref v) = ratio_list { standard_dim(&mut dims, "ratio", v, v.len() > 1); }
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    if let Some(v) = p1_in { base.insert("p1".into(), v); }
    if let Some(v) = p2_in { base.insert("p2".into(), v); }
    if let Some(ref v) = corr_list { base.insert("corr".into(), v[0]); }
    if let Some(ref v) = oratio_list { base.insert("oratio".into(), v[0]); }
    if let Some(ref v) = prdisc_list { base.insert("prdiscordant".into(), v[0]); }
    if let Some(ref v) = diff_list { base.insert("diff".into(), v[0]); }
    if let Some(ref v) = ratio_list { base.insert("ratio".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        "Large-sample McNemar's test",
        if have_corr {
            match (c.onesided, c.direction.as_str()) {
                (false, _) => "H0: p+1 = p1+ versus Ha: p+1 != p1+",
                (true, "lower") => "H0: p+1 = p1+ versus Ha: p+1 < p1+",
                (true, _) => "H0: p+1 = p1+ versus Ha: p+1 > p1+",
            }
        } else {
            match (c.onesided, c.direction.as_str()) {
                (false, _) => "H0: p21 = p12 versus Ha: p21 != p12",
                (true, "lower") => "H0: p21 = p12 versus Ha: p21 < p12",
                (true, _) => "H0: p21 = p12 versus Ha: p21 > p12",
            }
        },
        "pairedproportions",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a two-sample paired-proportions test".into(),
        Mode::Power => "Estimated power for a two-sample paired-proportions test".into(),
        Mode::EffectSize => "Estimated target parameters for a two-sample paired-proportions test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target proportions:".into(),
    };
    res.macros.push(("effect".into(), effect.clone()));

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let p1 = sc.get("p1").copied().unwrap_or(0.0);
        let corr = sc.get("corr").copied().unwrap_or(0.0);
        let p2_in = sc.get("p2").copied();
        let oratio = sc.get("oratio").copied();
        let prdisc = sc.get("prdiscordant").copied().or_else(|| prdisc_list.as_ref().map(|v| v[0]));
        let n_in = sc.get("N").copied();
        let (p2, p12, p21, pdisc, pdiff) = if !have_corr {
            let p12v = p1;
            let p21v = if let Some(v) = p2_in {
                v
            } else if let Some(d) = sc.get("diff").copied() {
                p12v + d
            } else if let Some(rr) = sc.get("ratio").copied() {
                p12v * rr
            } else if let Some(pd) = prdisc {
                pd - p12v
            } else {
                return Err("pairedproportions requires p21, diff(), ratio(), or prdiscordant()".into());
            };
            (p21v, p12v, p21v, p12v + p21v, p21v - p12v)
        } else {
            let p2v = if let Some(v) = p2_in {
                v
            } else if let Some(or) = oratio {
                // Marginal odds ratio: p2/(1-p2) = or * p1/(1-p1)
                or * p1 / (1.0 - p1 + or * p1)
            } else if let Some(pd) = prdisc {
                let f = |p2: f64| -> f64 {
                    let p12 = p1 * (1.0 - p2) - corr * (p1 * (1.0 - p1) * p2 * (1.0 - p2)).sqrt();
                    let p21 = p12 + p2 - p1;
                    p12 + p21 - pd
                };
                let mut lo = 0.0001;
                let mut hi = 0.9999;
                for _ in 0..100 {
                    let mid = 0.5 * (lo + hi);
                    if f(mid) > 0.0 { hi = mid; } else { lo = mid; }
                }
                0.5 * (lo + hi)
            } else {
                return Err("pairedproportions requires p2, oratio(), or prdiscordant()".into());
            };
            let p12 = p1 * (1.0 - p2v) - corr * (p1 * (1.0 - p1) * p2v * (1.0 - p2v)).sqrt();
            let p21 = p12 + p2v - p1;
            (p2v, p12, p21, p12 + p21, p21 - p12)
        };
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, pdiff);
        let denom = (pdisc - pdiff * pdiff).max(1e-12).sqrt();
        let power_fn = |n: f64| -> f64 {
            let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
            let u = (pdiff * n.sqrt() - z * pdisc.sqrt()) / denom;
            let l = (-pdiff * n.sqrt() - z * pdisc.sqrt()) / denom;
            if one {
                if dir_u { norm_cdf(u) } else { norm_cdf(l) }
            } else {
                norm_cdf(u) + norm_cdf(l)
            }
        };
        let delta_disp = if effect.starts_with("or") {
            p2 * (1.0 - p1) / (p1 * (1.0 - p2))
        } else {
            pdiff
        };
        let dir_u_pp = effective_dir_upper(c, pdiff);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u_pp);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("p1", p1);
        row.put("p2", p2);
        row.put("delta", delta_disp);
        row.put("p12", p12);
        row.put("p21", p21);
        row.put("pdisc", pdisc);
        if corr != 0.0 { row.put("corr", corr); }
        match mode {
            Mode::SampleSize => {
                let n = solve_n_one_sample(power_fn, power_t, c.nfractional, 1.0, c.solver_opts())?;
                row.put("N", n);
                row.put("p12", p12);
                row.put("p21", p21);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), delta_disp),
                ];
                if have_corr {
                    row.study.push(("p1".into(), p1));
                    row.study.push(("p2".into(), p2));
                    if corr != 0.0 { row.study.push(("corr".into(), corr)); }
                } else {
                    row.study.push(("p12".into(), p12));
                    row.study.push(("p21".into(), p21));
                }
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta_disp), ("p12".into(), p12), ("p21".into(), p21)];
            }
            Mode::Power => {
                let n = n_in.ok_or("n() required")?;
                let pw = power_fn(n);
                row.put("N", n);
                row.put("power", pw);
                row.put("p12", p12);
                row.put("p21", p21);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), n),
                    ("delta".into(), delta_disp),
                ];
                if have_corr {
                    row.study.push(("p1".into(), p1));
                    row.study.push(("p2".into(), p2));
                    if corr != 0.0 { row.study.push(("corr".into(), corr)); }
                } else {
                    row.study.push(("p12".into(), p12));
                    row.study.push(("p21".into(), p21));
                }
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta_disp), ("p12".into(), p12), ("p21".into(), p21)];
            }
            Mode::EffectSize => {
                let n = n_in.ok_or("n() required")?;
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                if !have_corr && p1_in.is_none() {
                    let pd = prdisc.ok_or("prdiscordant() required")?;
                    let eval_d = |d: f64| -> f64 {
                        let p12v = (pd - d) / 2.0;
                        let p21v = (pd + d) / 2.0;
                        if p12v <= 0.0 || p21v <= 0.0 { return 0.0; }
                        let den = (pd - d * d).max(1e-12).sqrt();
                        let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
                        let u = (d * n.sqrt() - z * pd.sqrt()) / den;
                        let l = (-d * n.sqrt() - z * pd.sqrt()) / den;
                        if one { if sign > 0.0 { norm_cdf(u) } else { norm_cdf(l) } } else { norm_cdf(u) + norm_cdf(l) }
                    };
                    let mut hi = 0.001;
                    while eval_d(sign * hi) < power_t && hi < pd { hi = (hi * 1.5).min(pd * 0.999); }
                    let mut lo = 0.0;
                    for _ in 0..100 {
                        let mid = 0.5 * (lo + hi);
                        if eval_d(sign * mid) < power_t { lo = mid; } else { hi = mid; }
                    }
                    let d_out = sign * 0.5 * (lo + hi);
                    let p12o = (pd - d_out) / 2.0;
                    let p21o = (pd + d_out) / 2.0;
                    row.put("N", n);
                    row.put("delta", d_out);
                    row.put("p12", p12o);
                    row.put("p21", p21o);
                    row.study = vec![
                        ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                        ("p12+p21".into(), pd),
                    ];
                    row.result = vec![("delta".into(), d_out), ("p12".into(), p12o), ("p21".into(), p21o)];
                    row.r_scalars = vec![("delta".into(), d_out), ("p12".into(), p12o), ("p21".into(), p21o), ("N".into(), n)];
                    res.rows.push(row);
                    continue;
                }
                // Solve by scanning p2 with corr fixed.
                let eval = |p2_abs: f64| -> f64 {
                    let p2v = if sign > 0.0 { p1 + p2_abs } else { p1 - p2_abs };
                    if !(p2v > 0.0 && p2v < 1.0) { return 0.0; }
                    let p12 = p1 * (1.0 - p2v) - corr * (p1 * (1.0 - p1) * p2v * (1.0 - p2v)).sqrt();
                    let p21 = p12 + p2v - p1;
                    let pd = p12 + p21;
                    let pdiff = p21 - p12;
                    let den = (pd - pdiff * pdiff).max(1e-12).sqrt();
                    let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
                    let u = (pdiff * n.sqrt() - z * pd.sqrt()) / den;
                    let l = (-pdiff * n.sqrt() - z * pd.sqrt()) / den;
                    if one { if sign > 0.0 { norm_cdf(u) } else { norm_cdf(l) } } else { norm_cdf(u) + norm_cdf(l) }
                };
                let mut hi = 0.001;
                while eval(hi) < power_t && hi < 0.999 {
                    hi = (hi * 2.0).min(0.999);
                }
                let mut lo = 0.0;
                for _ in 0..100 {
                    let mid = 0.5 * (lo + hi);
                    if eval(mid) < power_t { lo = mid; } else { hi = mid; }
                }
                let p2_abs = 0.5 * (lo + hi);
                let p2_out = if sign > 0.0 { p1 + p2_abs } else { p1 - p2_abs };
                let p12o = p1 * (1.0 - p2_out) - corr * (p1 * (1.0 - p1) * p2_out * (1.0 - p2_out)).sqrt();
                let p21o = p12o + p2_out - p1;
                let pdiff_out = p21o - p12o;
                let delta_out = if effect.starts_with("or") {
                    p2_out * (1.0 - p1) / (p1 * (1.0 - p2_out))
                } else { pdiff_out };
                row.put("N", n);
                row.put("p2", p2_out);
                row.put("delta", delta_out);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), n),
                    ("p1".into(), p1),
                ];
                if corr != 0.0 { row.study.push(("corr".into(), corr)); }
                row.result = vec![("delta".into(), delta_out), ("p2".into(), p2_out)];
                row.r_scalars = vec![("delta".into(), delta_out), ("p2".into(), p2_out), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "N", "delta", "p1", "p2", "corr"];
    if have_corr {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: p+1 = p1+ versus Ha: p+1 != p1+",
            "H0: p+1 = p1+ versus Ha: p+1 > p1+",
            "H0: p+1 = p1+ versus Ha: p+1 < p1+",
        );
    } else {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: p21 = p12 versus Ha: p21 != p12",
            "H0: p21 = p12 versus Ha: p21 > p12",
            "H0: p21 = p12 versus Ha: p21 < p12",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power onevariance / twovariances
// ---------------------------------------------------------------------------

pub fn eval_onevariance(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let sd_scale = has_opt_in(opts, &["sd"]);
    let v0_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let va_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let ratio_list = opt_f64_list(opts, &["ratio"])?;
    let mut dims = Vec::new();
    if let Some(v) = v0_in { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "v0_in", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = va_in { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "va_in", &vals, vals.len() > 1); let _=v; }
    if let Some(ref v) = ratio_list { standard_dim(&mut dims, "ratio", v, v.len() > 1); }
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    if let Some(v) = v0_in { base.insert("v0_in".into(), v); }
    if let Some(v) = va_in { base.insert("va_in".into(), v); }
    if let Some(ref v) = ratio_list { base.insert("ratio".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        "Chi-squared test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: sigma2 = sigma20 versus Ha: sigma2 != sigma20",
            (true, "lower") => "H0: sigma2 = sigma20 versus Ha: sigma2 < sigma20",
            (true, _) => "H0: sigma2 = sigma20 versus Ha: sigma2 > sigma20",
        },
        "onevariance",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a one-sample variance test".into(),
        Mode::Power => "Estimated power for a one-sample variance test".into(),
        Mode::EffectSize => "Estimated target variance for a one-sample variance test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target variance:".into(),
    };
    if mode == Mode::EffectSize {
        res.hypothesis = match c.direction.as_str() {
            "lower" => "H0: sigma2 = sigma20 versus Ha: sigma2 != sigma20; sigma2_a < sigma20".into(),
            _ => "H0: sigma2 = sigma20 versus Ha: sigma2 != sigma20; sigma2_a > sigma20".into(),
        };
    }
    let power_fn_v = |n: f64, v0: f64, va: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        let df = n - 1.0;
        if df <= 0.0 { return 0.0; }
        let r = v0 / va;
        let crit_hi = chi2_inv(1.0 - alpha / if one { 1.0 } else { 2.0 }, df);
        let crit_lo = chi2_inv(alpha / if one { 1.0 } else { 2.0 }, df);
        if one {
            if dir_u {
                1.0 - chi2_cdf(r * crit_hi, df)
            } else {
                chi2_cdf(r * crit_lo, df)
            }
        } else {
            (1.0 - chi2_cdf(r * crit_hi, df) + chi2_cdf(r * crit_lo, df)).clamp(0.0, 1.0)
        }
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let v0_raw = sc.get("v0_in").copied().unwrap_or(1.0);
        let v0 = if sd_scale { v0_raw * v0_raw } else { v0_raw };
        let va = if let Some(va_raw) = sc.get("va_in").copied() {
            if sd_scale { va_raw * va_raw } else { va_raw }
        } else if let Some(r) = sc.get("ratio").copied() {
            v0 * r
        } else {
            v0
        };
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, va - v0);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("v0", v0);
        row.put("va", va);
        let delta_disp = if sd_scale { (va / v0).sqrt() } else { va / v0 };
        row.put("delta", delta_disp);
        match mode {
            Mode::SampleSize => {
                let f = |n: f64| power_fn_v(n, v0, va, alpha, one, dir_u) - power_t;
                let mut hi = 3.0;
                while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                let n_root = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                let n = if c.nfractional { n_root } else { n_root.ceil() };
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), delta_disp),
                    ("v0".into(), v0),
                    ("va".into(), va),
                ];
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta_disp)];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_fn_v(n, v0, va, alpha, one, dir_u);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), n),
                    ("delta".into(), delta_disp),
                    ("v0".into(), v0),
                    ("va".into(), va),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta_disp)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                // solve va
                let f = |ratio_abs: f64| -> f64 {
                    let va_t = if sign > 0.0 { v0 * (1.0 + ratio_abs) } else { v0 / (1.0 + ratio_abs) };
                    power_fn_v(n, v0, va_t, alpha, one, sign > 0.0) - power_t
                };
                let mut hi = 0.1;
                while f(hi) < 0.0 && hi < 1e6 { hi *= 2.0; }
                let r = solve_root_with(f, 1e-6, hi, c.solver_opts())?;
                let va_out = if sign > 0.0 { v0 * (1.0 + r) } else { v0 / (1.0 + r) };
                let delta_out = if sd_scale { (va_out / v0).sqrt() } else { va_out / v0 };
                row.put("N", n);
                row.put("va", va_out);
                row.put("delta", delta_out);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), n),
                    ("v0".into(), v0),
                ];
                if sd_scale {
                    row.result = vec![("delta".into(), delta_out), ("sd_a".into(), va_out.sqrt())];
                } else {
                    row.result = vec![("delta".into(), delta_out), ("va".into(), va_out)];
                }
                row.r_scalars = vec![("delta".into(), delta_out), ("va".into(), va_out), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "N", "delta", "v0", "va"];
    if sd_scale {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: s = s0 versus Ha: s != s0",
            "H0: s = s0 versus Ha: s > s0",
            "H0: s = s0 versus Ha: s < s0",
        );
    } else {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: v = v0 versus Ha: v != v0",
            "H0: v = v0 versus Ha: v > v0",
            "H0: v = v0 versus Ha: v < v0",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

pub fn eval_twovariances(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let sd_scale = has_opt_in(opts, &["sd"]);
    let v1_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let v2_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let ratio_list = opt_f64_list(opts, &["ratio"])?;
    let mut dims = Vec::new();
    if let Some(v) = v1_in { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "v1_in", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = v2_in { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "v2_in", &vals, vals.len() > 1); let _=v; }
    if let Some(ref v) = ratio_list { standard_dim(&mut dims, "ratio", v, v.len() > 1); }
    push_common_dims(c, mode, &mut dims, true);
    let mut base = scenario_base(c, mode, true);
    if let Some(v) = v1_in { base.insert("v1_in".into(), v); }
    if let Some(v) = v2_in { base.insert("v2_in".into(), v); }
    if let Some(ref v) = ratio_list { base.insert("ratio".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        "F test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: sigma2 = sigma1 versus Ha: sigma2 != sigma1",
            (true, "lower") => "H0: sigma2 = sigma1 versus Ha: sigma2 < sigma1",
            (true, _) => "H0: sigma2 = sigma1 versus Ha: sigma2 > sigma1",
        },
        "twovariances",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample sizes for a two-sample variances test".into(),
        Mode::Power => "Estimated power for a two-sample variances test".into(),
        Mode::EffectSize => "Estimated target variance for a two-sample variances test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target variance:".into(),
    };
    let power_fn_f = |n1: f64, n2: f64, v1: f64, v2: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        let df1 = n1 - 1.0;
        let df2 = n2 - 1.0;
        if df1 <= 0.0 || df2 <= 0.0 { return 0.0; }
        let r = v1 / v2;
        let crit_hi = f_inv_lower(df1, df2, 1.0 - alpha / if one { 1.0 } else { 2.0 });
        let crit_lo = f_inv_lower(df1, df2, alpha / if one { 1.0 } else { 2.0 });
        if one {
            if dir_u { 1.0 - f_cdf(r * crit_hi, df1, df2) } else { f_cdf(r * crit_lo, df1, df2) }
        } else {
            (1.0 - f_cdf(r * crit_hi, df1, df2) + f_cdf(r * crit_lo, df1, df2)).clamp(0.0, 1.0)
        }
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let v1_raw = sc.get("v1_in").copied().unwrap_or(1.0);
        let v1 = if sd_scale { v1_raw * v1_raw } else { v1_raw };
        let v2 = if let Some(v) = sc.get("v2_in").copied() {
            if sd_scale { v * v } else { v }
        } else if let Some(r) = sc.get("ratio").copied() {
            v1 * r
        } else { v1 };
        let nratio = sc.get("nratio").copied().unwrap_or(1.0);
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, v2 - v1);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("v1", v1);
        row.put("v2", v2);
        let delta_disp = if sd_scale { (v2 / v1).sqrt() } else { v2 / v1 };
        row.put("delta", delta_disp);
        if nratio != 1.0 || c.nratio_given { row.put("nratio", nratio); }
        match mode {
            Mode::SampleSize => {
                let (n1, n2) = if c.compute.as_deref() == Some("n2") {
                    let n1f = sc.get("N1_in").copied().or_else(|| c.n1.as_ref().map(|v| v[0])).ok_or("n1() required")?;
                    let f = |n2: f64| power_fn_f(n1f, n2, v1, v2, alpha, one, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let n2 = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    (n1f, if c.nfractional { n2 } else { n2.ceil() })
                } else if c.compute.as_deref() == Some("n1") {
                    let n2f = sc.get("N2_in").copied().or_else(|| c.n2.as_ref().map(|v| v[0])).ok_or("n2() required")?;
                    let f = |n1: f64| power_fn_f(n1, n2f, v1, v2, alpha, one, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let n1 = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    (if c.nfractional { n1 } else { n1.ceil() }, n2f)
                } else {
                    let f = |n1: f64| power_fn_f(n1, nratio * n1, v1, v2, alpha, one, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let n1f = solve_root_with(f, 2.0001, hi, c.solver_opts())?;
                    if c.nfractional { (n1f, nratio * n1f) } else { (n1f.ceil(), (nratio * n1f).ceil()) }
                };
                let total = n1 + n2;
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), delta_disp),
                    ("v1".into(), v1),
                    ("v2".into(), v2),
                ];
                if nratio != 1.0 { row.study.push(("N2/N1".into(), nratio)); }
                row.result = vec![("N".into(), total), ("N1".into(), n1), ("N2".into(), n2)];
                row.r_scalars = vec![("N".into(), total), ("N1".into(), n1), ("N2".into(), n2), ("delta".into(), delta_disp)];
            }
            Mode::Power => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let pw = power_fn_f(n1, n2, v1, v2, alpha, one, dir_u);
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("power", pw);
                let mut study = vec![("alpha".into(), alpha)];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("delta".into(), delta_disp));
                study.push(("v1".into(), v1));
                study.push(("v2".into(), v2));
                row.study = study;
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), total), ("N1".into(), n1), ("N2".into(), n2)];
            }
            Mode::EffectSize => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let f = |ratio_abs: f64| -> f64 {
                    let v2t = if sign > 0.0 { v1 * (1.0 + ratio_abs) } else { v1 / (1.0 + ratio_abs) };
                    power_fn_f(n1, n2, v1, v2t, alpha, one, sign > 0.0) - power_t
                };
                let mut hi = 0.1;
                while f(hi) < 0.0 && hi < 1e6 { hi *= 2.0; }
                let r = solve_root_with(f, 1e-6, hi, c.solver_opts())?;
                let v2_out = if sign > 0.0 { v1 * (1.0 + r) } else { v1 / (1.0 + r) };
                let delta_out = if sd_scale { (v2_out / v1).sqrt() } else { v2_out / v1 };
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("v2", v2_out);
                row.put("delta", delta_out);
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                ];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("v1".into(), v1));
                row.study = study;
                row.result = vec![("delta".into(), delta_out), ("v2".into(), v2_out)];
                row.r_scalars = vec![("delta".into(), delta_out), ("v2".into(), v2_out), ("N".into(), total)];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "N", "N1", "N2", "delta", "v1", "v2"];
    if sd_scale {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: s2 = s1 versus Ha: s2 != s1",
            "H0: s2 = s1 versus Ha: s2 > s1",
            "H0: s2 = s1 versus Ha: s2 < s1",
        );
    } else {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: v2 = v1 versus Ha: v2 != v1",
            "H0: v2 = v1 versus Ha: v2 > v1",
            "H0: v2 = v1 versus Ha: v2 < v1",
        );
    }
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power onecorrelation / twocorrelations
// ---------------------------------------------------------------------------

pub fn eval_onecorrelation(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let r0_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let ra_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let mut dims = Vec::new();
    if let Some(v) = r0_in { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "r0", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = ra_in { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "ra", &vals, vals.len() > 1); let _=v; }
    if let Some(ref v) = diff_list { standard_dim(&mut dims, "diff", v, v.len() > 1); }
    push_common_dims(c, mode, &mut dims, false);
    let mut base = scenario_base(c, mode, false);
    if let Some(v) = r0_in { base.insert("r0".into(), v); }
    if let Some(v) = ra_in { base.insert("ra".into(), v); }
    if let Some(ref v) = diff_list { base.insert("diff".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);
    let mut res = base_result(
        "",
        "Fisher's z test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: rho = rho0 versus Ha: rho != rho0",
            (true, "lower") => "H0: rho = rho0 versus Ha: rho < rho0",
            (true, _) => "H0: rho = rho0 versus Ha: rho > rho0",
        },
        "onecorrelation",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a one-sample correlation test".into(),
        Mode::Power => "Estimated power for a one-sample correlation test".into(),
        Mode::EffectSize => "Estimated target correlation for a one-sample correlation test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target correlation:".into(),
    };
    let power_fn = |n: f64, dz: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        if n <= 3.0 { return 0.0; }
        let se = 1.0 / (n - 3.0).sqrt();
        let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
        let u = dz / se - z;
        let l = -dz / se - z;
        if one {
            if dir_u { norm_cdf(u) } else { norm_cdf(l) }
        } else {
            norm_cdf(u) + norm_cdf(l)
        }
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let r0 = sc.get("r0").copied().unwrap_or(0.0);
        let ra = sc.get("ra").copied().unwrap_or_else(|| {
            r0 + sc.get("diff").copied().unwrap_or(0.0)
        });
        let dz = ra.atanh() - r0.atanh();
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, dz);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("rho0", r0);
        row.put("rhoa", ra);
        row.put("delta", ra - r0);
        match mode {
            Mode::SampleSize => {
                let f = |n: f64| power_fn(n, dz, alpha, one, dir_u) - power_t;
                let mut hi = 4.0;
                while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                let n = solve_root_with(f, 3.0001, hi, c.solver_opts())?;
                let n = if c.nfractional { n } else { n.ceil() };
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), ra - r0),
                    ("rho0".into(), r0),
                    ("rhoa".into(), ra),
                ];
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), ra - r0)];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_fn(n, dz, alpha, one, dir_u);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("N".into(), n),
                    ("delta".into(), ra - r0),
                    ("rho0".into(), r0),
                    ("rhoa".into(), ra),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), ra - r0)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_delta_abs(|d| power_fn(n, d, alpha, one, true), power_t, c.solver_opts())?;
                let dz_out = sign * d_abs;
                let ra_out = (r0.atanh() + dz_out).tanh();
                row.put("N", n);
                row.put("rhoa", ra_out);
                row.put("delta", ra_out - r0);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("N".into(), n),
                    ("rho0".into(), r0),
                ];
                row.result = vec![("delta".into(), ra_out - r0), ("rhoa".into(), ra_out)];
                row.r_scalars = vec![("delta".into(), ra_out - r0), ("rhoa".into(), ra_out), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "N", "delta", "rho0", "rhoa"];
    dir_tracker.apply(
        &mut res,
        c,
        "H0: r = r0 versus Ha: r != r0",
        "H0: r = r0 versus Ha: r > r0",
        "H0: r = r0 versus Ha: r < r0",
    );
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}

pub fn eval_twocorrelations(args: &str, _opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = parse_positional(args);
    let r1_in = if !pos.is_empty() { Some(parse_numlist(&pos[0])?[0]) } else { None };
    let r2_in = if pos.len() >= 2 { Some(parse_numlist(&pos[1])?[0]) } else { None };
    let mut dims = Vec::new();
    if let Some(v) = r1_in { let vals = parse_numlist(&pos[0])?; standard_dim(&mut dims, "r1", &vals, vals.len() > 1); let _=v; }
    if let Some(v) = r2_in { let vals = parse_numlist(&pos[1])?; standard_dim(&mut dims, "r2", &vals, vals.len() > 1); let _=v; }
    push_common_dims(c, mode, &mut dims, true);
    let mut base = scenario_base(c, mode, true);
    if let Some(v) = r1_in { base.insert("r1".into(), v); }
    if let Some(v) = r2_in { base.insert("r2".into(), v); }
    let scenarios = expand_combos(&dims, c.parallel, &base);
    let mut res = base_result(
        "",
        "Fisher's z test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: rho2 = rho1 versus Ha: rho2 != rho1",
            (true, "lower") => "H0: rho2 = rho1 versus Ha: rho2 < rho1",
            (true, _) => "H0: rho2 = rho1 versus Ha: rho2 > rho1",
        },
        "twocorrelations",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample sizes for a two-sample correlations test".into(),
        Mode::Power => "Estimated power for a two-sample correlations test".into(),
        Mode::EffectSize => "Estimated target correlation for a two-sample correlations test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target correlation:".into(),
    };
    let power_fn = |n1: f64, n2: f64, dz: f64, alpha: f64, one: bool, dir_u: bool| -> f64 {
        if n1 <= 3.0 || n2 <= 3.0 { return 0.0; }
        let se = (1.0 / (n1 - 3.0) + 1.0 / (n2 - 3.0)).sqrt();
        let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
        let u = dz / se - z;
        let l = -dz / se - z;
        if one { if dir_u { norm_cdf(u) } else { norm_cdf(l) } } else { norm_cdf(u) + norm_cdf(l) }
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let r1 = sc.get("r1").copied().unwrap_or(0.0);
        let r2 = sc.get("r2").copied().unwrap_or(r1);
        let dz = r2.atanh() - r1.atanh();
        let nratio = sc.get("nratio").copied().unwrap_or(1.0);
        let one = c.onesided;
        let dir_u = effective_dir_upper(c, dz);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        push_common_row_fields(&mut row, alpha, power_t);
        row.put("rho1", r1);
        row.put("rho2", r2);
        row.put("delta", r2 - r1);
        if nratio != 1.0 || c.nratio_given { row.put("nratio", nratio); }
        match mode {
            Mode::SampleSize => {
                if dz.abs() < 1e-12 {
                    return Err("rho1 and rho2 must differ".into());
                }
                if one && c.direction_given && ((dir_u && dz < 0.0) || (!dir_u && dz > 0.0)) {
                    return Err("effect size direction disagrees with direction() option".into());
                }
                let (n1, n2) = if c.compute.as_deref() == Some("n1") {
                    let n2f = sc.get("N2_in").copied().or_else(|| c.n2.as_ref().map(|v| v[0])).ok_or("n2() required")?;
                    if n2f <= 3.0 {
                        return Err("n2() must be greater than 3".into());
                    }
                    let se_part = 1.0 / (n2f - 3.0);
                    let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
                    let zb = inv_normal(power_t);
                    let n1 = if one {
                        let rhs = (dz / (z + zb)).powi(2) - se_part;
                        if rhs <= 0.0 {
                            return Err("target power cannot be achieved with the specified n2()".into());
                        }
                        3.0 + 1.0 / rhs
                    } else {
                        let f = |n1: f64| power_fn(n1, n2f, dz, alpha, one, dir_u) - power_t;
                        let mut hi = 4.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        solve_root_with(f, 3.0001, hi, c.solver_opts())?
                    };
                    (if c.nfractional { n1 } else { n1.ceil() }, n2f)
                } else if c.compute.as_deref() == Some("n2") {
                    let n1f = sc.get("N1_in").copied().or_else(|| c.n1.as_ref().map(|v| v[0])).ok_or("n1() required")?;
                    if n1f <= 3.0 {
                        return Err("n1() must be greater than 3".into());
                    }
                    let se_part = 1.0 / (n1f - 3.0);
                    let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
                    let zb = inv_normal(power_t);
                    let n2 = if one {
                        let rhs = (dz / (z + zb)).powi(2) - se_part;
                        if rhs <= 0.0 {
                            return Err("target power cannot be achieved with the specified n1()".into());
                        }
                        3.0 + 1.0 / rhs
                    } else {
                        let f = |n2: f64| power_fn(n1f, n2, dz, alpha, one, dir_u) - power_t;
                        let mut hi = 4.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        solve_root_with(f, 3.0001, hi, c.solver_opts())?
                    };
                    (n1f, if c.nfractional { n2 } else { n2.ceil() })
                } else {
                    let f = |n1: f64| power_fn(n1, nratio * n1, dz, alpha, one, dir_u) - power_t;
                    let mut hi = 4.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let n1f = solve_root_with(f, 3.0001, hi, c.solver_opts())?;
                    if c.nfractional { (n1f, nratio * n1f) } else { (n1f.ceil(), (nratio * n1f).ceil()) }
                };
                let total = n1 + n2;
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                    ("delta".into(), r2 - r1),
                    ("rho1".into(), r1),
                    ("rho2".into(), r2),
                ];
                row.result = if c.compute.as_deref() == Some("n1") {
                    vec![("N".into(), total), ("N1".into(), n1)]
                } else if c.compute.as_deref() == Some("n2") {
                    vec![("N".into(), total), ("N2".into(), n2)]
                } else {
                    vec![("N".into(), total), ("N1".into(), n1), ("N2".into(), n2)]
                };
                row.r_scalars = vec![("N".into(), total), ("N1".into(), n1), ("N2".into(), n2), ("delta".into(), r2 - r1)];
            }
            Mode::Power => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let pw = power_fn(n1, n2, dz, alpha, one, dir_u);
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("power", pw);
                let mut study = vec![("alpha".into(), alpha)];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("delta".into(), r2 - r1));
                study.push(("rho1".into(), r1));
                study.push(("rho2".into(), r2));
                row.study = study;
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), total), ("N1".into(), n1), ("N2".into(), n2)];
            }
            Mode::EffectSize => {
                let ts = resolve_two_sample_n(&sc, nratio, c.nfractional)?;
                let (n1, n2, adjusted) = (ts.n1, ts.n2, ts.adjusted);
                let total = n1 + n2;
                push_actual_two_sample(&mut row, n1, n2, adjusted);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_delta_abs(
                    |d| power_fn(n1, n2, sign * d, alpha, one, sign > 0.0),
                    power_t,
                    c.solver_opts(),
                )?;
                let r2_out = (r1.atanh() + sign * d_abs).tanh();
                row.put("N", total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("rho2", r2_out);
                row.put("delta", r2_out - r1);
                let mut study = vec![
                    ("alpha".into(), alpha),
                    ("power".into(), power_t),
                ];
                push_study_two_sample_n(&mut study, &ts, nratio, c.nratio_given);
                study.push(("rho1".into(), r1));
                row.study = study;
                row.result = vec![("delta".into(), r2_out - r1), ("rho2".into(), r2_out)];
                row.r_scalars = vec![("delta".into(), r2_out - r1), ("rho2".into(), r2_out), ("N".into(), total)];
            }
        }
        res.rows.push(row);
    }
    let cols = ["alpha", "power", "N", "N1", "N2", "delta", "rho1", "rho2"];
    dir_tracker.apply(
        &mut res,
        c,
        "H0: r2 = r1 versus Ha: r2 != r1",
        "H0: r2 = r1 versus Ha: r2 > r1",
        "H0: r2 = r1 versus Ha: r2 < r1",
    );
    finish_meta(&mut res, c, mode, &cols);
    Ok(res)
}
