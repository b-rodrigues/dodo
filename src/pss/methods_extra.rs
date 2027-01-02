//! Additional PSS methods: regression, ANOVA, survival, matched, and logistic designs.

use std::collections::HashMap;

use crate::matrix::StataMatrix;
use crate::pss::common::*;
use crate::pss::math::*;
use crate::pss::methods_basic::{mode_for, Mode};
use crate::pss::parse::{expand_combos, find_opt, parse_numlist, split_words_balanced, Opt};
use crate::pss::result::*;
use crate::regression::{ncf_cdf, nct_cdf};

fn effective_dir_upper(c: &Common, signed_effect: f64) -> bool {
    if c.direction_given {
        c.direction != "lower"
    } else {
        signed_effect >= 0.0
    }
}

fn opt_f64_list(opts: &[Opt], names: &[&str]) -> Result<Option<Vec<f64>>, String> {
    if let Some(o) = find_opt(opts, names) {
        Ok(Some(parse_numlist(o.inner.as_deref().unwrap_or(""))?))
    } else {
        Ok(None)
    }
}

fn opt_str(opts: &[Opt], names: &[&str]) -> Option<String> {
    find_opt(opts, names).map(|o| o.inner.as_deref().unwrap_or("").trim().to_ascii_lowercase())
}

fn opt_raw_str(opts: &[Opt], names: &[&str]) -> Option<String> {
    find_opt(opts, names).map(|o| o.inner.as_deref().unwrap_or("").trim().to_string())
}

fn opt_raw_str_spec(opts: &[Opt], specs: &[(&str, usize)]) -> Option<String> {
    crate::pss::parse::find_opt_spec(opts, specs).map(|o| o.inner.as_deref().unwrap_or("").trim().to_string())
}

fn lookup_matrix<'a>(
    matrices: &'a HashMap<String, StataMatrix>,
    name: &str,
) -> Option<&'a StataMatrix> {
    let trimmed = name.trim();
    if trimmed.is_empty() {
        return None;
    }
    matrices.get(trimmed).or_else(|| {
        matrices
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(trimmed))
            .map(|(_, v)| v)
    })
}

fn parse_nice(raw: &str) -> Result<Vec<f64>, String> {
    parse_numlist(&raw.replace(',', " "))
}

fn parse_rows(raw: &str) -> Result<Vec<Vec<f64>>, String> {
    let mut rows = Vec::new();
    for part in raw.split('\\') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        rows.push(parse_nice(p)?);
    }
    if rows.is_empty() {
        return Err("missing matrix specification".into());
    }
    let c = rows[0].len();
    for r in &rows {
        if r.len() != c {
            return Err("inconsistent row lengths in means specification".into());
        }
    }
    Ok(rows)
}

fn matrix_from_stata(m: &StataMatrix) -> Vec<Vec<f64>> {
    let mut out = Vec::new();
    for i in 0..m.rows {
        let mut row = Vec::new();
        for j in 0..m.cols {
            row.push(m.data[i * m.cols + j]);
        }
        out.push(row);
    }
    out
}

fn base_dims_common(c: &Common, mode: Mode, dims: &mut Vec<(String, Vec<f64>)>, two: bool) {
    if c.alpha.len() > 1 {
        dims.push(("alpha".into(), c.alpha.clone()));
    }
    if (mode == Mode::SampleSize || mode == Mode::EffectSize) && c.power.len() > 1 {
        dims.push(("power".into(), c.power.clone()));
    }
    if mode != Mode::SampleSize {
        if let Some(ref n) = c.n {
            if n.len() > 1 {
                dims.push(("N".into(), n.clone()));
            }
        }
        if let Some(ref n) = c.n1 {
            if n.len() > 1 {
                dims.push(("N1".into(), n.clone()));
            }
        }
        if let Some(ref n) = c.n2 {
            if n.len() > 1 {
                dims.push(("N2".into(), n.clone()));
            }
        }
    }
    if two && c.nratio.len() > 1 {
        dims.push(("nratio".into(), c.nratio.clone()));
    }
}

fn base_sc(c: &Common, mode: Mode, two: bool) -> HashMap<String, f64> {
    let mut b = HashMap::new();
    b.insert("alpha".into(), c.alpha[0]);
    b.insert("power".into(), c.power[0]);
    if two {
        b.insert("nratio".into(), c.nratio[0]);
    }
    if mode != Mode::SampleSize {
        if let Some(ref n) = c.n {
            b.insert("N".into(), n[0]);
        }
        if let Some(ref n) = c.n1 {
            b.insert("N1".into(), n[0]);
        }
        if let Some(ref n) = c.n2 {
            b.insert("N2".into(), n[0]);
        }
    }
    b
}

fn push_common_row(row: &mut PssRow, alpha: f64, power: f64) {
    row.put("alpha", alpha);
    row.put("power", power);
    row.put("beta", 1.0 - power);
}

fn finish(res: &mut PssResult, c: &Common, cols: &[&str]) {
    c.apply_common(res);
    res.default_columns = cols.iter().map(|s| s.to_string()).collect();
    res.supports_graph = true;
}

fn resolve_survival_n(
    sc: &HashMap<String, f64>,
    nratio: f64,
    nfractional: bool,
) -> Result<(f64, f64, f64, f64), String> {
    if let Some(n) = sc.get("N").copied() {
        let n1 = n / (1.0 + nratio);
        let n2 = n * nratio / (1.0 + nratio);
        Ok((n, n1, n2, nratio))
    } else if let Some(n1) = sc.get("N1").copied() {
        let n2 = sc.get("N2").copied().unwrap_or_else(|| {
            if nfractional { nratio * n1 } else { (nratio * n1).floor().max(1.0) }
        });
        Ok((n1 + n2, n1, n2, n2 / n1.max(1e-12)))
    } else if let Some(n2) = sc.get("N2").copied() {
        let n1 = if nfractional { n2 / nratio } else { (n2 / nratio).floor().max(1.0) };
        Ok((n1 + n2, n1, n2, n2 / n1.max(1e-12)))
    } else {
        Err("n() or n1() or n2() required".into())
    }
}

fn ncf_power(df1: f64, df2: f64, ncp: f64, alpha: f64) -> f64 {
    if df2 <= 0.0 || df1 <= 0.0 {
        return 0.0;
    }
    let crit = f_inv_lower(df1, df2, 1.0 - alpha);
    (1.0 - ncf_cdf(df1, df2, ncp.max(0.0), crit)).clamp(0.0, 1.0)
}

fn solve_n_ff<F: Fn(f64) -> f64>(
    f: F,
    target: f64,
    min: f64,
    frac: bool,
    s: SolverOpts,
) -> Result<f64, String> {
    if f(min) >= target {
        return Ok(if frac { min } else { min.ceil() });
    }
    let mut hi = (min + 10.0).max(10.0);
    while f(hi) < target && hi < 1e8 {
        hi *= 2.0;
    }
    let root = solve_root_with(|n| f(n) - target, min, hi, s)?;
    Ok(if frac { root } else { root.ceil() })
}

fn solve_variance_effect<F: Fn(f64) -> f64>(
    f: F,
    target: f64,
    s: SolverOpts,
) -> Result<f64, String> {
    let mut hi = 0.1;
    while f(hi) < target && hi < 1e8 {
        hi *= 2.0;
    }
    solve_root_with(|x| f(x) - target, 0.0, hi, s)
}

fn one_sided_power_z(z_signed: f64, alpha: f64, one: bool, dir_u: bool) -> f64 {
    let zc = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
    if one {
        if dir_u { norm_cdf(z_signed - zc) } else { norm_cdf(-z_signed - zc) }
    } else {
        (norm_cdf(z_signed - zc) + norm_cdf(-z_signed - zc)).clamp(0.0, 1.0)
    }
}

// ---------------------------------------------------------------------------
// power oneslope
// ---------------------------------------------------------------------------

pub fn eval_oneslope(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let sdx_list = opt_f64_list(opts, &["sdx"])?;
    let sdy_list = opt_f64_list(opts, &["sdy"])?;
    let sderr_list = opt_f64_list(opts, &["sderror"])?;
    let corr_list = opt_f64_list(opts, &["corr"])?;
    let mut dims = Vec::new();
    if !pos.is_empty() {
        let vals = parse_nice(&pos[0])?;
        if vals.len() > 1 { dims.push(("b0".into(), vals)); }
    }
    if pos.len() >= 2 {
        let vals = parse_nice(&pos[1])?;
        if vals.len() > 1 { dims.push(("ba".into(), vals)); }
    }
    if let Some(ref v) = diff_list {
        if v.len() > 1 { dims.push(("diff".into(), v.clone())); }
    }
    if let Some(ref v) = sdx_list {
        if v.len() > 1 { dims.push(("sdx".into(), v.clone())); }
    }
    if let Some(ref v) = sdy_list {
        if v.len() > 1 { dims.push(("sdy".into(), v.clone())); }
    }
    if let Some(ref v) = sderr_list {
        if v.len() > 1 { dims.push(("sderror".into(), v.clone())); }
    }
    if let Some(ref v) = corr_list {
        if v.len() > 1 { dims.push(("corr".into(), v.clone())); }
    }
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    if !pos.is_empty() { base.insert("b0".into(), parse_nice(&pos[0])?[0]); }
    if pos.len() >= 2 { base.insert("ba".into(), parse_nice(&pos[1])?[0]); }
    if let Some(ref v) = diff_list { base.insert("diff".into(), v[0]); }
    if let Some(ref v) = sdx_list { base.insert("sdx".into(), v[0]); }
    if let Some(ref v) = sdy_list { base.insert("sdy".into(), v[0]); }
    if let Some(ref v) = sderr_list { base.insert("sderror".into(), v[0]); }
    if let Some(ref v) = corr_list { base.insert("corr".into(), v[0]); }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        "t test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: b = b0 versus Ha: b != b0",
            (true, "lower") => "H0: b = b0 versus Ha: b < b0",
            (true, _) => "H0: b = b0 versus Ha: b > b0",
        },
        "oneslope",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a linear regression slope test".into(),
        Mode::Power => "Estimated power for a linear regression slope test".into(),
        Mode::EffectSize => "Estimated target slope for a linear regression slope test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target slope:".into(),
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let b0v = sc.get("b0").copied().unwrap_or(0.0);
        let bav = sc.get("ba").copied().unwrap_or_else(|| b0v + sc.get("diff").copied().unwrap_or(0.0));
        let sdx = sc.get("sdx").copied().unwrap_or(1.0);
        let sdy = sc.get("sdy").copied().unwrap_or(1.0);
        let sderr = if let Some(e) = sc.get("sderror").copied() {
            e
        } else if let Some(r) = sc.get("corr").copied() {
            // corr = b*sdx/sdy => residual variance = sdy^2*(1-r^2)
            (sdy * sdy * (1.0 - r * r)).max(0.0).sqrt()
        } else {
            (sdy * sdy - bav * bav * sdx * sdx).max(1e-12).sqrt()
        };
        let delta = (bav - b0v) * sdx / sderr;
        let dir_u = effective_dir_upper(c, bav - b0v);
        dir_tracker.record(dir_u);
        let power_n = |n: f64| -> f64 {
            let df = n - 2.0;
            if df <= 0.0 { return 0.0; }
            let ncp = delta * n.sqrt();
            if c.onesided {
                let crit = t_inv(1.0 - alpha, df);
                if dir_u { (1.0 - nct_cdf(df, ncp, crit)).clamp(0.0, 1.0) } else { nct_cdf(df, ncp, -crit).clamp(0.0, 1.0) }
            } else {
                let crit = t_inv(1.0 - alpha / 2.0, df);
                (1.0 - nct_cdf(df, ncp, crit) + nct_cdf(df, ncp, -crit)).clamp(0.0, 1.0)
            }
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("b0", b0v);
        row.put("ba", bav);
        row.put("delta", delta);
        row.put("sdx", sdx);
        row.put("sdy", sdy);
        row.put("sderror", sderr);
        match mode {
            Mode::SampleSize => {
                let n = solve_n_ff(power_n, power_t, 3.0001, c.nfractional, c.solver_opts())?;
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("b0".into(), b0v), ("ba".into(), bav), ("sdx".into(), sdx), ("sderror".into(), sderr),
                ];
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta)];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_n(n);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), delta),
                    ("b0".into(), b0v), ("ba".into(), bav), ("sdx".into(), sdx), ("sderror".into(), sderr),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_abs = solve_variance_effect(
                    |d| {
                        let df = n - 2.0;
                        let ncp = sign * d * n.sqrt();
                        if c.onesided {
                            let crit = t_inv(1.0 - alpha, df);
                            if sign > 0.0 {
                                (1.0 - nct_cdf(df, ncp, crit)).clamp(0.0, 1.0)
                            } else {
                                nct_cdf(df, ncp, -crit).clamp(0.0, 1.0)
                            }
                        } else {
                            let crit = t_inv(1.0 - alpha / 2.0, df);
                            (1.0 - nct_cdf(df, ncp, crit) + nct_cdf(df, ncp, -crit)).clamp(0.0, 1.0)
                        }
                    },
                    power_t,
                    c.solver_opts(),
                )?;
                let delta_out = sign * d_abs;
                let ba_out = b0v + delta_out * sderr / sdx;
                row.put("N", n);
                row.put("delta", delta_out);
                row.put("ba", ba_out);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                    ("b0".into(), b0v), ("sdx".into(), sdx), ("sderror".into(), sderr),
                ];
                row.result = vec![("delta".into(), delta_out), ("ba".into(), ba_out)];
                row.r_scalars = vec![("delta".into(), delta_out), ("ba".into(), ba_out), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    dir_tracker.apply(
        &mut res,
        c,
        "H0: b = b0 versus Ha: b != b0",
        "H0: b = b0 versus Ha: b > b0",
        "H0: b = b0 versus Ha: b < b0",
    );
    finish(&mut res, c, &["alpha", "power", "N", "delta", "b0", "ba", "sdx", "sderror"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power pcorr
// ---------------------------------------------------------------------------

pub fn eval_pcorr(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let r_in = if !pos.is_empty() { Some(parse_nice(&pos[0])?[0]) } else { None };
    let ntested = opt_f64_list(opts, &["ntested"])?.unwrap_or_else(|| vec![1.0]);
    let ncontrol = opt_f64_list(opts, &["ncontrol"])?.unwrap_or_else(|| vec![0.0]);
    let mut dims = Vec::new();
    if !pos.is_empty() {
        let v = parse_nice(&pos[0])?;
        if v.len() > 1 { dims.push(("rho".into(), v)); }
    }
    if ntested.len() > 1 { dims.push(("ntested".into(), ntested.clone())); }
    if ncontrol.len() > 1 { dims.push(("ncontrol".into(), ncontrol.clone())); }
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    if let Some(v) = r_in { base.insert("rho".into(), v); }
    base.insert("ntested".into(), ntested[0]);
    base.insert("ncontrol".into(), ncontrol[0]);
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        "Fisher's z test",
        match (c.onesided, c.direction.as_str()) {
            (false, _) => "H0: rho = 0 versus Ha: rho != 0",
            (true, "lower") => "H0: rho = 0 versus Ha: rho < 0",
            (true, _) => "H0: rho = 0 versus Ha: rho > 0",
        },
        "pcorr",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a partial correlation test".into(),
        Mode::Power => "Estimated power for a partial correlation test".into(),
        Mode::EffectSize => "Estimated target partial correlation for a partial correlation test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target partial correlation:".into(),
    };
    // Partial correlation test: noncentral F with df1 = ntested, df2 = n - ntested - ncontrol - 1,
    // noncentrality n * rho2/(1 - rho2).
    let power_fn = |n: f64, rho2: f64, p: f64, q: f64, alpha: f64, _one: bool, _dir_u: bool| -> f64 {
        let df1 = p;
        let df2 = n - p - q - 1.0;
        if df2 <= 0.0 || df1 <= 0.0 || rho2 <= 0.0 || rho2 >= 1.0 { return 0.0; }
        let delta = rho2 / (1.0 - rho2);
        ncf_power(df1, df2, n * delta, alpha)
    };
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let rho = sc.get("rho").copied().unwrap_or(0.0);
        let p = sc.get("ntested").copied().unwrap_or(1.0);
        let q = sc.get("ncontrol").copied().unwrap_or(0.0);
        let dir_u = if c.onesided { rho > 0.0 } else { c.direction != "lower" };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        let delta = if rho > 0.0 && rho < 1.0 { rho / (1.0 - rho) } else { rho };
        row.put("rho", rho);
        row.put("rho2_p", rho);
        row.put("ntested", p);
        row.put("ncontrol", q);
        row.put("delta", delta);
        match mode {
            Mode::SampleSize => {
                let f = |n: f64| power_fn(n, rho, p, q, alpha, c.onesided, dir_u) - power_t;
                let mut hi = (p + q + 4.0).max(5.0);
                while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                let n = solve_root_with(f, p + q + 3.0001, hi, c.solver_opts())?;
                let n = if c.nfractional { n } else { n.ceil() };
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("rho2_p".into(), rho), ("ncontrol".into(), q), ("ntested".into(), p),
                ];
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta), ("rho2_p".into(), rho)];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_fn(n, rho, p, q, alpha, c.onesided, dir_u);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), delta),
                    ("rho2_p".into(), rho), ("ncontrol".into(), q), ("ntested".into(), p),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta), ("rho2_p".into(), rho)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let df2 = n - p - q - 1.0;
                // Solve directly in delta = rho2 / (1 - rho2) in (0, inf) to avoid rho2 >= 1.
                let delta_out = solve_variance_effect(
                    |d| ncf_power(p, df2, n * d, alpha),
                    power_t,
                    c.solver_opts(),
                )?;
                let rho_out = delta_out / (1.0 + delta_out);
                row.put("N", n);
                row.put("rho", rho_out);
                row.put("rho2_p", rho_out);
                row.put("delta", delta_out);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                    ("rho2_p".into(), rho_out), ("ncontrol".into(), q), ("ntested".into(), p),
                ];
                row.result = vec![("delta".into(), delta_out), ("rho2_p".into(), rho_out)];
                row.r_scalars = vec![("delta".into(), delta_out), ("rho2_p".into(), rho_out), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    res.subtitle = "F test for partial correlation".into();
    res.hypothesis = "H0: rho2_p = 0 versus Ha: rho2_p != 0".into();
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for multiple linear regression".into(),
        Mode::Power => "Estimated power for multiple linear regression".into(),
        Mode::EffectSize => "Estimated effect size and target squared partial correlation for multiple linear regression".into(),
    };
    finish(&mut res, c, &["alpha", "power", "N", "delta", "rho2_p", "ntested", "ncontrol"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power rsquared
// ---------------------------------------------------------------------------

pub fn eval_rsquared(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let r2_in = if !pos.is_empty() { Some(parse_nice(&pos[0])?[0]) } else { None };
    let r2_alt = if pos.len() >= 2 { Some(parse_nice(&pos[1])?[0]) } else { None };
    let _ = r2_in;
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let ntested = opt_f64_list(opts, &["ntested"])?.unwrap_or_else(|| vec![1.0]);
    let ncontrol = opt_f64_list(opts, &["ncontrol"])?.unwrap_or_else(|| vec![0.0]);
    let mut dims = Vec::new();
    if !pos.is_empty() {
        let v = parse_nice(&pos[0])?;
        if v.len() > 1 { dims.push(("r2_R".into(), v)); }
    }
    if pos.len() >= 2 {
        let v = parse_nice(&pos[1])?;
        if v.len() > 1 { dims.push(("r2_T".into(), v)); }
    }
    if let Some(ref v) = diff_list { if v.len() > 1 { dims.push(("diff".into(), v.clone())); } }
    if ntested.len() > 1 { dims.push(("ntested".into(), ntested.clone())); }
    if ncontrol.len() > 1 { dims.push(("ncontrol".into(), ncontrol.clone())); }
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    if !pos.is_empty() { base.insert("r2_R".into(), parse_nice(&pos[0])?[0]); }
    if let Some(v) = r2_alt { base.insert("r2_T".into(), v); }
    if let Some(ref v) = diff_list { base.insert("diff".into(), v[0]); }
    base.insert("ntested".into(), ntested[0]);
    base.insert("ncontrol".into(), ncontrol[0]);
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result("", "F test", "H0: delta = 0 versus Ha: delta != 0", "rsquared");
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for multiple linear regression".into(),
        Mode::Power => "Estimated power for multiple linear regression".into(),
        Mode::EffectSize => "Estimated effect size and target R-squared for multiple linear regression".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target R-squared:".into(),
    };
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let p = sc.get("ntested").copied().unwrap_or(1.0);
        let q = sc.get("ncontrol").copied().unwrap_or(0.0);
        let r2_r = sc.get("r2_R").copied().unwrap_or(0.0);
        let r2_t = if let Some(d) = sc.get("diff").copied() {
            r2_r + d
        } else {
            sc.get("r2_T").copied().unwrap_or(r2_r)
        };
        let subset = pos.len() >= 2 || sc.contains_key("diff") || sc.contains_key("r2_T") || q > 0.0;
        // Stata's effect is delta = (R2_F - R2_R)/(1 - R2_F); for all coefficients R2 == R2_T.
        let (r2_full, r2_reduced, delta) = if subset {
            let r2f = r2_t;
            (r2f, r2_r, (r2f - r2_r) / (1.0 - r2f).max(1e-15))
        } else {
            (r2_r, 0.0, r2_r / (1.0 - r2_r).max(1e-15))
        };
        let p_full = p + q;
        let df1_all = if subset { p } else { p_full };
        let power_n = |n: f64| -> f64 {
            let df1 = df1_all;
            let df2 = n - p_full - 1.0;
            if df2 <= 0.0 || df1 <= 0.0 || r2_full >= 1.0 || delta <= 0.0 { return 0.0; }
            ncf_power(df1, df2, n * delta, alpha)
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", delta);
        row.put("R2_T", r2_full);
        row.put("R2", r2_full);
        if subset {
            row.put("R2_R", r2_reduced);
            row.put("R2_F", r2_full);
            row.put("R2_diff", r2_full - r2_reduced);
        }
        row.put("ntested", p);
        row.put("ncontrol", q);
        match mode {
            Mode::SampleSize => {
                let n = solve_n_ff(power_n, power_t, p_full + 3.0, c.nfractional, c.solver_opts())?;
                row.put("N", n);
                row.study = if subset {
                    vec![
                        ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                        ("R2_R".into(), r2_reduced), ("R2_F".into(), r2_full), ("R2_diff".into(), r2_full - r2_reduced),
                        ("ncontrol".into(), q), ("ntested".into(), p),
                    ]
                } else {
                    vec![
                        ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                        ("R2_T".into(), r2_full), ("ntested".into(), p),
                    ]
                };
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta)];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_n(n);
                row.put("N", n);
                row.put("power", pw);
                row.study = if subset {
                    vec![
                        ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), delta),
                        ("R2_R".into(), r2_reduced), ("R2_F".into(), r2_full), ("R2_diff".into(), r2_full - r2_reduced),
                        ("ncontrol".into(), q), ("ntested".into(), p),
                    ]
                } else {
                    vec![
                        ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), delta),
                        ("R2_T".into(), r2_full), ("ntested".into(), p),
                    ]
                };
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let df2 = n - p_full - 1.0;
                let df1 = df1_all;
                let mut hi = 1.0;
                loop {
                    if ncf_power(df1, df2, hi, alpha) >= power_t { break; }
                    hi *= 2.0;
                    if hi > 1e8 { break; }
                }
                let ncp = solve_root_with(|x| ncf_power(df1, df2, x, alpha) - power_t, 0.0, hi, c.solver_opts())?;
                let delta_out = ncp / n.max(1e-12);
                let r2_full_out = if subset {
                    ((delta_out + r2_reduced) / (1.0 + delta_out)).min(1.0)
                } else {
                    (delta_out / (1.0 + delta_out)).min(1.0)
                };
                row.put("N", n);
                row.put("delta", delta_out);
                row.put("R2_T", r2_full_out);
                row.put("R2", r2_full_out);
                if subset {
                    row.put("R2_R", r2_reduced);
                    row.put("R2_F", r2_full_out);
                    row.put("R2_diff", r2_full_out - r2_reduced);
                }
                row.study = if subset {
                    vec![
                        ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                        ("R2_R".into(), r2_reduced), ("ncontrol".into(), q), ("ntested".into(), p),
                    ]
                } else {
                    vec![
                        ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                        ("ntested".into(), p),
                    ]
                };
                if subset {
                    row.result = vec![(
                        "delta".into(), delta_out), ("R2_diff".into(), r2_full_out - r2_reduced),
                        ("R2_F".into(), r2_full_out)];
                    row.r_scalars = vec![("delta".into(), delta_out), ("R2_diff".into(), r2_full_out - r2_reduced), ("R2_F".into(), r2_full_out), ("N".into(), n)];
                } else {
                    row.result = vec![("delta".into(), delta_out), ("R2_T".into(), r2_full_out)];
                    row.r_scalars = vec![("delta".into(), delta_out), ("R2_T".into(), r2_full_out), ("N".into(), n)];
                }
            }
        }
        res.rows.push(row);
    }
    res.subtitle = if pos.len() >= 2 || diff_list.is_some() || base.contains_key("r2_T") || ncontrol[0] > 0.0 {
        res.hypothesis = "H0: R2_F = R2_R versus Ha: R2_F != R2_R".into();
        "F test for R2 testing subset of coefficients".into()
    } else {
        res.hypothesis = "H0: R2_T = 0 versus Ha: R2_T != 0".into();
        "F test for R2 testing all coefficients".into()
    };
    finish(&mut res, c, &["alpha", "power", "N", "delta", "R2_T", "R2_R", "R2_F", "R2_diff", "ntested", "ncontrol"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power oneway
// ---------------------------------------------------------------------------

pub fn eval_oneway(args: &str, opts: &[Opt], c: &Common, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let raw = args.trim();
    let mut mean_lists: Vec<Vec<f64>> = Vec::new();
    if let Some(m) = lookup_matrix(matrices, raw) {
        if !raw.is_empty() {
            // matrix of group means: use first row if one row, otherwise rows
            let rows = matrix_from_stata(m);
            if rows.len() == 1 {
                for v in rows.into_iter().next().unwrap() { mean_lists.push(vec![v]); }
            } else {
                for r in rows { mean_lists.push(r); }
            }
        }
    } else {
        for tok in split_words_balanced(raw) {
            mean_lists.push(parse_nice(&tok)?);
        }
    }
    let ngroups_opt = opt_f64_list(opts, &["ngroups"])?;
    let varmeans_opt = opt_f64_list(opts, &["varmeans"])?;
    let delta_opt = opt_f64_list(opts, &["delta"])?;
    let varerror_list = opt_f64_list(opts, &["varerror"])?.unwrap_or_else(|| vec![1.0]);
    let grweights_opt = opt_str(opts, &["grweights"]);
    let grweights_parsed: Option<Vec<Vec<f64>>> = grweights_opt.as_ref().map(|gw| {
        let first_part = gw.split(',').next().unwrap_or("");
        split_words_balanced(first_part)
            .iter()
            .map(|tok| parse_nice(tok).unwrap_or_default())
            .collect()
    });
    let contrast_opt = opt_str(opts, &["contrast"]);
    let parse_contrast_spec = |cs: &str| -> (Vec<f64>, f64, bool) {
        let parts: Vec<&str> = cs.split(',').collect();
        let coeffs = parse_nice(parts[0]).unwrap_or_default();
        let mut null = 0.0;
        let mut one = false;
        for p in parts.iter().skip(1) {
            let low = p.to_ascii_lowercase();
            if low.contains("onesided") { one = true; }
            if let Some(pos) = low.find("null(") {
                let rest = &p[pos + 5..];
                if let Some(end) = rest.find(')') {
                    if let Ok(v) = parse_nice(&rest[..end]) {
                        if let Some(x) = v.first() { null = *x; }
                    }
                }
            }
        }
        (coeffs, null, one)
    };
    let contrast_parsed = contrast_opt.as_ref().map(|cs| parse_contrast_spec(cs));
    let npergroup_list = opt_f64_list(opts, &["npergroup"])?;
    let mut dynamic_ns: Vec<(usize, Vec<f64>)> = Vec::new();
    for o in opts {
        if o.name.starts_with('n') && o.name.len() > 1 && o.name[1..].chars().all(|ch| ch.is_ascii_digit()) {
            let idx: usize = o.name[1..].parse().map_err(|_| format!("invalid group size option {}", o.name))?;
            if idx == 0 {
                return Err(format!("invalid group size option {}", o.name));
            }
            let vals = parse_numlist(o.inner.as_deref().unwrap_or(""))?;
            if let Some(existing) = dynamic_ns.iter_mut().find(|(i, _)| *i == idx) {
                existing.1 = vals;
            } else {
                dynamic_ns.push((idx, vals));
            }
        }
    }

    // Determine baseline means and dims
    let mut base = base_sc(c, mode, false);
    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    let mut jbase = mean_lists.len();
    if let Some(ref ng) = ngroups_opt {
        for &v in ng {
            if v < 2.0 {
                return Err("ngroups() must be at least 2".into());
            }
        }
        jbase = ng[0] as usize;
    }
    let has_means = !mean_lists.is_empty();
    let mut mean_vals: Vec<f64> = Vec::new();
    if has_means {
        let j = mean_lists.len();
        jbase = j;
        for (k, v) in mean_lists.iter().enumerate() {
            base.insert(format!("m{}", k + 1), v[0]);
            mean_vals.push(v[0]);
            if v.len() > 1 {
                dims.push((format!("m{}", k + 1), v.clone()));
            }
        }
    }
    if jbase == 0 && !dynamic_ns.is_empty() {
        let max_idx = dynamic_ns.iter().map(|(i, _)| *i).max().unwrap_or(0);
        for k in 1..=max_idx {
            if !dynamic_ns.iter().any(|(i, _)| *i == k) {
                return Err(format!("missing group size option n{k}()"));
            }
        }
        jbase = max_idx;
    }
    if jbase < 2 {
        return Err("oneway requires at least 2 groups (specify group means or ngroups() >= 2)".into());
    }
    let varerror = varerror_list[0];
    if varerror_list.len() > 1 { dims.push(("varerror".into(), varerror_list.clone())); }
    base.insert("varerror".into(), varerror);
    if let Some(ref v) = ngroups_opt { if v.len() > 1 { dims.push(("ngroups".into(), v.clone())); } }
    if let Some(ref v) = varmeans_opt {
        base.insert("varmeans".into(), v[0]);
        if v.len() > 1 { dims.push(("varmeans".into(), v.clone())); }
    }
    if let Some(ref v) = delta_opt {
        base.insert("delta_in".into(), v[0]);
        if v.len() > 1 { dims.push(("delta_in".into(), v.clone())); }
    }
    // Dynamic n1..nJ options
    for (idx, v) in dynamic_ns {
        if jbase > 0 && idx > jbase {
            return Err(format!("option n{idx}() exceeds number of groups ({jbase})"));
        }
        let key = format!("n{idx}");
        base.insert(key.clone(), v[0]);
        if v.len() > 1 { dims.push((key, v)); }
    }
    if let Some(ref v) = npergroup_list {
        base.insert("npergroup".into(), v[0]);
        if v.len() > 1 { dims.push(("npergroup".into(), v.clone())); }
    }
    if let Some(ref gps) = grweights_parsed {
        for (k, vals) in gps.iter().enumerate() {
            if vals.is_empty() { continue; }
            if vals.len() > 1 { dims.push((format!("grw{}", k + 1), vals.clone())); }
            base.insert(format!("grw{}", k + 1), vals[0]);
        }
    }
    base_dims_common(c, mode, &mut dims, false);
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let (subtitle0, hyp0) = if let Some((ref coeffs, null_v, one)) = contrast_parsed {
        let est0: f64 = coeffs.iter().enumerate()
            .map(|(i, cc)| cc * mean_vals.get(i).copied().unwrap_or(0.0)).sum::<f64>() - null_v;
        let c0s = if null_v == 0.0 { "0".to_string() } else { format!("{}", null_v) };
        if one {
            let dir = if est0 < 0.0 { "<" } else { ">" };
            ("t test for contrast of means".to_string(),
             format!("H0: Cm = {c0s} versus Ha: Cm {dir} {c0s}"))
        } else {
            ("F test for contrast of means".to_string(),
             format!("H0: Cm = {c0s} versus Ha: Cm != {c0s}"))
        }
    } else {
        ("F test for group effect".to_string(), "H0: delta = 0 versus Ha: delta != 0".to_string())
    };
    let mut res = base_result("", &subtitle0, &hyp0, "oneway");
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for one-way ANOVA".into(),
        Mode::Power => "Estimated power for one-way ANOVA".into(),
        Mode::EffectSize => "Estimated between-group variance for one-way ANOVA".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and between-group variance:".into(),
    };

    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let ve = sc.get("varerror").copied().unwrap_or(1.0);
        let mut means: Vec<f64> = Vec::new();
        if has_means {
            for k in 0..jbase {
                means.push(sc.get(&format!("m{}", k + 1)).copied().unwrap_or(0.0));
            }
        }
        let j = if has_means { jbase } else { sc.get("ngroups").copied().unwrap_or(jbase as f64) as usize };
        if j < 2 {
            return Err("ngroups() must be at least 2".into());
        }
        // group weights
        let grw: Vec<f64> = if grweights_parsed.is_some() {
            (0..j).map(|k| sc.get(&format!("grw{}", k + 1)).copied().unwrap_or(1.0)).collect()
        } else {
            vec![1.0; j]
        };
        let wsum: f64 = grw.iter().sum();
        let wnorm: Vec<f64> = grw.iter().map(|w| w / wsum).collect();
        let var_m: f64 = if let Some(vm) = sc.get("varmeans").copied() {
            vm
        } else if let Some(d) = sc.get("delta_in").copied() {
            d * d * ve
        } else if has_means {
            let mbar: f64 = means.iter().enumerate().map(|(i, m)| wnorm.get(i).copied().unwrap_or(0.0) * m).sum();
            means.iter().enumerate().map(|(i, m)| wnorm.get(i).copied().unwrap_or(0.0) * (m - mbar).powi(2)).sum()
        } else {
            0.0
        };
        let mut delta = (var_m / ve).sqrt();
        let contrast_v = contrast_parsed.as_ref().map(|(coeffs, null_v, one)| (coeffs.clone(), *null_v, *one));
        let mut var_cm = var_m;
        let mut cm_val = 0.0;
        let mut c0_val = 0.0;
        if let Some((ref coeffs, null_v, one)) = contrast_v {
            let est: f64 = coeffs.iter().enumerate().map(|(i, cc)| cc * means.get(i).copied().unwrap_or(0.0)).sum();
            cm_val = est;
            c0_val = null_v;
            let sum_c2: f64 = coeffs.iter().map(|cc| cc * cc).sum();
            let denom = (j as f64 * sum_c2 * ve).max(1e-30).sqrt();
            let d_abs = (est - null_v).abs() / denom;
            delta = if one && (est - null_v) < 0.0 { -d_abs } else { d_abs };
            var_cm = est * est / (j as f64 * sum_c2).max(1e-30);
        }
        let group_sizes = |n_total: f64| -> Vec<f64> {
            let sz: Vec<f64> = wnorm.iter().map(|w| (n_total * w).max(1e-9)).collect();
            sz
        };
        let power_sizes = |sz: &[f64]| -> f64 {
            let nn: f64 = sz.iter().sum();
            let df2 = nn - j as f64;
            if df2 <= 0.0 { return 0.0; }
            if let Some((ref coeffs, null_v, one)) = contrast_v {
                if coeffs.len() != j { return 0.0; }
                let est: f64 = coeffs.iter().enumerate().map(|(i, cc)| cc * means.get(i).copied().unwrap_or(0.0)).sum();
                let effect = est - null_v;
                let var_sum: f64 = coeffs.iter().enumerate().map(|(i, cc)| cc * cc / sz.get(i).copied().unwrap_or(1.0)).sum();
                let ncp = effect / (ve * var_sum).max(1e-30).sqrt();
                if one {
                    let crit = t_inv(1.0 - alpha, df2);
                    if effect >= 0.0 { 1.0 - nct_cdf(df2, ncp, crit) } else { nct_cdf(df2, ncp, -crit) }
                } else {
                    let crit = t_inv(1.0 - alpha / 2.0, df2);
                    (1.0 - nct_cdf(df2, ncp, crit) + nct_cdf(df2, ncp, -crit)).clamp(0.0, 1.0)
                }
            } else {
                let df1 = (j - 1) as f64;
                let ncp = if !means.is_empty() && !sc.contains_key("varmeans") && !sc.contains_key("delta_in") {
                    let mbar: f64 = sz.iter().enumerate()
                        .map(|(i, s)| s * means.get(i).copied().unwrap_or(0.0)).sum::<f64>() / nn.max(1e-30);
                    sz.iter().enumerate()
                        .map(|(i, s)| s * (means.get(i).copied().unwrap_or(0.0) - mbar).powi(2)).sum::<f64>() / ve
                } else {
                    nn * var_m / ve
                };
                ncf_power(df1, df2, ncp, alpha)
            }
        };
        let power_n = |n_total: f64| -> f64 {
            let sz = group_sizes(n_total);
            power_sizes(&sz)
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", delta);
        row.put("N_g", j as f64);
        row.put("Var_m", var_m);
        row.put("Var_e", ve);
        if contrast_v.is_some() {
            row.put("Cm", cm_val);
            row.put("c0", c0_val);
            row.put("Var_Cm", var_cm);
        }
        for (i, m) in means.iter().enumerate() {
            row.put(&format!("m{}", i + 1), *m);
        }
        match mode {
            Mode::SampleSize => {
                let balanced = grw.iter().all(|w| (*w - grw[0]).abs() < 1e-12);
                let n_total = if let Some(_npg) = sc.get("npergroup").copied() {
                    let f = |npg2: f64| power_n(npg2 * j as f64) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e6 { hi *= 2.0; }
                    let npg_sol = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let npg_sol = if c.nfractional { npg_sol } else { npg_sol.ceil() };
                    row.put("N_per_group", npg_sol);
                    npg_sol * j as f64
                } else if !balanced {
                    // Solve the cell sample-size multiplier nc; n_j = round(wtilde_j * nc).
                    let f = |nc: f64| power_n(nc * wsum) - power_t;
                    let mut hi = wsum.max(1.0);
                    while f(hi) < 0.0 && hi < 1e7 { hi *= 2.0; }
                    let nc_root = solve_root_with(f, 1.0, hi, c.solver_opts())?;
                    let nc = if c.nfractional { nc_root } else { nc_root.ceil() };
                    let total: f64 = grw.iter().map(|w| w * nc).sum();
                    row.put("N_avg", nc * wsum / j as f64);
                    let sizes: Vec<f64> = grw.iter().map(|w| w * nc).collect();
                    for (i, s) in sizes.iter().enumerate() { row.put(&format!("N{}", i + 1), *s); }
                    total
                } else {
                    let f = |n: f64| power_n(n) - power_t;
                    let mut hi = (j as f64 * 2.0).max(4.0);
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let nroot = solve_root_with(f, j as f64 + 1.0, hi, c.solver_opts())?;
                    if c.nfractional {
                        row.put("N_per_group", nroot / j as f64);
                        nroot
                    } else {
                        let npg = (nroot / j as f64).ceil();
                        row.put("N_per_group", npg);
                        npg * j as f64
                    }
                };
                row.put("N", n_total);
                let mut study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("N_g".into(), j as f64),
                ];
                for (i, m) in means.iter().enumerate() { study.push((format!("m{}", i + 1), *m)); }
                if contrast_v.is_some() {
                    study.push(("C*m".into(), cm_val));
                    study.push(("c0".into(), c0_val));
                    study.push(("Var_Cm".into(), var_cm));
                } else {
                    study.push(("Var_m".into(), var_m));
                }
                study.push(("Var_e".into(), ve));
                row.study = study;
                if !grw.iter().all(|w| (*w - grw[0]).abs() < 1e-12) {
                    let nc = n_total / wsum;
                    let mut rr = vec![("N".into(), n_total)];
                    rr.push(("Average N".into(), n_total / j as f64));
                    for (i, w) in grw.iter().enumerate() { rr.push((format!("N{}", i + 1), w * nc)); }
                    row.result = rr;
                    row.put("N_avg", n_total / j as f64);
                } else if let Some(npg) = row.val("N_per_group") {
                    row.result = vec![("N".into(), n_total), ("N per group".into(), npg)];
                } else {
                    row.result = vec![("N".into(), n_total)];
                }
                row.r_scalars = vec![("N".into(), n_total), ("delta".into(), delta), ("Var_m".into(), var_m)];
            }
            Mode::Power => {
                let mut given_sizes = Vec::new();
                let mut all_n_given = grweights_parsed.is_none();
                for idx in 0..j {
                    if let Some(v) = sc.get(&format!("n{}", idx + 1)).copied() {
                        given_sizes.push(v);
                    } else {
                        all_n_given = false;
                    }
                }
                let n_total = if let Some(n) = sc.get("N").copied() {
                    n
                } else if all_n_given {
                    given_sizes.iter().sum()
                } else {
                    let mut tot = 0.0;
                    for idx in 0..j {
                        tot += sc.get(&format!("n{}", idx + 1)).copied().unwrap_or(0.0);
                    }
                    tot
                };
                let pw = if all_n_given {
                    for (i, s) in given_sizes.iter().enumerate() { row.put(&format!("N{}", i + 1), *s); }
                    if has_means && !sc.contains_key("varmeans") && !sc.contains_key("delta_in") && contrast_v.is_none() {
                        let mbar: f64 = given_sizes.iter().enumerate()
                            .map(|(i, s)| s * means.get(i).copied().unwrap_or(0.0)).sum::<f64>() / n_total.max(1e-30);
                        let vm_actual = given_sizes.iter().enumerate()
                            .map(|(i, s)| (s / n_total.max(1e-30)) * (means.get(i).copied().unwrap_or(0.0) - mbar).powi(2)).sum::<f64>();
                        if vm_actual > 0.0 {
                            row.put("Var_m", vm_actual);
                            row.put("delta", (vm_actual / ve).sqrt());
                        }
                    }
                    power_sizes(&given_sizes)
                } else {
                    power_n(n_total)
                };
                row.put("N", n_total);
                row.put("power", pw);
                let mut study = vec![
                    ("alpha".into(), alpha), ("N".into(), n_total),
                ];
                if all_n_given {
                    for (i, s) in given_sizes.iter().enumerate() { study.push((format!("N{}", i + 1), *s)); }
                } else if grw.iter().all(|w| (*w - grw[0]).abs() < 1e-12) {
                    study.push(("N per group".into(), n_total / j as f64));
                    row.put("N_per_group", n_total / j as f64);
                } else {
                    let nc = n_total / wsum;
                    study.push(("Average N".into(), n_total / j as f64));
                    row.put("N_avg", n_total / j as f64);
                    for (i, w) in grw.iter().enumerate() {
                        study.push((format!("N{}", i + 1), w * nc));
                        row.put(&format!("N{}", i + 1), w * nc);
                    }
                }
                let delta_used = row.val("delta").unwrap_or(delta);
                let var_m_used = row.val("Var_m").unwrap_or(var_m);
                study.push(("delta".into(), delta_used));
                study.push(("N_g".into(), j as f64));
                for (i, m) in means.iter().enumerate() { study.push((format!("m{}", i + 1), *m)); }
                if contrast_v.is_some() {
                    study.push(("C*m".into(), cm_val));
                    study.push(("c0".into(), c0_val));
                    study.push(("Var_Cm".into(), var_cm));
                } else {
                    study.push(("Var_m".into(), var_m_used));
                }
                study.push(("Var_e".into(), ve));
                row.study = study;
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n_total), ("delta".into(), delta)];
            }
            Mode::EffectSize => {
                let n_total = if let Some(n) = sc.get("N").copied() {
                    n
                } else {
                    let mut sum = 0.0;
                    let mut all_ok = true;
                    for idx in 0..j {
                        if let Some(v) = sc.get(&format!("n{}", idx + 1)).copied() {
                            sum += v;
                        } else {
                            all_ok = false;
                        }
                    }
                    if all_ok && j > 0 { sum } else { return Err("n() required".into()); }
                };
                // solve noncentrality / effect size
                let target = |vm: f64| -> f64 {
                    let df1 = if contrast_v.is_some() { 1.0 } else { (j - 1) as f64 };
                    let df2 = n_total - j as f64;
                    if contrast_v.is_some() {
                        let ncp = (n_total * vm / ve).sqrt();
                        let crit = t_inv(1.0 - alpha / 2.0, df2);
                        (1.0 - nct_cdf(df2, ncp, crit) + nct_cdf(df2, ncp, -crit)).clamp(0.0, 1.0)
                    } else {
                        ncf_power(df1, df2, n_total * vm / ve, alpha)
                    }
                };
                let vm = solve_variance_effect(target, power_t, c.solver_opts())?;
                let d_out = (vm / ve).sqrt();
                row.put("N", n_total);
                row.put("delta", d_out);
                row.put("Var_m", vm);
                row.put("N_per_group", n_total / j as f64);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n_total),
                    ("N per group".into(), n_total / j as f64),
                    ("N_g".into(), j as f64), ("Var_e".into(), ve),
                ];
                row.result = vec![("delta".into(), d_out), ("Var_m".into(), vm)];
                row.r_scalars = vec![("delta".into(), d_out), ("Var_m".into(), vm), ("N".into(), n_total)];
            }
        }
        res.rows.push(row);
    }
    let mut cols: Vec<String> = vec!["alpha".into(), "power".into(), "N".into()];
    let has_pg = res.rows.iter().any(|r| r.vals.contains_key("N_per_group"));
    let has_avg = res.rows.iter().any(|r| r.vals.contains_key("N_avg") || r.vals.contains_key("N1"));
    if has_pg { cols.push("N_per_group".into()); }
    if has_avg {
        cols.push("N_avg".into());
        let max_j = res.rows.iter().map(|r| {
            let mut j = 0usize;
            while r.vals.contains_key(&format!("N{}", j + 1)) { j += 1; }
            j
        }).max().unwrap_or(0);
        for i in 1..=max_j { cols.push(format!("N{i}")); }
    }
    cols.push("delta".into());
    cols.push("N_g".into());
    let max_m = res.rows.iter().map(|r| {
        let mut m = 0usize;
        while r.vals.contains_key(&format!("m{}", m + 1)) { m += 1; }
        m
    }).max().unwrap_or(0);
    for i in 1..=max_m { cols.push(format!("m{i}")); }
    if res.rows.iter().any(|r| r.vals.contains_key("Var_Cm")) {
        cols.push("Cm".into());
        cols.push("c0".into());
        cols.push("Var_Cm".into());
    }
    if res.rows.iter().any(|r| r.vals.contains_key("Var_m")) { cols.push("Var_m".into()); }
    cols.push("Var_e".into());
    let col_refs: Vec<&str> = cols.iter().map(|s| s.as_str()).collect();
    finish(&mut res, c, &col_refs);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power twoway
// ---------------------------------------------------------------------------

pub fn eval_twoway(args: &str, opts: &[Opt], c: &Common, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let raw = args.trim();
    let mut rows: Vec<Vec<f64>> = Vec::new();
    if !raw.is_empty() {
        if let Some(m) = lookup_matrix(matrices, raw) {
            rows = matrix_from_stata(m);
        } else {
            rows = parse_rows(raw)?;
        }
    }
    let factor_opt = opt_str_spec(opts, &[("factor", 3)]);
    let varerror_list = opt_f64_list_spec(opts, &[("varerror", 4)])?.unwrap_or_else(|| vec![1.0]);
    let vareffect_list = opt_f64_list_spec(opts, &[("vareffect", 4)])?;
    let varrow_list = opt_f64_list_spec(opts, &[("varrow", 4)])?;
    let varcolumn_list = opt_f64_list_spec(opts, &[("varcolumn", 6)])?;
    let varrowcol_list = opt_f64_list_spec(opts, &[("varrowcol", 7)])?;
    let nrows_opt = opt_f64_list_spec(opts, &[("nrows", 4)])?;
    let ncols_opt = opt_f64_list_spec(opts, &[("ncols", 4)])?;
    let npercell_list = opt_f64_list_spec(opts, &[("npercell", 4)])?;
    if opt_str_spec(opts, &[("cellweights", 4)]).is_some() {
        return Err("option cellweights() is not yet supported".into());
    }
    let factor = factor_opt.unwrap_or_else(|| {
        if varrowcol_list.is_some() {
            "rowcol".into()
        } else if varcolumn_list.is_some() {
            "column".into()
        } else {
            "row".into()
        }
    });
    if let Some(ref v) = nrows_opt {
        if v.iter().any(|&x| x < 2.0) {
            return Err("twoway requires nrows() >= 2 and ncols() >= 2".into());
        }
    }
    if let Some(ref v) = ncols_opt {
        if v.iter().any(|&x| x < 2.0) {
            return Err("twoway requires nrows() >= 2 and ncols() >= 2".into());
        }
    }
    let nr = if !rows.is_empty() { rows.len() } else { nrows_opt.as_ref().map(|v| v[0] as usize).unwrap_or(1) };
    let nc = if !rows.is_empty() { rows[0].len() } else { ncols_opt.as_ref().map(|v| v[0] as usize).unwrap_or(1) };
    if nr < 2 || nc < 2 {
        return Err("twoway requires at least 2 rows and 2 columns".into());
    }
    let mut dims = Vec::new();
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    if varerror_list.len() > 1 { dims.push(("varerror".into(), varerror_list.clone())); }
    base.insert("varerror".into(), varerror_list[0]);
    if let Some(ref v) = vareffect_list { base.insert("vareffect".into(), v[0]); if v.len() > 1 { dims.push(("vareffect".into(), v.clone())); } }
    if let Some(ref v) = varrow_list { base.insert("varrow".into(), v[0]); if v.len() > 1 { dims.push(("varrow".into(), v.clone())); } }
    if let Some(ref v) = varcolumn_list { base.insert("varcolumn".into(), v[0]); if v.len() > 1 { dims.push(("varcolumn".into(), v.clone())); } }
    if let Some(ref v) = varrowcol_list { base.insert("varrowcol".into(), v[0]); if v.len() > 1 { dims.push(("varrowcol".into(), v.clone())); } }
    if let Some(ref v) = npercell_list { base.insert("npercell".into(), v[0]); if v.len() > 1 { dims.push(("npercell".into(), v.clone())); } }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let factor_eff = |means: &[Vec<f64>], kind: &str| -> f64 {
        let r = means.len();
        let c = means.first().map(|v| v.len()).unwrap_or(0);
        if r == 0 || c == 0 { return 0.0; }
        let grand: f64 = means.iter().flat_map(|row| row.iter()).sum::<f64>() / (r * c) as f64;
        let row_means: Vec<f64> = means.iter().map(|row| row.iter().sum::<f64>() / c as f64).collect();
        let col_means: Vec<f64> = (0..c).map(|j| means.iter().map(|row| row[j]).sum::<f64>() / r as f64).collect();
        match kind {
            "column" | "col" => col_means.iter().map(|m| (m - grand).powi(2)).sum::<f64>() / c as f64,
            "rowcol" => {
                let mut ss = 0.0;
                for i in 0..r {
                    for j in 0..c {
                        let fitted = row_means[i] + col_means[j] - grand;
                        ss += (means[i][j] - fitted).powi(2);
                    }
                }
                ss / (r * c) as f64
            }
            _ => row_means.iter().map(|m| (m - grand).powi(2)).sum::<f64>() / r as f64,
        }
    };
    let eff_label = match factor.as_str() {
        "column" | "col" => "column",
        "rowcol" => "row-by-column",
        _ => "row",
    };
    let mut res = base_result(
        "",
        "",
        "H0: delta = 0 versus Ha: delta != 0",
        "twoway",
    );
    res.subtitle = format!("F test for {eff_label} effect");
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for two-way ANOVA".into(),
        Mode::Power => "Estimated power for two-way ANOVA".into(),
        Mode::EffectSize => "Estimated effect size for two-way ANOVA".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size:".into(),
    };
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let ve = sc.get("varerror").copied().unwrap_or(1.0);
        let var_eff = if let Some(v) = sc.get("vareffect").copied() {
            v
        } else {
            match factor.as_str() {
                "column" | "col" => sc.get("varcolumn").copied().unwrap_or_else(|| factor_eff(&rows, &factor)),
                "rowcol" => sc.get("varrowcol").copied().unwrap_or_else(|| factor_eff(&rows, &factor)),
                _ => sc.get("varrow").copied().unwrap_or_else(|| factor_eff(&rows, &factor)),
            }
        };
        let delta = (var_eff / ve).sqrt();
        let df1 = match factor.as_str() {
            "column" | "col" => (nc - 1) as f64,
            "rowcol" => ((nr - 1) * (nc - 1)) as f64,
            _ => (nr - 1) as f64,
        };
        let cells = (nr * nc) as f64;
        let power_cells = |npercell: f64| -> f64 {
            let n_total = cells * npercell;
            let df2 = n_total - cells;
            if df2 <= 0.0 { return 0.0; }
            let ncp = n_total * var_eff / ve;
            ncf_power(df1, df2, ncp, alpha)
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", delta);
        row.put("N_r", nr as f64);
        row.put("N_c", nc as f64);
        row.put("Var_e", ve);
        row.put("Var_r", var_eff);
        row.put("Var_c", var_eff);
        row.put("Var_rc", var_eff);
        match mode {
            Mode::SampleSize => {
                let f = |npc: f64| power_cells(npc) - power_t;
                let mut hi = 2.0;
                while f(hi) < 0.0 && hi < 1e7 { hi *= 2.0; }
                let npc_root = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                let npc = if c.nfractional { npc_root } else { npc_root.ceil() };
                let total = npc * cells;
                row.put("N", total);
                row.put("N_per_cell", npc);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("N_r".into(), nr as f64), ("N_c".into(), nc as f64),
                    ("Var".into(), var_eff), ("Var_e".into(), ve),
                ];
                row.result = vec![
                    ("N".into(), total),
                    ("N per cell".into(), npc),
                ];
                row.r_scalars = vec![("N".into(), total), ("delta".into(), delta), ("Var_e".into(), ve)];
            }
            Mode::Power => {
                let npc = sc.get("npercell").copied().or_else(|| sc.get("N").map(|n| n / cells)).ok_or("n() required")?;
                let total = npc * cells;
                let pw = power_cells(npc);
                row.put("N", total);
                row.put("N_per_cell", npc);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), total), ("N per cell".into(), npc),
                    ("delta".into(), delta), ("N_r".into(), nr as f64), ("N_c".into(), nc as f64),
                    ("Var".into(), var_eff), ("Var_e".into(), ve),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), total), ("delta".into(), delta)];
            }
            Mode::EffectSize => {
                let total = sc.get("N").copied().ok_or("n() required")?;
                let npc = total / cells;
                let df2 = total - cells;
                let mut hi = 1.0;
                let target = |v: f64| ncf_power(df1, df2, total * v / ve, alpha);
                while target(hi) < power_t && hi < 1e8 { hi *= 2.0; }
                let v_out = solve_root_with(|v| target(v) - power_t, 0.0, hi, c.solver_opts())?;
                let d_out = (v_out / ve).sqrt();
                row.put("N", total);
                row.put("delta", d_out);
                row.put("Var_r", v_out);
                row.put("Var_c", v_out);
                row.put("Var_rc", v_out);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), total),
                    ("N per cell".into(), npc), ("N_r".into(), nr as f64), ("N_c".into(), nc as f64),
                    ("Var_e".into(), ve),
                ];
                row.result = vec![("delta".into(), d_out), ("Var".into(), v_out)];
                row.r_scalars = vec![("delta".into(), d_out), ("Var".into(), v_out), ("N".into(), total)];
            }
        }
        res.rows.push(row);
    }
    finish(&mut res, c, &["alpha", "power", "N", "N_r", "N_c", "delta", "Var_r", "Var_c", "Var_rc", "Var_e"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power repeated
// ---------------------------------------------------------------------------

/// Compute Greenhouse-Geisser epsilon, tr(C Sigma C'), and grand-mean variance term
/// for a k x k covariance matrix Sigma using an orthonormal Helmert contrast matrix C.
fn gg_epsilon(cm: &[Vec<f64>]) -> (f64, f64, f64) {
    let k = cm.len();
    if k <= 1 {
        let v = cm.first().and_then(|r| r.first().copied()).unwrap_or(1.0);
        return (1.0, v, v);
    }
    let mut sum_all = 0.0;
    for r in cm {
        for &val in r {
            sum_all += val;
        }
    }
    let var_be = sum_all / ((k * k) as f64);
    let m = k - 1;
    // Build orthonormal (k-1) x k Helmert contrast matrix C.
    let mut cmat = vec![vec![0.0; k]; m];
    for i in 0..m {
        let d = ((i + 1) * (i + 2)) as f64;
        let denom = d.sqrt();
        for cell in cmat[i].iter_mut().take(i + 1) {
            *cell = 1.0 / denom;
        }
        cmat[i][i + 1] = -((i + 1) as f64) / denom;
    }
    // Compute S = C * Sigma * C'.
    let mut c_sig = vec![vec![0.0; k]; m];
    for i in 0..m {
        for j in 0..k {
            let mut acc = 0.0;
            for l in 0..k {
                acc += cmat[i][l] * cm[l][j];
            }
            c_sig[i][j] = acc;
        }
    }
    let mut s = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in 0..m {
            let mut acc = 0.0;
            for l in 0..k {
                acc += c_sig[i][l] * cmat[j][l];
            }
            s[i][j] = acc;
        }
    }
    let tr_s: f64 = (0..m).map(|i| s[i][i]).sum();
    let mut tr_s2 = 0.0;
    for (i, si) in s.iter().enumerate() {
        for (j, &sij) in si.iter().enumerate() {
            tr_s2 += sij * s[j][i];
        }
    }
    let eps = if m == 1 || tr_s2 <= 1e-30 {
        1.0
    } else {
        ((tr_s * tr_s) / (m as f64 * tr_s2)).clamp(1.0 / m as f64, 1.0)
    };
    let var_we = tr_s / (k * m) as f64;
    (eps, var_be, var_we)
}

pub fn eval_repeated(args: &str, opts: &[Opt], c: &Common, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let raw = args.trim();
    let mut means: Vec<Vec<f64>> = Vec::new();
    if !raw.is_empty() {
        if let Some(m) = lookup_matrix(matrices, raw) {
            means = matrix_from_stata(m);
        } else {
            means = parse_rows(raw)?;
        }
    }
    let factor = opt_str_spec(opts, &[("factor", 3)]).unwrap_or_else(|| if means.len() > 1 { "between".into() } else { "within".into() });
    let varerror_list = opt_f64_list_spec(opts, &[("varerror", 4)])?.unwrap_or_else(|| vec![1.0]);
    let corr_list = opt_f64_list_spec(opts, &[("corr", 4)])?.unwrap_or_else(|| vec![0.0]);
    let cov_opt = opt_raw_str_spec(opts, &[("covmatrix", 4), ("covmat", 6)]);
    let ngroups_opt = opt_f64_list_spec(opts, &[("ngroups", 3)])?;
    let nrepeated_opt = opt_f64_list_spec(opts, &[("nrepeated", 4)])?;
    let varbetween_list = opt_f64_list_spec(opts, &[("varbetween", 4)])?;
    let varwithin_list = opt_f64_list_spec(opts, &[("varwithin", 4)])?;
    let varbwithin_list = opt_f64_list_spec(opts, &[("varbwithin", 5)])?;
    let grweights_opt = opt_str_spec(opts, &[("grweights", 3)]);

    let mut cov_mat: Option<Vec<Vec<f64>>> = None;
    if let Some(ref name) = cov_opt {
        let m = lookup_matrix(matrices, name)
            .ok_or_else(|| format!("matrix {name} not found"))?;
        let cm = matrix_from_stata(m);
        if cm.is_empty() || cm.len() != cm[0].len() {
            return Err(format!("covmatrix({name}) must be a square matrix"));
        }
        cov_mat = Some(cm);
    }

    let g_base = if !means.is_empty() { means.len() } else { ngroups_opt.as_ref().map(|v| v[0] as usize).unwrap_or(1) };
    let k_base = if let Some(ref cm) = cov_mat {
        cm.len()
    } else if !means.is_empty() {
        means[0].len()
    } else {
        nrepeated_opt.as_ref().map(|v| v[0] as usize).unwrap_or(2)
    };

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    if varerror_list.len() > 1 { dims.push(("varerror".into(), varerror_list.clone())); }
    base.insert("varerror".into(), varerror_list[0]);
    if corr_list.len() > 1 { dims.push(("corr".into(), corr_list.clone())); }
    base.insert("corr".into(), corr_list[0]);
    if let Some(ref v) = ngroups_opt {
        if v.len() > 1 { dims.push(("ngroups".into(), v.clone())); }
        base.insert("ngroups".into(), v[0]);
    } else {
        base.insert("ngroups".into(), g_base as f64);
    }
    if let Some(ref v) = nrepeated_opt {
        if v.len() > 1 { dims.push(("nrepeated".into(), v.clone())); }
        base.insert("nrepeated".into(), v[0]);
    } else {
        base.insert("nrepeated".into(), k_base as f64);
    }
    if let Some(ref v) = varbetween_list {
        if v.len() > 1 { dims.push(("varbetween".into(), v.clone())); }
        base.insert("varbetween".into(), v[0]);
    }
    if let Some(ref v) = varwithin_list {
        if v.len() > 1 { dims.push(("varwithin".into(), v.clone())); }
        base.insert("varwithin".into(), v[0]);
    }
    if let Some(ref v) = varbwithin_list {
        if v.len() > 1 { dims.push(("varbwithin".into(), v.clone())); }
        base.insert("varbwithin".into(), v[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        match factor.as_str() {
            "within" => "F test for within subject with Greenhouse-Geisser correction",
            "bwithin" => "F test for between-within subjects with Greenhouse-Geisser correction",
            _ => "F test for between subjects",
        },
        "H0: delta = 0 versus Ha: delta != 0",
        "repeated",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for repeated-measures ANOVA".into(),
        Mode::Power => "Estimated power for repeated-measures ANOVA".into(),
        Mode::EffectSize => {
            let eff = match factor.as_str() {
                "within" => "within-subjects variance",
                "bwithin" => "between-within variance",
                _ => "between-subjects variance",
            };
            format!("Estimated {eff} for repeated-measures ANOVA")
        }
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and variance:".into(),
    };

    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let g = if !means.is_empty() { means.len() } else { sc["ngroups"].round().max(1.0) as usize };
        let k = if let Some(ref cm) = cov_mat {
            cm.len()
        } else if !means.is_empty() {
            means[0].len()
        } else {
            sc["nrepeated"].round().max(2.0) as usize
        };
        let (eps, sigma2, rho, var_be_cov, var_we_cov) = if let Some(ref cm) = cov_mat {
            let (e, vbe, vwe) = gg_epsilon(cm);
            let s2 = cm[0][0];
            let r = if k > 1 && s2 != 0.0 { cm[0][1] / s2 } else { 0.0 };
            (e, s2, r, Some(vbe), Some(vwe))
        } else {
            let s2 = sc["varerror"];
            let r = sc["corr"];
            (1.0, s2, r, None, None)
        };
        let mut grw = vec![1.0; g];
        if let Some(ref gw) = grweights_opt {
            let parts: Vec<String> = split_words_balanced(gw);
            let first = parts.first().cloned().unwrap_or_else(|| gw.clone());
            let cleaned = first.trim_matches(|ch| ch == '(' || ch == ')');
            let vals = parse_nice(cleaned).unwrap_or_else(|_| vec![1.0; g]);
            if vals.len() >= g { grw = vals[..g].to_vec(); }
        }
        let wsum: f64 = grw.iter().sum();
        let wnorm: Vec<f64> = grw.iter().map(|w| w / wsum).collect();

        let col_means: Vec<f64> = if !means.is_empty() {
            (0..k).map(|j| means.iter().map(|r| r[j]).sum::<f64>() / g as f64).collect()
        } else { vec![0.0; k] };
        let row_means: Vec<f64> = if !means.is_empty() {
            means.iter().map(|r| r.iter().sum::<f64>() / k as f64).collect()
        } else { vec![0.0; g] };
        let grand: f64 = if !means.is_empty() {
            means.iter().flat_map(|r| r.iter()).sum::<f64>() / (g * k) as f64
        } else { 0.0 };
        let var_within: f64 = if !col_means.is_empty() {
            let cm_bar = col_means.iter().sum::<f64>() / k as f64;
            col_means.iter().map(|m| (m - cm_bar).powi(2)).sum::<f64>() / k as f64
        } else { 0.0 };
        let rm_bar: f64 = row_means.iter().enumerate().map(|(j, mm)| wnorm.get(j).copied().unwrap_or(0.0) * mm).sum();
        let var_between: f64 = row_means.iter().enumerate().map(|(i, m)| wnorm.get(i).copied().unwrap_or(0.0) * (m - rm_bar).powi(2)).sum();
        let var_bwithin: f64 = if !means.is_empty() {
            let mut ss = 0.0;
            for i in 0..g {
                for j in 0..k {
                    let fitted = row_means[i] + col_means[j] - grand;
                    ss += (means[i][j] - fitted).powi(2);
                }
            }
            ss / (g * k) as f64
        } else { 0.0 };
        let var_we = var_we_cov.unwrap_or_else(|| sigma2 * (1.0 - rho) / k as f64);
        let var_be = var_be_cov.unwrap_or_else(|| sigma2 * (1.0 + (k - 1) as f64 * rho) / k as f64);
        let var_eff = match factor.as_str() {
            "within" => sc.get("varwithin").copied().unwrap_or(var_within),
            "bwithin" => sc.get("varbwithin").copied().unwrap_or(var_bwithin),
            _ => sc.get("varbetween").copied().unwrap_or(var_between),
        };
        let comp_var = match factor.as_str() {
            "within" | "bwithin" => var_we,
            _ => var_be,
        };
        let delta = (var_eff / comp_var.max(1e-30)).sqrt();
        let eps_eff = match factor.as_str() {
            "within" | "bwithin" => eps,
            _ => 1.0,
        };
        let df1: f64 = match factor.as_str() {
            "within" => (k - 1) as f64,
            "bwithin" => ((g - 1) * (k - 1)) as f64,
            _ => (g - 1) as f64,
        };
        let power_n = |n: f64| -> f64 {
            let df2 = if factor == "between" { n - g as f64 } else { (n - g as f64) * (k - 1) as f64 };
            let df1_e = eps_eff * df1;
            let df2_e = eps_eff * df2;
            if df2_e <= 0.0 || df1_e <= 0.0 { return 0.0; }
            let ncp = eps_eff * n * var_eff / comp_var.max(1e-30);
            ncf_power(df1_e, df2_e, ncp, alpha)
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", delta);
        row.put("N_g", g as f64);
        row.put("N_rep", k as f64);
        row.put("Var_w", var_eff);
        row.put("Var_we", comp_var);
        row.put("Var_b", var_eff);
        row.put("Var_be", comp_var);
        row.put("Var_bw", var_eff);
        row.put("Var_bwe", comp_var);
        row.put("Var_e", sigma2);
        row.put("rho", rho);
        if cov_mat.is_some() {
            row.put("epsilon", eps_eff);
        }
        match mode {
            Mode::SampleSize => {
                let mut hi = 10.0;
                while power_n(hi) < power_t && hi < 1e7 { hi *= 2.0; }
                let min = g as f64 + 0.001;
                let n_root = solve_root_with(|n| power_n(n) - power_t, min, hi, c.solver_opts())?;
                let n = if c.nfractional { n_root } else if g > 1 { (n_root / g as f64).ceil() * g as f64 } else { n_root.ceil() };
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("N_g".into(), g as f64), ("N_rep".into(), k as f64),
                    ("Var".into(), var_eff), ("Var_c".into(), comp_var),
                ];
                if cov_mat.is_some() && factor != "between" {
                    row.study.push(("epsilon".into(), eps_eff));
                } else if !means.is_empty() && varwithin_list.is_none() && varbetween_list.is_none() && varbwithin_list.is_none() {
                    row.study.push(("Var_e".into(), sigma2));
                    row.study.push(("rho".into(), rho));
                }
                if g == 1 {
                    row.result = vec![("N".into(), n), ("N per group".into(), n)];
                } else if !grw.iter().all(|w| (*w - grw[0]).abs() < 1e-12) {
                    let mut rr = vec![("N".into(), n), ("Average N".into(), n / g as f64)];
                    for (i, &wn) in wnorm.iter().enumerate() {
                        rr.push((format!("N{}", i + 1), (n * wn).ceil()));
                    }
                    row.result = rr;
                } else {
                    row.result = vec![("N".into(), n), ("N per group".into(), n / g as f64)];
                }
                row.r_scalars = vec![("N".into(), n), ("delta".into(), delta), ("N_rep".into(), k as f64)];
                if cov_mat.is_some() { row.r_scalars.push(("epsilon".into(), eps_eff)); }
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_n(n);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("N per group".into(), n / g as f64),
                    ("delta".into(), delta), ("N_g".into(), g as f64), ("N_rep".into(), k as f64),
                ];
                if cov_mat.is_some() && factor != "between" {
                    row.study.push(("epsilon".into(), eps_eff));
                }
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta)];
                if cov_mat.is_some() { row.r_scalars.push(("epsilon".into(), eps_eff)); }
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let df2 = if factor == "between" { n - g as f64 } else { (n - g as f64) * (k - 1) as f64 };
                let df1_e = eps_eff * df1;
                let df2_e = eps_eff * df2;
                let mut hi = 0.1;
                while ncf_power(df1_e, df2_e, eps_eff * n * hi / comp_var.max(1e-30), alpha) < power_t && hi < 1e8 { hi *= 2.0; }
                let v_out = solve_root_with(|v| ncf_power(df1_e, df2_e, eps_eff * n * v / comp_var.max(1e-30), alpha) - power_t, 0.0, hi, c.solver_opts())?;
                let d_out = (v_out / comp_var.max(1e-30)).sqrt();
                row.put("N", n);
                row.put("delta", d_out);
                row.put("Var_b", v_out);
                row.put("Var_w", v_out);
                row.put("Var_bw", v_out);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                    ("N per group".into(), n / g as f64), ("N_g".into(), g as f64), ("N_rep".into(), k as f64),
                    ("Var_c".into(), comp_var),
                ];
                if cov_mat.is_some() && factor != "between" {
                    row.study.push(("epsilon".into(), eps_eff));
                }
                row.result = vec![("delta".into(), d_out), ("Var".into(), v_out)];
                row.r_scalars = vec![("delta".into(), d_out), ("Var".into(), v_out), ("N".into(), n)];
                if cov_mat.is_some() { row.r_scalars.push(("epsilon".into(), eps_eff)); }
            }
        }
        res.rows.push(row);
    }
    let mut cols = vec!["alpha", "power", "N", "N1", "N2", "delta", "N_rep", "Var_b", "Var_w", "Var_bw"];
    if cov_mat.is_some() { cols.push("epsilon"); }
    finish(&mut res, c, &cols);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power trend
// ---------------------------------------------------------------------------

pub fn eval_trend(args: &str, opts: &[Opt], c: &Common, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let mut prob_lists: Vec<Vec<f64>> = Vec::new();
    let exposure_raw = opt_raw_str(opts, &["exposure"]);
    let exposure = match exposure_raw.as_deref() {
        Some(name) => {
            if let Some(m) = lookup_matrix(matrices, name) {
                Some(matrix_from_stata(m).into_iter().flatten().collect::<Vec<f64>>())
            } else {
                Some(parse_nice(name)?)
            }
        }
        None => None,
    };
    let grweights_opt = opt_str(opts, &["grweights"]);
    if !pos.is_empty() {
        if pos.len() > 1 {
            for tok in &pos {
                prob_lists.push(parse_nice(tok)?);
            }
        } else if let Some(m) = lookup_matrix(matrices, &pos[0]) {
            for v in matrix_from_stata(m).into_iter().flatten() {
                prob_lists.push(vec![v]);
            }
        } else {
            for v in parse_nice(&pos[0])? {
                prob_lists.push(vec![v]);
            }
        }
    }
    let j = prob_lists.len().max(2);
    let weights: Vec<f64> = if let Some(ref gw) = grweights_opt {
        parse_nice(gw).unwrap_or_else(|_| vec![1.0; j])
    } else {
        vec![1.0; j]
    };
    let ws: f64 = weights.iter().sum();
    let wnorm: Vec<f64> = weights.iter().map(|w| w / ws).collect();
    let scores: Vec<f64> = if let Some(ref ex) = exposure {
        ex.clone()
    } else {
        (0..j).map(|i| i as f64).collect()
    };
    let score_mean: f64 = wnorm.iter().enumerate().map(|(i, w)| w * scores.get(i).copied().unwrap_or(0.0)).sum();
    let dx: Vec<f64> = (0..j).map(|i| scores.get(i).copied().unwrap_or(0.0) - score_mean).collect();
    let s_x2: f64 = wnorm.iter().enumerate().map(|(i, w)| w * dx[i].powi(2)).sum();

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    for (i, pl) in prob_lists.iter().enumerate() {
        let key = format!("p{}", i + 1);
        base.insert(key.clone(), pl[0]);
        if pl.len() > 1 {
            dims.push((key, pl.clone()));
        }
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result("", "Cochran-Armitage test for trend", "H0: trend = 0 versus Ha: trend != 0", "trend");
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a trend test".into(),
        Mode::Power => "Estimated power for a trend test".into(),
        Mode::EffectSize => "Estimated target proportions for a trend test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated target parameters:".into(),
    };
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let probs: Vec<f64> = (0..j).map(|i| sc.get(&format!("p{}", i + 1)).copied().unwrap_or(0.0)).collect();
        let pbar: f64 = wnorm.iter().enumerate().map(|(i, w)| w * probs[i]).sum();
        let var_alt_coef: f64 = wnorm.iter().enumerate().map(|(i, w)| w * probs[i] * (1.0 - probs[i]) * dx[i].powi(2)).sum();
        let a_coef: f64 = wnorm.iter().enumerate().map(|(i, w)| w * probs[i] * dx[i]).sum();
        let var0_coef = pbar * (1.0 - pbar) * s_x2;
        let z_coef = if var_alt_coef > 0.0 { a_coef / var_alt_coef.sqrt() } else { 0.0 };
        let dir_u = effective_dir_upper(c, a_coef);
        let z_alpha = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 });
        let power_n = |n: f64| -> f64 {
            let z = a_coef * n.sqrt() / var_alt_coef.max(1e-30).sqrt();
            let crit = z_alpha * (var0_coef / var_alt_coef.max(1e-30)).sqrt();
            if c.onesided {
                if dir_u { norm_cdf(z - crit) } else { norm_cdf(-z - crit) }
            } else {
                (norm_cdf(z - crit) + norm_cdf(-z - crit)).clamp(0.0, 1.0)
            }
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", z_coef);
        for (i, &p) in probs.iter().enumerate() {
            row.put(&format!("p{}", i + 1), p);
        }
        match mode {
            Mode::SampleSize => {
                let n_root = solve_n_ff(power_n, power_t, 2.0, true, c.solver_opts())?;
                let wunits: f64 = if grweights_opt.is_some() { weights.iter().sum() } else { j as f64 };
                let n = if c.nfractional { n_root } else { (n_root / wunits).ceil() * wunits };
                row.put("N", n);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), z_coef),
                    ("N_g".into(), j as f64),
                ];
                for (i, &p) in probs.iter().enumerate() { row.study.push((format!("p{}", i + 1), p)); }
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("delta".into(), z_coef)];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_n(n);
                row.put("N", n);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), z_coef),
                    ("N_g".into(), j as f64),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), z_coef)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let z_need = (z_alpha + inv_normal(power_t)) / n.sqrt();
                let scale = if z_coef != 0.0 { z_need / z_coef } else { 1.0 };
                row.put("N", n);
                row.put("delta", z_need);
                row.study = vec![("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n), ("N_g".into(), j as f64)];
                row.result = vec![("delta".into(), z_need), ("scale".into(), scale)];
                row.r_scalars = vec![("delta".into(), z_need), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    let mut cols: Vec<String> = vec!["alpha".into(), "power".into(), "N".into(), "delta".into()];
    for i in 1..=j { cols.push(format!("p{i}")); }
    let col_refs: Vec<&str> = cols.iter().map(|s| s.as_str()).collect();
    finish(&mut res, c, &col_refs);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power mcc
// ---------------------------------------------------------------------------

fn mcc_comb(n: usize, k: usize) -> f64 {
    if k > n { return 0.0; }
    let k = k.min(n - k);
    let mut v = 1.0;
    for i in 0..k { v *= (n - i) as f64 / (i + 1) as f64; }
    v
}

fn mcc_p1(p0: f64, orv: f64, rho: f64) -> f64 {
    let q0 = 1.0 - p0;
    let ind = orv * p0 / (q0 + orv * p0);
    if rho.abs() < 1e-15 || (orv - 1.0).abs() < 1e-12 {
        return ind;
    }
    let f = |p1: f64| -> f64 {
        let q1 = 1.0 - p1;
        let s = (p1 * q1 * p0 * q0).max(0.0).sqrt();
        let p10 = p1 * q0 - rho * s;
        let p01 = q1 * p0 - rho * s;
        p10 / p01.max(1e-15) - orv
    };
    let mut lo = p0;
    let mut hi = ind;
    if lo > hi { std::mem::swap(&mut lo, &mut hi); }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        let fm = f(mid);
        if (hi - lo) < 1e-14 { break; }
        if (ind >= p0 && fm > 0.0) || (ind < p0 && fm < 0.0) { hi = mid; } else { lo = mid; }
    }
    0.5 * (lo + hi)
}

/// Returns (e_null, var_null, e_alt, var_alt) for the Dupont (1988) matched
/// case-control test.
fn mcc_moments(p0: f64, orv: f64, rho: f64, m: usize) -> (f64, f64, f64, f64) {
    let p1 = mcc_p1(p0, orv, rho);
    let q0 = 1.0 - p0;
    let q1 = 1.0 - p1;
    let s = (p1 * q1 * p0 * q0).max(0.0).sqrt();
    let p11 = p1 * p0 + rho * s;
    let _p10 = p1 * q0 - rho * s;
    let p01 = q1 * p0 - rho * s;
    let p0p = (p11 / p1.max(1e-15)).clamp(0.0, 1.0);
    let p0m = (p01 / q1.max(1e-15)).clamp(0.0, 1.0);
    let q0p = 1.0 - p0p;
    let q0m = 1.0 - p0m;
    let mut tm = vec![0.0; m + 1];
    for (mm, tm_val) in tm.iter_mut().enumerate().skip(1) {
        *tm_val = p1 * mcc_comb(m, mm - 1) * p0p.powi((mm - 1) as i32) * q0p.powi((m - mm + 1) as i32)
            + q1 * mcc_comb(m, mm) * p0m.powi(mm as i32) * q0m.powi((m - mm) as i32);
    }
    let mom = |th: f64| -> (f64, f64) {
        let mut e = 0.0;
        let mut v = 0.0;
        for (mm, &tm_val) in tm.iter().enumerate().skip(1) {
            let den = mm as f64 * th + (m - mm + 1) as f64;
            e += mm as f64 * tm_val * th / den;
            v += mm as f64 * tm_val * th * (m - mm + 1) as f64 / (den * den);
        }
        (e, v)
    };
    let (e0, v0) = mom(1.0);
    let (e1, v1) = mom(orv);
    (e0, v0, e1, v1)
}

#[allow(clippy::too_many_arguments)]
fn mcc_power_n(n: f64, p0: f64, orv: f64, rho: f64, m: usize, alpha: f64, onesided: bool, lower: bool) -> f64 {
    let (e0, v0, e1, v1) = mcc_moments(p0, orv, rho, m);
    let d = n * (e1 - e0);
    let s0 = (n * v0).max(0.0).sqrt();
    let sa = (n * v1).max(1e-15).sqrt();
    if onesided {
        let z = inv_normal(1.0 - alpha);
        if lower { norm_cdf((-d - z * s0) / sa) } else { norm_cdf((d - z * s0) / sa) }
    } else {
        let z = inv_normal(1.0 - alpha / 2.0);
        (norm_cdf((d - z * s0) / sa) + 1.0 - norm_cdf((d + z * s0) / sa)).clamp(0.0, 1.0)
    }
}

#[allow(clippy::too_many_arguments)]
fn mcc_solve_n(p0: f64, orv: f64, rho: f64, m: usize, alpha: f64, power: f64, onesided: bool, lower: bool, s: SolverOpts) -> Result<f64, String> {
    let f = |n: f64| mcc_power_n(n, p0, orv, rho, m, alpha, onesided, lower) - power;
    let mut hi = 10.0;
    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
    if f(hi) < 0.0 { return Err("could not find a sample size".into()); }
    solve_root_with(f, 1e-6, hi, s)
}

#[allow(clippy::too_many_arguments)]
fn mcc_solve_or(p0: f64, rho: f64, m: usize, n: f64, alpha: f64, power: f64, onesided: bool, lower: bool, s: SolverOpts) -> Result<f64, String> {
    let f = |log_or: f64| mcc_power_n(n, p0, log_or.exp(), rho, m, alpha, onesided, lower) - power;
    let (lo, hi) = if lower { (-8.0, 0.0) } else { (0.0, 8.0) };
    let mut a = lo;
    let mut b = hi;
    let fa = f(a);
    let fb = f(b);
    if fa * fb > 0.0 {
        // shrink toward the null odds ratio
        a = if lower { -3.0 } else { 0.001 };
        b = if lower { -0.001 } else { 3.0 };
    }
    solve_root_with(f, a, b, s).map(|x| x.exp())
}

pub fn eval_mcc(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let p_list = if !pos.is_empty() { parse_nice(&pos[0])? } else { vec![0.0] };
    let oratio = opt_f64_list(opts, &["oratio", "or"])?.unwrap_or_else(|| vec![1.0]);
    let corr = opt_f64_list(opts, &["corr"])?.unwrap_or_else(|| vec![0.0]);
    let m_list = opt_f64_list(opts, &["m"])?.unwrap_or_else(|| vec![1.0]);
    let compare = has_opt(opts, &["compare"]);
    let lower_dir = c.direction == "lower";
    let mut res = base_result(
        "",
        "Asymptotic z test",
        match (c.onesided, lower_dir) {
            (false, _) => "H0: OR = 1 versus Ha: OR != 1",
            (true, true) => "H0: OR = 1 versus Ha: OR < 1",
            (true, false) => "H0: OR = 1 versus Ha: OR > 1",
        },
        "mcc",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a matched case-control study".into(),
        Mode::Power => "Estimated power for a matched case-control study".into(),
        Mode::EffectSize => "Estimated odds ratio for a matched case-control study".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and odds ratio:".into(),
    };
    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    if p_list.len() > 1 { dims.push(("p".into(), p_list.clone())); }
    if oratio.len() > 1 { dims.push(("oratio".into(), oratio.clone())); }
    if corr.len() > 1 { dims.push(("corr".into(), corr.clone())); }
    if m_list.len() > 1 { dims.push(("m".into(), m_list.clone())); }
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    base.insert("p".into(), p_list[0]);
    base.insert("oratio".into(), oratio[0]);
    base.insert("corr".into(), corr[0]);
    base.insert("m".into(), m_list[0]);
    let scenarios = expand_combos(&dims, c.parallel, &base);
    for sc in scenarios {
        let p = sc.get("p").copied().unwrap_or(0.0);
        let mut orv = sc.get("oratio").copied().unwrap_or(1.0);
        let rho = sc.get("corr").copied().unwrap_or(0.0);
        let m = sc.get("m").copied().unwrap_or(1.0).round().max(1.0) as usize;
        let alpha = sc.get("alpha").copied().unwrap_or(0.05);
        let power_t = sc.get("power").copied().unwrap_or(0.8);
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("p", p);
        row.put("M", m as f64);
        row.put("corr", rho);
        match mode {
            Mode::SampleSize => {
                let n_frac = mcc_solve_n(p, orv, rho, m, alpha, power_t, c.onesided, lower_dir, c.solver_opts())?;
                let n = if c.nfractional { n_frac } else { n_frac.ceil() };
                row.put("N", n);
                row.put("oratio", orv);
                row.put("delta", orv);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), orv),
                    ("p0".into(), p), ("oratio".into(), orv), ("corr".into(), rho), ("M".into(), m as f64),
                ];
                row.result = vec![("N".into(), n)];
                if compare && m != 1 {
                    let n1 = mcc_solve_n(p, orv, rho, 1, alpha, power_t, c.onesided, lower_dir, c.solver_opts())?;
                    let f_m = if c.nfractional { n_frac / n1 } else { n.ceil() / n1.ceil() };
                    row.put("F_M", f_m);
                    row.result.push(("F_M".into(), f_m));
                    row.r_scalars.push(("F_M".into(), f_m));
                }
                row.r_scalars.extend([
                    ("N".into(), n), ("oratio".into(), orv), ("p0".into(), p), ("corr".into(), rho), ("M".into(), m as f64),
                ]);
            }
            Mode::Power => {
                let n = sc.get("N").copied().or_else(|| c.n.as_ref().map(|v| v[0])).ok_or("n() required")?;
                let pw = mcc_power_n(n, p, orv, rho, m, alpha, c.onesided, lower_dir);
                row.put("N", n);
                row.put("power", pw);
                row.put("oratio", orv);
                row.put("delta", orv);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), orv),
                    ("p0".into(), p), ("oratio".into(), orv), ("corr".into(), rho), ("M".into(), m as f64),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("oratio".into(), orv), ("p0".into(), p), ("corr".into(), rho), ("M".into(), m as f64)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().or_else(|| c.n.as_ref().map(|v| v[0])).ok_or("n() required")?;
                orv = mcc_solve_or(p, rho, m, n, alpha, power_t, c.onesided, lower_dir, c.solver_opts())?;
                row.put("N", n);
                row.put("oratio", orv);
                row.put("delta", orv);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                    ("p0".into(), p), ("corr".into(), rho), ("M".into(), m as f64),
                ];
                row.result = vec![("delta".into(), orv), ("oratio".into(), orv)];
                row.r_scalars = vec![("delta".into(), orv), ("oratio".into(), orv), ("N".into(), n), ("p0".into(), p), ("corr".into(), rho), ("M".into(), m as f64)];
            }
        }
        res.rows.push(row);
    }
    let subtitle = format!("Asymptotic z test, 1:{} matched design", m_list[0].round() as i64);
    res.subtitle = subtitle;
    res.default_columns = ["alpha", "power", "N", "delta", "M", "p0", "oratio", "corr"]
        .into_iter().map(String::from).collect();
    res.labels.insert("N".into(), "N cases".into());
    c.apply_common(&mut res);
    res.supports_graph = true;
    Ok(res)
}

// ---------------------------------------------------------------------------
// power cmh
// ---------------------------------------------------------------------------

/// Woolson-Bean-Rojas / Nam CMH stratified score-test moments per unit total N:
/// returns (mu, v0, va) across K strata with control probs `p1`, common odds ratio `orv`,
/// normalized stratum weights `w`, and experimental-arm fractions `t`.
fn cmh_moments(p1: &[f64], orv: f64, w: &[f64], t: &[f64]) -> (f64, f64, f64) {
    let mut mu = 0.0;
    let mut v0 = 0.0;
    let mut va = 0.0;
    for k in 0..p1.len() {
        let p1k = p1[k];
        let p2k = (orv * p1k) / (1.0 - p1k + orv * p1k).max(1e-30);
        let wk = w[k];
        let tk = t[k];
        let pbar = (1.0 - tk) * p1k + tk * p2k;
        let coeff = wk * tk * (1.0 - tk);
        mu += coeff * (p2k - p1k);
        v0 += coeff * pbar * (1.0 - pbar);
        va += coeff * ((1.0 - tk) * p2k * (1.0 - p2k) + tk * p1k * (1.0 - p1k));
    }
    (mu, v0, va)
}

#[allow(clippy::too_many_arguments)]
fn cmh_power(n: f64, p1: &[f64], orv: f64, w: &[f64], t: &[f64], alpha: f64, one: bool, dir_u: bool, continuity: bool) -> f64 {
    if n <= 0.0 { return 0.0; }
    let (mu, v0, va) = cmh_moments(p1, orv, w, t);
    let sd0 = v0.max(1e-30).sqrt();
    let sda = va.max(1e-30).sqrt();
    let cc = if continuity { 0.5 / n.sqrt() } else { 0.0 };
    let zc = inv_normal(1.0 - alpha / if one { 1.0 } else { 2.0 });
    let u = ((mu * n.sqrt() - cc) - zc * sd0) / sda;
    let l = ((-mu * n.sqrt() - cc) - zc * sd0) / sda;
    if one {
        if dir_u { norm_cdf(u) } else { norm_cdf(l) }
    } else {
        (norm_cdf(u) + norm_cdf(l)).clamp(0.0, 1.0)
    }
}

pub fn eval_cmh(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let mut prob_lists: Vec<Vec<f64>> = Vec::new();
    for tok in &pos {
        prob_lists.push(parse_nice(tok)?);
    }
    if prob_lists.len() < 2 {
        return Err("power cmh requires at least 2 stratum probabilities".into());
    }
    let k_strata = prob_lists.len();
    let oratio_list = opt_f64_list(opts, &["oratio", "or"])?.unwrap_or_else(|| vec![1.0]);
    let strweights_opt = opt_f64_list_spec(opts, &[("strweights", 4)])?;
    let grweights_opt = opt_f64_list_spec(opts, &[("grweights", 3)])?;
    let nperstratum_list = opt_f64_list_spec(opts, &[("nperstratum", 4)])?;
    let continuity = has_opt_spec(opts, &[("continuity", 4)]);

    let raw_w: Vec<f64> = if let Some(ref sw) = strweights_opt {
        if sw.len() != k_strata {
            return Err(format!("strweights() must specify {k_strata} weights"));
        }
        sw.clone()
    } else {
        vec![1.0; k_strata]
    };
    let w_sum: f64 = raw_w.iter().sum();
    if w_sum <= 0.0 {
        return Err("strweights() must sum to a positive number".into());
    }
    let w_norm: Vec<f64> = raw_w.iter().map(|x| x / w_sum).collect();

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    base_dims_common(c, mode, &mut dims, true);
    let mut base = base_sc(c, mode, true);
    for (i, pl) in prob_lists.iter().enumerate() {
        let key = format!("p{}", i + 1);
        base.insert(key.clone(), pl[0]);
        if pl.len() > 1 { dims.push((key, pl.clone())); }
    }
    if oratio_list.len() > 1 { dims.push(("oratio".into(), oratio_list.clone())); }
    base.insert("oratio".into(), oratio_list[0]);
    if let Some(ref nps) = nperstratum_list {
        if nps.len() > 1 { dims.push(("nperstratum".into(), nps.clone())); }
        base.insert("nperstratum".into(), nps[0]);
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut dir_tracker = DirectionTracker::default();
    let mut res = base_result("", "Cochran-Mantel-Haenszel test", "H0: OR = 1 versus Ha: OR != 1", "cmh");
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for a Cochran-Mantel-Haenszel test".into(),
        Mode::Power => "Estimated power for a Cochran-Mantel-Haenszel test".into(),
        Mode::EffectSize => "Estimated odds ratio for a Cochran-Mantel-Haenszel test".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and odds ratio:".into(),
    };

    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let orv = sc["oratio"];
        let nratio = sc.get("nratio").copied().unwrap_or(1.0);
        let p1: Vec<f64> = (0..k_strata).map(|i| sc[&format!("p{}", i + 1)]).collect();
        let t_frac: Vec<f64> = if let Some(ref gw) = grweights_opt {
            if gw.len() == 2 {
                vec![gw[1] / (gw[0] + gw[1]); k_strata]
            } else if gw.len() == 2 * k_strata {
                (0..k_strata).map(|k| gw[2 * k + 1] / (gw[2 * k] + gw[2 * k + 1])).collect()
            } else {
                vec![nratio / (1.0 + nratio); k_strata]
            }
        } else {
            vec![nratio / (1.0 + nratio); k_strata]
        };
        let dir_u = effective_dir_upper(c, orv - 1.0);
        if mode != Mode::EffectSize {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("oratio", orv);
        row.put("delta", orv);
        row.put("N_g", k_strata as f64);
        for (i, &p) in p1.iter().enumerate() {
            row.put(&format!("p{}", i + 1), p);
        }
        match mode {
            Mode::SampleSize => {
                if (orv - 1.0).abs() < 1e-12 {
                    return Err("oratio() must differ from 1".into());
                }
                let f = |n: f64| cmh_power(n, &p1, orv, &w_norm, &t_frac, alpha, c.onesided, dir_u, continuity) - power_t;
                let n = solve_n_ff(|n| f(n) + power_t, power_t, 2.0, c.nfractional, c.solver_opts())?;
                row.put("N", n);
                let mut study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t),
                    ("oratio".into(), orv), ("N_g".into(), k_strata as f64),
                ];
                for (i, &p) in p1.iter().enumerate() { study.push((format!("p{}", i + 1), p)); }
                row.study = study;
                row.result = vec![("N".into(), n)];
                row.r_scalars = vec![("N".into(), n), ("oratio".into(), orv), ("delta".into(), orv)];
            }
            Mode::Power => {
                let n = if let Some(nps) = sc.get("nperstratum").copied() {
                    nps * k_strata as f64
                } else {
                    sc.get("N").copied().ok_or("n() required")?
                };
                let pw = cmh_power(n, &p1, orv, &w_norm, &t_frac, alpha, c.onesided, dir_u, continuity);
                row.put("N", n);
                row.put("power", pw);
                let mut study = vec![
                    ("alpha".into(), alpha), ("N".into(), n),
                    ("oratio".into(), orv), ("N_g".into(), k_strata as f64),
                ];
                for (i, &p) in p1.iter().enumerate() { study.push((format!("p{}", i + 1), p)); }
                row.study = study;
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("oratio".into(), orv)];
            }
            Mode::EffectSize => {
                let n = if let Some(nps) = sc.get("nperstratum").copied() {
                    nps * k_strata as f64
                } else {
                    sc.get("N").copied().ok_or("n() required")?
                };
                let lower = c.direction == "lower";
                let sign = if lower { -1.0 } else { 1.0 };
                let f = |mag: f64| {
                    let or_try = (sign * mag).exp();
                    cmh_power(n, &p1, or_try, &w_norm, &t_frac, alpha, c.onesided, sign > 0.0, continuity) - power_t
                };
                let mut hi = 0.05;
                while f(hi) < 0.0 && hi < 20.0 { hi *= 1.6; }
                let log_or = solve_root_with(f, 0.0, hi, c.solver_opts())?;
                let or_out = (sign * log_or).exp();
                row.put("N", n);
                row.put("oratio", or_out);
                row.put("delta", or_out);
                let mut study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                    ("N_g".into(), k_strata as f64),
                ];
                for (i, &p) in p1.iter().enumerate() { study.push((format!("p{}", i + 1), p)); }
                row.study = study;
                row.result = vec![("delta".into(), or_out), ("oratio".into(), or_out)];
                row.r_scalars = vec![("delta".into(), or_out), ("oratio".into(), or_out), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    let mut cols: Vec<String> = vec!["alpha".into(), "power".into(), "N".into(), "delta".into()];
    for i in 1..=k_strata { cols.push(format!("p{i}")); }
    cols.push("oratio".into());
    let col_refs: Vec<&str> = cols.iter().map(|s| s.as_str()).collect();
    dir_tracker.apply(
        &mut res,
        c,
        "H0: OR = 1 versus Ha: OR != 1",
        "H0: OR = 1 versus Ha: OR > 1",
        "H0: OR = 1 versus Ha: OR < 1",
    );
    finish(&mut res, c, &col_refs);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power cox
// ---------------------------------------------------------------------------

pub fn eval_cox(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let coef_list = if !pos.is_empty() { Some(parse_nice(&pos[0])?) } else { None };
    let hratio_list = opt_f64_list(opts, &["hratio", "hr"])?;
    let effect = opt_str(opts, &["effect"]).unwrap_or_else(|| "coef".into());
    let sd_list = opt_f64_list(opts, &["sd"])?.unwrap_or_else(|| vec![0.5]);
    let r2_list = opt_f64_list(opts, &["r2"])?.unwrap_or_else(|| vec![0.0]);
    let ep_list = opt_f64_list(opts, &["eventprob"])?.unwrap_or_else(|| vec![1.0]);
    let dir_lower = if c.direction_given { c.direction == "lower" } else { true };
    let beta_of = |sc: &HashMap<String, f64>| -> f64 {
        if let Some(v) = sc.get("b1").copied() { return v; }
        if let Some(v) = sc.get("hratio").copied() { return v.ln(); }
        if let Some(v) = sc.get("coef").copied() { return v; }
        (0.5_f64).ln()
    };
    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    if let Some(ref v) = coef_list { if v.len() > 1 { dims.push(("b1".into(), v.clone())); } }
    if let Some(ref v) = hratio_list { if v.len() > 1 { dims.push(("hratio".into(), v.clone())); } }
    if sd_list.len() > 1 { dims.push(("sd".into(), sd_list.clone())); }
    if r2_list.len() > 1 { dims.push(("r2".into(), r2_list.clone())); }
    if ep_list.len() > 1 { dims.push(("Pr_E".into(), ep_list.clone())); }
    base_dims_common(c, mode, &mut dims, false);
    let mut base = base_sc(c, mode, false);
    if let Some(ref v) = coef_list { base.insert("b1".into(), v[0]); }
    if let Some(ref v) = hratio_list { base.insert("hratio".into(), v[0]); }
    base.insert("sd".into(), sd_list[0]);
    base.insert("r2".into(), r2_list[0]);
    base.insert("Pr_E".into(), ep_list[0]);
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result(
        "",
        "Wald test",
        match (c.onesided, dir_lower) {
            (false, _) => "H0: beta1 = 0 versus Ha: beta1 != 0",
            (true, true) => "H0: beta1 = 0 versus Ha: beta1 < 0",
            (true, false) => "H0: beta1 = 0 versus Ha: beta1 > 0",
        },
        "cox",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample size for Cox PH regression".into(),
        Mode::Power => "Estimated power for Cox PH regression".into(),
        Mode::EffectSize => if effect == "hratio" {
            "Estimated target hazard ratio for Cox PH regression".into()
        } else {
            "Estimated target coefficient for Cox PH regression".into()
        },
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated number of events and sample size:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target coefficient:".into(),
    };
    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc.get("alpha").copied().unwrap_or(0.05);
        let power_t = sc.get("power").copied().unwrap_or(0.8);
        let beta = beta_of(&sc);
        let sdv = sc.get("sd").copied().unwrap_or(0.5);
        let r2v = sc.get("r2").copied().unwrap_or(0.0);
        let ep = sc.get("Pr_E").copied().or_else(|| sc.get("eventprob").copied()).unwrap_or(1.0);
        let effect_var = (sdv * sdv * (1.0 - r2v)).max(1e-15);
        let dir_u = if c.direction_given { c.direction != "lower" } else { beta >= 0.0 };
        dir_tracker.record(dir_u);
        let z_per_sqrt_events = beta.abs() * effect_var.sqrt();
        let power_n = |n: f64| -> f64 {
            let events = n * ep;
            let z = beta * (effect_var * events).sqrt();
            one_sided_power_z(z, alpha, c.onesided, dir_u)
        };
        let delta_disp = if effect == "hratio" { beta.exp() } else { beta };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", delta_disp);
        row.put("hratio", beta.exp());
        row.put("coef", beta);
        row.put("b1", beta);
        row.put("sd", sdv);
        row.put("r2", r2v);
        row.put("Pr_E", ep);
        row.put("eventprob", ep);
        match mode {
            Mode::SampleSize => {
                if beta.abs() < 1e-12 {
                    return Err("null effect (beta = 0 / hratio = 1) is not allowed for sample size computation".into());
                }
                if !(ep > 0.0 && ep <= 1.0) {
                    return Err("eventprob() must be in (0, 1]".into());
                }
                if c.onesided && c.direction_given && ((dir_u && beta < 0.0) || (!dir_u && beta > 0.0)) {
                    return Err("effect direction is inconsistent with direction() option".into());
                }
                let zsum = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 }) + inv_normal(power_t);
                let events_raw = (zsum / z_per_sqrt_events).powi(2);
                let events_disp = if c.nfractional { events_raw } else { events_raw.ceil() };
                let n_raw = events_raw / ep;
                let n = if c.nfractional { n_raw } else { n_raw.ceil() };
                row.put("N", n);
                row.put("E", events_disp);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta_disp),
                ];
                if effect != "hratio" { row.study.push(("b1".into(), beta)); }
                row.study.push(("hratio".into(), beta.exp()));
                row.study.push(("sd".into(), sdv));
                if r2v != 0.0 { row.study.push(("R2".into(), r2v)); }
                row.study.push(("Pr_E".into(), ep));
                row.result = vec![("N".into(), n), ("E".into(), events_disp)];
                row.r_scalars = vec![("N".into(), n), ("E".into(), events_raw), ("delta".into(), delta_disp), ("hratio".into(), beta.exp())];
            }
            Mode::Power => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let pw = power_n(n);
                let events = (n * ep).ceil();
                row.put("N", n);
                row.put("E", events);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), delta_disp),
                    ("sd".into(), sdv),
                ];
                if r2v != 0.0 { row.study.push(("R2".into(), r2v)); }
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("delta".into(), delta_disp), ("E".into(), n * ep)];
            }
            Mode::EffectSize => {
                let n = sc.get("N").copied().ok_or("n() required")?;
                let z_need = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 }) + inv_normal(power_t);
                let beta_abs = z_need / (effect_var * n * ep).max(1e-15).sqrt();
                let beta_out = if dir_lower { -beta_abs } else { beta_abs };
                let delta_out = if effect == "hratio" { beta_out.exp() } else { beta_out };
                row.put("N", n);
                row.put("E", (n * ep).ceil());
                row.put("delta", delta_out);
                row.put("b1", beta_out);
                row.put("hratio", beta_out.exp());
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n),
                    ("sd".into(), sdv),
                ];
                if r2v != 0.0 { row.study.push(("R2".into(), r2v)); }
                row.result = vec![("delta".into(), delta_out), ("b1".into(), beta_out), ("hratio".into(), beta_out.exp())];
                row.r_scalars = vec![("delta".into(), delta_out), ("b1".into(), beta_out), ("hratio".into(), beta_out.exp()), ("N".into(), n)];
            }
        }
        res.rows.push(row);
    }
    dir_tracker.apply(
        &mut res,
        c,
        "H0: beta1 = 0 versus Ha: beta1 != 0",
        "H0: beta1 = 0 versus Ha: beta1 > 0",
        "H0: beta1 = 0 versus Ha: beta1 < 0",
    );
    finish(&mut res, c, &["alpha", "power", "N", "E", "delta", "hratio", "sd", "R2", "Pr_E"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power exponential
// ---------------------------------------------------------------------------

pub fn eval_exponential(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let v1_list = if !pos.is_empty() { parse_nice(&pos[0])? } else { vec![0.5] };
    let v2_list = if pos.len() >= 2 { Some(parse_nice(&pos[1])?) } else { None };
    let hratio_opt = opt_f64_list(opts, &["hratio", "hr"])?;
    let hdiff_opt = opt_f64_list(opts, &["hdifference"])?;
    let time_opt = opt_f64_list(opts, &["time", "t"])?;
    let studytime_opt = opt_f64_list(opts, &["studytime"])?;
    let aperiod_opt = opt_f64_list(opts, &["aperiod"])?;
    let fperiod_opt = opt_f64_list(opts, &["fperiod"])?;
    let loghazard = has_opt(opts, &["loghazard"]);
    let unconditional = has_opt(opts, &["unconditional"]);
    let effect_opt = opt_str(opts, &["effect"]);
    let surv_input = time_opt.is_some();
    let test_log = loghazard;
    let effect = effect_opt.unwrap_or_else(|| if loghazard { "loghazard".into() } else { "hdifference".into() });

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    base_dims_common(c, mode, &mut dims, true);
    let mut base = base_sc(c, mode, true);
    base.insert("v1".into(), v1_list[0]);
    if v1_list.len() > 1 { dims.push(("v1".into(), v1_list.clone())); }
    if let Some(ref v) = v2_list {
        base.insert("v2".into(), v[0]);
        if v.len() > 1 { dims.push(("v2".into(), v.clone())); }
    }
    if let Some(ref v) = hratio_opt {
        base.insert("hratio".into(), v[0]);
        if v.len() > 1 { dims.push(("hratio".into(), v.clone())); }
    }
    if let Some(ref v) = hdiff_opt {
        base.insert("hdifference".into(), v[0]);
        if v.len() > 1 { dims.push(("hdifference".into(), v.clone())); }
    }
    if let Some(ref v) = time_opt {
        base.insert("time".into(), v[0]);
        if v.len() > 1 { dims.push(("time".into(), v.clone())); }
    } else {
        base.insert("time".into(), 1.0);
    }
    if let Some(ref v) = studytime_opt {
        base.insert("studytime".into(), v[0]);
        if v.len() > 1 { dims.push(("studytime".into(), v.clone())); }
    }
    if let Some(ref v) = aperiod_opt {
        base.insert("aperiod".into(), v[0]);
        if v.len() > 1 { dims.push(("aperiod".into(), v.clone())); }
    } else {
        base.insert("aperiod".into(), 0.0);
    }
    if let Some(ref v) = fperiod_opt {
        base.insert("fperiod".into(), v[0]);
        if v.len() > 1 { dims.push(("fperiod".into(), v.clone())); }
    }
    let has_censor = aperiod_opt.is_some() || fperiod_opt.is_some() || studytime_opt.is_some();
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let subtitle = format!(
        "Exponential test, {}, {}",
        if test_log { "log hazard-ratio" } else { "hazard difference" },
        if unconditional { "unconditional" } else { "conditional" }
    );
    let mut res = base_result(
        "",
        &subtitle,
        if test_log {
            match (c.onesided, c.direction.as_str()) {
                (false, _) => "H0: ln(HR) = 0 versus Ha: ln(HR) != 0",
                (true, "lower") => "H0: ln(HR) = 0 versus Ha: ln(HR) < 0",
                (true, _) => "H0: ln(HR) = 0 versus Ha: ln(HR) > 0",
            }
        } else {
            match (c.onesided, c.direction.as_str()) {
                (false, _) => "H0: h2 = h1 versus Ha: h2 != h1",
                (true, "lower") => "H0: h2 = h1 versus Ha: h2 < h1",
                (true, _) => "H0: h2 = h1 versus Ha: h2 > h1",
            }
        },
        "exponential",
    );
    res.title = match mode {
        Mode::SampleSize => "Estimated sample sizes for two-sample comparison of survivor functions".into(),
        Mode::Power => "Estimated power for two-sample comparison of survivor functions".into(),
        Mode::EffectSize => "Estimated effect size for two-sample comparison of survivor functions".into(),
    };
    res.result_heading = match mode {
        Mode::SampleSize => "Estimated sample sizes:".into(),
        Mode::Power => "Estimated power:".into(),
        Mode::EffectSize => "Estimated effect size and target hazards:".into(),
    };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let time = sc["time"];
        let to_haz = |v: f64| -> f64 { if surv_input { -v.ln() / time.max(1e-15) } else { v } };
        let h1 = to_haz(sc["v1"]);
        let h2 = if let Some(v2) = sc.get("v2").copied() {
            to_haz(v2)
        } else if let Some(hr) = sc.get("hratio").copied() {
            h1 * hr
        } else if let Some(hd) = sc.get("hdifference").copied() {
            h1 + hd
        } else {
            h1 * 0.5
        };
        let effect_hr = h2 / h1;
        let delta_test = if test_log { effect_hr.ln() } else { h2 - h1 };
        let delta_disp = match effect.as_str() {
            "hratio" => effect_hr,
            "loghazard" | "lnhratio" => effect_hr.ln(),
            _ => h2 - h1,
        };
        let r = sc["aperiod"];
        let f = if let Some(fp) = sc.get("fperiod").copied() {
            fp
        } else if let Some(st) = sc.get("studytime").copied() {
            (st - r).max(0.0)
        } else {
            0.0
        };
        let nratio_in = if c.nratio_given { sc["nratio"] } else { 1.0 };
        let surv_n = if mode != Mode::SampleSize {
            Some(resolve_survival_n(&sc, nratio_in, c.nfractional)?)
        } else {
            None
        };
        let nratio = surv_n.map(|(_, _, _, nr)| nr).unwrap_or(nratio_in);
        let p1_alloc = 1.0 / (1.0 + nratio);
        let p2_alloc = nratio / (1.0 + nratio);
        let p_e = |lam: f64| -> f64 {
            if !has_censor || lam <= 0.0 { return 1.0; }
            if r <= 1e-12 {
                1.0 - (-lam * f).exp()
            } else {
                let t = f + r;
                let ex = (-lam * (t - r)).exp() - (-lam * t).exp();
                1.0 - ex / (lam * r)
            }
        };
        let lam_o = p1_alloc * h1 + p2_alloc * h2;
        let zeta = |lam: f64, overall: bool| -> f64 {
            let pe = p_e(lam);
            if test_log { 1.0 / pe.max(1e-15) } else {
                let l = if overall { lam_o } else { lam };
                l * l / pe.max(1e-15)
            }
        };
        let xsi_o = zeta(lam_o, true) / p1_alloc + zeta(lam_o, true) / p2_alloc;
        let xsi_a = zeta(h1, false) / p1_alloc + zeta(h2, false) / p2_alloc;
        let za = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 });
        let zb = inv_normal(power_t);
        let dir_u = effective_dir_upper(c, delta_test);
        let power_of_h2 = |n: f64, h2_cand: f64, dir_upper: bool| -> f64 {
            let hr_cand = h2_cand / h1;
            let d_cand = if test_log { hr_cand.ln() } else { h2_cand - h1 };
            let lam_o_c = p1_alloc * h1 + p2_alloc * h2_cand;
            let zeta_c = |lam: f64, overall: bool| -> f64 {
                let pe = p_e(lam);
                if test_log {
                    1.0 / pe.max(1e-15)
                } else {
                    let l = if overall { lam_o_c } else { lam };
                    l * l / pe.max(1e-15)
                }
            };
            let xsi_o_c = zeta_c(lam_o_c, true) / p1_alloc + zeta_c(lam_o_c, true) / p2_alloc;
            let xsi_a_c = zeta_c(h1, false) / p1_alloc + zeta_c(h2_cand, false) / p2_alloc;
            let s0 = xsi_o_c.sqrt();
            let sa = xsi_a_c.sqrt();
            let u = if unconditional {
                d_cand * n.sqrt() / sa - za
            } else {
                (d_cand * n.sqrt() - za * s0) / sa
            };
            let l = if unconditional {
                -d_cand * n.sqrt() / sa - za
            } else {
                (-d_cand * n.sqrt() - za * s0) / sa
            };
            if c.onesided {
                if dir_upper { norm_cdf(u) } else { norm_cdf(l) }
            } else {
                (norm_cdf(u) + norm_cdf(l)).clamp(0.0, 1.0)
            }
        };
        let n_to_display = |n_raw: f64, frac: bool| -> (f64, f64, f64) {
            let n1_raw = n_raw * p1_alloc;
            let n2_raw = n_raw * p2_alloc;
            if frac {
                (n_raw, n1_raw, n2_raw)
            } else {
                let n1 = n1_raw.ceil();
                let n2 = n2_raw.ceil();
                (n1 + n2, n1, n2)
            }
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("h1", h1);
        row.put("h2", h2);
        row.put("hratio", effect_hr);
        row.put("lnhratio", effect_hr.ln());
        row.put("delta", delta_disp);
        row.put("time", time);
        if surv_input || has_censor {
            row.put("s1", (-h1 * time).exp());
            row.put("s2", (-h2 * time).exp());
        }
        if has_censor {
            row.put("Pr_E", (p_e(h1) + p_e(h2)) / 2.0);
        }
        match mode {
            Mode::SampleSize => {
                if delta_test.abs() < 1e-12 {
                    return Err("null effect (h1 = h2 / hratio = 1) is not allowed for sample size computation".into());
                }
                if c.onesided && c.direction_given && ((dir_u && delta_test < 0.0) || (!dir_u && delta_test > 0.0)) {
                    return Err("effect direction is inconsistent with direction() option".into());
                }
                dir_tracker.record(dir_u);
                let numer = if unconditional { (za + zb).powi(2) * xsi_a } else { (za * xsi_o.sqrt() + zb * xsi_a.sqrt()).powi(2) };
                let n_raw = numer / (delta_test * delta_test);
                let (n_disp, n1, n2) = n_to_display(n_raw, c.nfractional);
                row.put("N", n_disp);
                row.put("N1", n1);
                row.put("N2", n2);
                row.study = vec![("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta_disp)];
                if c.nratio_given { row.study.push(("N2/N1".into(), nratio)); }
                row.study.push(("h1".into(), h1));
                row.study.push(("h2".into(), h2));
                row.study.push(("hratio".into(), effect_hr));
                if surv_input { row.study.push(("t".into(), time)); }
                row.result = if c.nratio_given {
                    vec![("N".into(), n_disp), ("N1".into(), n1), ("N2".into(), n2)]
                } else {
                    vec![("N".into(), n_disp), ("N per group".into(), n1)]
                };
                row.r_scalars = vec![
                    ("N".into(), n_disp), ("N1".into(), n1), ("N2".into(), n2),
                    ("hratio".into(), effect_hr), ("delta".into(), delta_disp),
                    ("h1".into(), h1), ("h2".into(), h2),
                ];
            }
            Mode::Power => {
                let (n, n1_eff, n2_eff, _) = surv_n.ok_or("n() or n1() or n2() required")?;
                dir_tracker.record(dir_u);
                let pw = power_of_h2(n, h2, dir_u);
                let (n1, n2) = if sc.contains_key("N1") || sc.contains_key("N2") {
                    (n1_eff, n2_eff)
                } else {
                    let (_, a, b) = n_to_display(n, c.nfractional);
                    (a, b)
                };
                row.put("N", n);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("power", pw);
                row.study = vec![("alpha".into(), alpha), ("N".into(), n), ("delta".into(), delta_disp)];
                if c.nratio_given { row.study.push(("N2/N1".into(), nratio)); }
                row.study.push(("h1".into(), h1));
                row.study.push(("h2".into(), h2));
                row.study.push(("hratio".into(), effect_hr));
                if surv_input { row.study.push(("t".into(), time)); }
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![
                    ("power".into(), pw), ("N".into(), n), ("N1".into(), n1), ("N2".into(), n2),
                    ("hratio".into(), effect_hr), ("delta".into(), delta_disp), ("h1".into(), h1), ("h2".into(), h2),
                ];
            }
            Mode::EffectSize => {
                let (n, n1_eff, n2_eff, _) = surv_n.ok_or("n() or n1() or n2() required")?;
                let (n1, n2) = if sc.contains_key("N1") || sc.contains_key("N2") {
                    (n1_eff, n2_eff)
                } else {
                    let (_, a, b) = n_to_display(n, c.nfractional);
                    (a, b)
                };
                let lower = if c.direction_given { c.direction == "lower" } else { true };
                let dir_upper = !lower;
                dir_tracker.record(dir_upper);
                let fz = |mag: f64| -> f64 {
                    let h2_cand = h1 * (if lower { -mag } else { mag }).exp();
                    power_of_h2(n, h2_cand, dir_upper) - power_t
                };
                let mut hi = 0.05;
                while fz(hi) < 0.0 && hi < 50.0 { hi *= 1.6; }
                if fz(hi) < 0.0 {
                    return Err("could not bracket target hazard for exponential effect size".into());
                }
                let mag_out = solve_root_with(fz, 0.0, hi, c.solver_opts())?;
                let h2_out = h1 * (if lower { -mag_out } else { mag_out }).exp();
                let hr_out = h2_out / h1;
                let delta_out = match effect.as_str() {
                    "hratio" => hr_out,
                    "loghazard" | "lnhratio" => hr_out.ln(),
                    _ => h2_out - h1,
                };
                row.put("N", n);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("delta", delta_out);
                row.put("hratio", hr_out);
                row.put("h1", h1);
                row.put("h2", h2_out);
                if surv_input || has_censor {
                    row.put("s2", (-h2_out * time).exp());
                }
                if has_censor {
                    row.put("Pr_E", (p_e(h1) + p_e(h2_out)) / 2.0);
                }
                row.study = vec![("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n), ("h1".into(), h1)];
                row.result = vec![("delta".into(), delta_out), ("h2".into(), h2_out), ("hratio".into(), hr_out)];
                row.r_scalars = vec![
                    ("delta".into(), delta_out), ("hratio".into(), hr_out), ("h1".into(), h1), ("h2".into(), h2_out),
                    ("N".into(), n), ("N1".into(), n1), ("N2".into(), n2),
                ];
            }
        }
        res.rows.push(row);
    }
    if test_log {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: ln(HR) = 0 versus Ha: ln(HR) != 0",
            "H0: ln(HR) = 0 versus Ha: ln(HR) > 0",
            "H0: ln(HR) = 0 versus Ha: ln(HR) < 0",
        );
    } else {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: h2 = h1 versus Ha: h2 != h1",
            "H0: h2 = h1 versus Ha: h2 > h1",
            "H0: h2 = h1 versus Ha: h2 < h1",
        );
    }
    finish(&mut res, c, &["alpha", "power", "N", "N1", "N2", "delta", "hratio", "h1", "h2", "Pr_E"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// power logrank
// ---------------------------------------------------------------------------

pub fn eval_logrank(args: &str, opts: &[Opt], c: &Common, matrices: &HashMap<String, StataMatrix>) -> Result<PssResult, String> {
    let mode = mode_for(c);
    let pos = split_words_balanced(args);
    let s1_list = if !pos.is_empty() { Some(parse_nice(&pos[0])?) } else { None };
    let s2_list = if pos.len() >= 2 { Some(parse_nice(&pos[1])?) } else { None };
    let hratio_opt = opt_f64_list(opts, &["hratio", "hr"])?;
    let lnhratio_opt = opt_f64_list(opts, &["lnhratio"])?;
    let effect_given = opt_str(opts, &["effect"]);
    let effect = effect_given.clone().unwrap_or_else(|| if has_opt(opts, &["schoenfeld"]) { "lnhratio".into() } else { "hratio".into() });
    let schoenfeld = has_opt(opts, &["schoenfeld"]);
    let wdprob_list = opt_f64_list(opts, &["wdprob"])?.unwrap_or_else(|| vec![0.0]);
    let simpson: Option<Vec<f64>> = if let Some(raw_sp) = opt_raw_str(opts, &["simpson"]) {
        let vals = if let Some(m) = lookup_matrix(matrices, &raw_sp) {
            matrix_from_stata(m).into_iter().flatten().collect::<Vec<f64>>()
        } else {
            parse_nice(&raw_sp)?
        };
        if vals.len() != 3 {
            return Err(format!("simpson() requires exactly 3 survival probabilities, got {}", vals.len()));
        }
        for &v in &vals {
            if !(v > 0.0 && v < 1.0) {
                return Err(format!("simpson() values must be strictly between 0 and 1, got {v}"));
            }
        }
        Some(vals)
    } else {
        None
    };

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    base_dims_common(c, mode, &mut dims, true);
    let mut base = base_sc(c, mode, true);
    if let Some(ref v) = s1_list {
        base.insert("s1".into(), v[0]);
        if v.len() > 1 { dims.push(("s1".into(), v.clone())); }
    }
    if let Some(ref v) = s2_list {
        base.insert("s2".into(), v[0]);
        if v.len() > 1 { dims.push(("s2".into(), v.clone())); }
    }
    if let Some(ref v) = hratio_opt {
        base.insert("hratio".into(), v[0]);
        if v.len() > 1 { dims.push(("hratio".into(), v.clone())); }
    }
    if let Some(ref v) = lnhratio_opt {
        base.insert("lnhratio".into(), v[0]);
        if v.len() > 1 { dims.push(("lnhratio".into(), v.clone())); }
    }
    base.insert("wdprob".into(), wdprob_list[0]);
    if wdprob_list.len() > 1 { dims.push(("wdprob".into(), wdprob_list.clone())); }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let mut res = base_result("", "", "", "logrank");
    res.subtitle = format!("Log-rank test, {} method", if schoenfeld { "Schoenfeld" } else { "Freedman" });
    res.macros.push(("test".into(), if schoenfeld { "Schoenfeld".into() } else { "Freedman".into() }));
    let display_delta = |hr: f64| -> f64 { if effect == "lnhratio" { hr.ln() } else { hr } };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let nratio_in = sc["nratio"];
        let surv_n = if mode != Mode::SampleSize {
            Some(resolve_survival_n(&sc, nratio_in, c.nfractional)?)
        } else {
            None
        };
        let nratio = surv_n.map(|(_, _, _, nr)| nr).unwrap_or(nratio_in);
        let wdprob = sc["wdprob"];
        let s1_in = sc.get("s1").copied();
        let s2_in = sc.get("s2").copied();
        let hratio = if let Some(hr) = sc.get("hratio").copied() {
            hr
        } else if let Some(lh) = sc.get("lnhratio").copied() {
            lh.exp()
        } else if let (Some(s1), Some(s2)) = (s1_in, s2_in) {
            s2.ln() / s1.ln()
        } else {
            0.5
        };
        let pr_e_of = |hr: f64| -> (f64, Option<f64>, Option<f64>) {
            if let Some(ref sp) = simpson {
                let avg = (sp[0].powf(hr) + 4.0 * sp[1].powf(hr) + sp[2].powf(hr)) / 6.0;
                let s1avg = (sp[0] + 4.0 * sp[1] + sp[2]) / 6.0;
                (1.0 - (s1avg + nratio * avg) / (1.0 + nratio), None, None)
            } else if let (Some(s1), Some(s2)) = (s1_in, s2_in) {
                (((1.0 - s1) + nratio * (1.0 - s2)) / (1.0 + nratio), Some(s1), Some(s2))
            } else if let Some(s1) = s1_in {
                let s2 = s1.powf(hr);
                (((1.0 - s1) + nratio * (1.0 - s2)) / (1.0 + nratio), Some(s1), Some(s2))
            } else {
                (1.0, None, None)
            }
        };
        let (pr_e, s1_opt, s2_opt) = pr_e_of(hratio);
        let dir_lower = if c.direction_given { c.direction == "lower" } else { hratio < 1.0 || mode == Mode::EffectSize };
        let dir_u = !dir_lower;
        dir_tracker.record(dir_u);
        let psi = |hr: f64| -> f64 {
            if schoenfeld { (1.0 + nratio) / hr.ln() } else { (nratio * hr + 1.0) / (hr - 1.0) }
        };
        let power_at = |n: f64, hr: f64, pe: f64| -> f64 {
            let e = n * pe * (1.0 - wdprob);
            let z = if (hr - 1.0).abs() < 1e-15 {
                0.0
            } else {
                (e * nratio).max(0.0).sqrt() / psi(hr)
            };
            let zc = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 });
            if c.onesided {
                if dir_u { norm_cdf(z - zc) } else { norm_cdf(-z - zc) }
            } else {
                (norm_cdf(z - zc) + norm_cdf(-z - zc)).clamp(0.0, 1.0)
            }
        };
        let mut row = PssRow::default();
        push_common_row(&mut row, alpha, power_t);
        row.put("delta", display_delta(hratio));
        row.put("hratio", hratio);
        row.put("lnhratio", hratio.ln());
        row.put("Pr_E", pr_e);
        if wdprob > 0.0 { row.put("Pr_w", wdprob); }
        if let Some(s1) = s1_opt { row.put("s1", s1); row.put("s2", s2_opt.unwrap_or(s1)); }
        if c.nratio_given { row.put("nratio", nratio); }
        match mode {
            Mode::SampleSize => {
                if hratio <= 0.0 || (hratio - 1.0).abs() < 1e-12 {
                    return Err("null effect (hratio = 1) is not allowed for sample size computation".into());
                }
                if c.onesided && c.direction_given && ((dir_u && hratio < 1.0) || (!dir_u && hratio > 1.0)) {
                    return Err("effect direction is inconsistent with direction() option".into());
                }
                let zsum = inv_normal(1.0 - alpha / if c.onesided { 1.0 } else { 2.0 }) + inv_normal(power_t);
                let e_frac = if schoenfeld {
                    (zsum * zsum / nratio) * ((nratio + 1.0) / hratio.ln()).powi(2)
                } else {
                    (zsum * zsum / nratio) * ((nratio * hratio + 1.0) / (hratio - 1.0)).powi(2)
                };
                let n_frac = e_frac / (pr_e * (1.0 - wdprob));
                let n1_frac = n_frac / (1.0 + nratio);
                let n2_frac = n_frac * nratio / (1.0 + nratio);
                let e1_frac = e_frac / (1.0 + nratio);
                let e2_frac = e_frac * nratio / (1.0 + nratio);
                let n_disp = if c.nfractional { n_frac } else { n1_frac.ceil() + n2_frac.ceil() };
                let e_disp = if c.nfractional { e_frac } else { e1_frac.ceil() + e2_frac.ceil() };
                res.title = "Estimated sample sizes for two-sample comparison of survivor functions".into();
                res.result_heading = "Estimated sample sizes:".into();
                row.put("N", n_disp);
                row.put("E", e_disp);
                row.put("N1", if c.nfractional { n1_frac } else { n1_frac.ceil() });
                row.put("N2", if c.nfractional { n2_frac } else { n2_frac.ceil() });
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), display_delta(hratio)),
                    ("hratio".into(), hratio),
                ];
                if c.nratio_given { row.study.push(("N2/N1".into(), nratio)); }
                if let Some(s1) = s1_opt { row.study.push(("s1".into(), s1)); row.study.push(("s2".into(), s2_opt.unwrap_or(s1))); }
                row.study.push(("Pr_E".into(), pr_e));
                if wdprob > 0.0 { row.study.push(("Pr_w".into(), wdprob)); }
                row.result = vec![
                    ("E".into(), e_disp),
                    ("N".into(), n_disp),
                    ("N1".into(), if c.nfractional { n1_frac } else { n1_frac.ceil() }),
                    ("N2".into(), if c.nfractional { n2_frac } else { n2_frac.ceil() }),
                ];
                row.r_scalars = vec![
                    ("N".into(), n_disp), ("N1".into(), n1_frac.ceil()), ("N2".into(), n2_frac.ceil()),
                    ("E".into(), e_disp), ("hratio".into(), hratio), ("lnhratio".into(), hratio.ln()),
                ];
            }
            Mode::Power => {
                let (n, n1_v, n2_v, _) = surv_n.ok_or("n() or n1() or n2() required")?;
                let e_raw = n * pr_e * (1.0 - wdprob);
                let e_disp = if c.nfractional { e_raw } else { (e_raw / (1.0 + nratio)).ceil() + (e_raw * nratio / (1.0 + nratio)).ceil() };
                let pw = power_at(n, hratio, pr_e);
                res.title = "Estimated power for two-sample comparison of survivor functions".into();
                res.result_heading = "Estimated power:".into();
                row.put("N", n);
                row.put("N1", n1_v);
                row.put("N2", n2_v);
                row.put("E", e_disp);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("N".into(), n), ("delta".into(), display_delta(hratio)),
                    ("hratio".into(), hratio),
                ];
                if c.nratio_given { row.study.push(("N2/N1".into(), nratio)); }
                if let Some(s1) = s1_opt { row.study.push(("s1".into(), s1)); row.study.push(("s2".into(), s2_opt.unwrap_or(s1))); }
                row.study.push(("Pr_E".into(), pr_e));
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("N".into(), n), ("N1".into(), n1_v), ("N2".into(), n2_v), ("E".into(), e_disp), ("hratio".into(), hratio)];
            }
            Mode::EffectSize => {
                res.title = "Estimated effect size for two-sample comparison of survivor functions".into();
                res.result_heading = "Estimated effect size:".into();
                let (n, n1_v, n2_v, _) = surv_n.ok_or("n() or n1() or n2() required")?;
                let f = |loghr: f64| -> f64 {
                    let hr = loghr.exp();
                    let (pe, _, _) = pr_e_of(hr);
                    power_at(n, hr, pe) - power_t
                };
                let mut lo = if dir_lower { -8.0 } else { 1e-6 };
                let mut hi = if dir_lower { -1e-6 } else { 8.0 };
                if f(lo) * f(hi) > 0.0 {
                    lo = if dir_lower { -4.0 } else { 1e-4 };
                    hi = if dir_lower { -1e-4 } else { 4.0 };
                }
                let oh = solve_root_with(f, lo, hi, c.solver_opts())?.exp();
                let (pe_out, _, _) = pr_e_of(oh);
                row.put("N", n);
                row.put("N1", n1_v);
                row.put("N2", n2_v);
                row.put("E", ((n * pe_out * (1.0 - wdprob)) / (1.0 + nratio)).ceil() + ((n * pe_out * (1.0 - wdprob)) * nratio / (1.0 + nratio)).ceil());
                row.put("hratio", oh);
                row.put("lnhratio", oh.ln());
                row.put("delta", display_delta(oh));
                row.put("Pr_E", pe_out);
                row.study = vec![("alpha".into(), alpha), ("power".into(), power_t), ("N".into(), n)];
                if c.nratio_given { row.study.push(("N2/N1".into(), nratio)); }
                if let Some(s1) = s1_opt { row.study.push(("s1".into(), s1)); }
                row.result = vec![("delta".into(), display_delta(oh)), ("hratio".into(), oh)];
                row.r_scalars = vec![("hratio".into(), oh), ("delta".into(), display_delta(oh)), ("N".into(), n), ("Pr_E".into(), pe_out)];
            }
        }
        res.rows.push(row);
    }
    if schoenfeld {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: ln(HR) = 0 versus Ha: ln(HR) != 0",
            "H0: ln(HR) = 0 versus Ha: ln(HR) > 0",
            "H0: ln(HR) = 0 versus Ha: ln(HR) < 0",
        );
    } else {
        dir_tracker.apply(
            &mut res,
            c,
            "H0: HR = 1 versus Ha: HR != 1",
            "H0: HR = 1 versus Ha: HR > 1",
            "H0: HR = 1 versus Ha: HR < 1",
        );
    }
    finish(&mut res, c, &["alpha", "power", "N", "N1", "N2", "E", "delta", "Pr_E"]);
    Ok(res)
}

// ---------------------------------------------------------------------------
// ciwidth onemean / twomeans / pairedmeans / onevariance
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq)]
enum CiMode { Sample, Width, Prob }

fn ci_solve_dec<F: Fn(f64) -> f64>(
    f: F,
    w: f64,
    lo: f64,
    s: SolverOpts,
) -> Result<f64, String> {
    let mut hi = (lo * 2.0).max(2.0);
    let mut guard = 0;
    while f(hi) > w && guard < 200 {
        hi *= 2.0;
        guard += 1;
    }
    if f(lo) <= w {
        return Ok(lo);
    }
    solve_root_with(|n| f(n) - w, lo, hi, s)
}

pub fn eval_ciwidth(sub: &str, args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let alpha_given = opts.iter().any(|o| crate::pss::parse::opt_matches(&o.name, "alpha", 1));
    let level_given = opts.iter().any(|o| crate::pss::parse::opt_matches(&o.name, "level", 3));
    if alpha_given && level_given {
        return Err("options level() and alpha() may not be combined".into());
    }
    let level_list = match opt_f64_list_spec(opts, &[("level", 3)])? {
        Some(v) => v,
        None => vec![95.0],
    };
    let alpha_list = if alpha_given {
        opt_f64_list_spec(opts, &[("alpha", 1)])?.unwrap_or_else(|| vec![0.05])
    } else {
        level_list.iter().map(|l| 1.0 - l / 100.0).collect()
    };
    let level_out: Vec<f64> = if alpha_given {
        alpha_list.iter().map(|a| 100.0 * (1.0 - a)).collect()
    } else {
        level_list.clone()
    };
    let prob_list = opt_f64_list(opts, &["probwidth"])?.unwrap_or_else(|| vec![0.9]);
    let width_list = opt_f64_list(opts, &["width"])?;
    let knownsd = opts.iter().any(|o| {
        crate::pss::parse::opt_matches(&o.name, "knownsd", 5)
            || crate::pss::parse::opt_matches(&o.name, "knownsds", 6)
    });
    let knownsds = knownsd;
    let lower = opts.iter().any(|o| crate::pss::parse::opt_matches(&o.name, "lower", 3));
    let upper = opts.iter().any(|o| crate::pss::parse::opt_matches(&o.name, "upper", 3));
    if lower && upper {
        return Err("options lower and upper may not be combined".into());
    }
    let onesided = lower || upper || opts.iter().any(|o| crate::pss::parse::opt_matches(&o.name, "onesided", 3));
    let side = if lower { "lower" } else if upper { "upper" } else { "two-sided" };
    let two = !onesided;
    let kcrit = if two { 2.0 } else { 1.0 };
    let fpc_list = opt_f64_list(opts, &["fpc"])?;
    let n_present = c.n.is_some() || c.n1.is_some() || c.n2.is_some();
    let mode = if c.compute.is_some() {
        CiMode::Sample
    } else if n_present {
        if width_list.is_some() { CiMode::Prob } else { CiMode::Width }
    } else {
        CiMode::Sample
    };
    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    let mut base: HashMap<String, f64> = HashMap::new();
    let add_dim = |dims: &mut Vec<(String, Vec<f64>)>, base: &mut HashMap<String, f64>, key: &str, vals: &[f64]| {
        if vals.len() > 1 {
            dims.push((key.to_string(), vals.to_vec()));
        }
        if let Some(v) = vals.first() {
            base.insert(key.to_string(), *v);
        }
    };
    if alpha_given {
        add_dim(&mut dims, &mut base, "alpha", &alpha_list);
    } else {
        add_dim(&mut dims, &mut base, "level", &level_out);
    }
    add_dim(&mut dims, &mut base, "Pr_width", &prob_list);
    if let Some(ref v) = width_list { add_dim(&mut dims, &mut base, "width", v); }
    if let Some(ref v) = fpc_list { add_dim(&mut dims, &mut base, "fpc", v); }
    if let Some(ref v) = c.n { add_dim(&mut dims, &mut base, "N", v); }
    if let Some(ref v) = c.n1 { add_dim(&mut dims, &mut base, "N1", v); }
    if let Some(ref v) = c.n2 { add_dim(&mut dims, &mut base, "N2", v); }
    if c.nratio.len() > 1 || c.nratio_given { add_dim(&mut dims, &mut base, "nratio", &c.nratio); }

    let sd_opt = if sub == "onevariance" {
        vec![1.0]
    } else {
        opt_f64_list(opts, &["sd"])?.unwrap_or_else(|| vec![1.0])
    };
    let sd1_opt = opt_f64_list(opts, &["sd1"])?;
    let sd2_opt = opt_f64_list(opts, &["sd2"])?;
    let sddiff_opt = opt_f64_list(opts, &["sddiff"])?;
    let corr_opt = opt_f64_list(opts, &["corr"])?;
    let is_sd_scale = sub == "onevariance" && opts.iter().any(|o| o.name == "sd" && o.inner.is_none());
    let mut pos_vals: Vec<f64> = Vec::new();
    if sub == "onevariance" && !args.trim().is_empty() {
        pos_vals = parse_nice(args.trim())?;
    }
    if sub == "onemean" || sub == "pairedmeans" {
        add_dim(&mut dims, &mut base, "sd", &sd_opt);
        if let Some(ref v) = sd1_opt { add_dim(&mut dims, &mut base, "sd1", v); }
        if let Some(ref v) = sd2_opt { add_dim(&mut dims, &mut base, "sd2", v); }
        if let Some(ref v) = sddiff_opt { add_dim(&mut dims, &mut base, "sd_d", v); }
        if let Some(ref v) = corr_opt { add_dim(&mut dims, &mut base, "corr", v); }
    } else if sub == "onevariance" {
        if pos_vals.is_empty() { pos_vals = vec![1.0]; }
        add_dim(&mut dims, &mut base, "val", &pos_vals);
    } else if sub == "twomeans" {
        add_dim(&mut dims, &mut base, "sd", &sd_opt);
        if let Some(ref v) = sd1_opt { add_dim(&mut dims, &mut base, "sd1", v); }
        if let Some(ref v) = sd2_opt { add_dim(&mut dims, &mut base, "sd2", v); }
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);

    let ci_kind = match sub {
        "onemean" => "one-mean CI",
        "onevariance" => if is_sd_scale { "one-standard-deviation CI" } else { "one-variance CI" },
        "pairedmeans" => "paired-means-difference CI",
        _ => "two-means-difference CI",
    };
    let use_common_sd = sub == "pairedmeans" && sddiff_opt.is_none() && corr_opt.is_some() && sd1_opt.is_none() && sd2_opt.is_none();
    let subtitle = match sub {
        "onevariance" => format!("Chi-squared {side} CI"),
        "twomeans" => {
            if knownsds { format!("Normal {side} CI") }
            else { format!("Student's t {side} CI assuming sd1 = sd2 = sd") }
        }
        "pairedmeans" => {
            let base_s = if knownsd { format!("Normal {side} CI") } else { format!("Student's t {side} CI") };
            if use_common_sd { format!("{base_s} assuming sd1 = sd2 = sd") } else { base_s }
        }
        _ => if knownsd { format!("Normal {side} CI") } else { format!("Student's t {side} CI") },
    };
    let title = match mode {
        CiMode::Sample => if sub == "twomeans" {
            format!("Estimated sample sizes for a {ci_kind}")
        } else {
            format!("Estimated sample size for a {ci_kind}")
        },
        CiMode::Width => format!("Estimated width for a {ci_kind}"),
        CiMode::Prob => format!("Estimated probability of width for a {ci_kind}"),
    };
    let result_heading = match mode {
        CiMode::Sample => if sub == "twomeans" { "Estimated sample sizes:" } else { "Estimated sample size:" },
        CiMode::Width => "Estimated width:",
        CiMode::Prob => "Estimated probability of width:",
    };
    let mut res = base_result("", &subtitle, "", sub);
    res.title = title;
    res.result_heading = result_heading.to_string();
    res.typ = "ci".into();
    res.is_ciwidth = true;
    res.onesided = onesided;

    for sc in scenarios {
        let (level, alpha) = if alpha_given {
            let a = sc.get("alpha").copied().unwrap_or(0.05);
            (100.0 * (1.0 - a), a)
        } else {
            let l = sc.get("level").copied().unwrap_or(95.0);
            (l, 1.0 - l / 100.0)
        };
        let prob = sc.get("Pr_width").copied().unwrap_or(0.9);
        let target_w = sc.get("width").copied();
        let fpc = sc.get("fpc").copied();
        let mut row = PssRow::default();
        row.put("level", level);
        row.put("alpha", alpha);
        row.put("Pr_width", prob);
        row.put("onesided", if onesided { 1.0 } else { 0.0 });
        row.put("nfractional", if c.nfractional { 1.0 } else { 0.0 });
        if let Some(fv) = fpc { row.put("fpc", fv); }
        let fpc_factor = |n: f64| -> f64 {
            match fpc {
                None => 1.0,
                Some(v) if v > 1.0 => (1.0 - n / v).max(1e-12).sqrt(),
                Some(v) if v > 0.0 => (1.0 - v).max(1e-12).sqrt(),
                _ => 1.0,
            }
        };
        let mut study: Vec<(String, f64)> = vec![
            ("level".into(), level),
            ("Pr_width".into(), prob),
        ];
        if knownsd || knownsds {
            study.retain(|(k, _)| k != "Pr_width");
        }
        let mut result: Vec<(String, f64)> = Vec::new();

        if sub == "onemean" || sub == "pairedmeans" {
            let sigma = if sub == "onemean" {
                sc.get("sd").copied().unwrap_or(1.0)
            } else if let Some(v) = sddiff_opt.as_ref() {
                sc.get("sd_d").copied().unwrap_or(v[0])
            } else if let (Some(s1), Some(s2)) = (sd1_opt.as_ref(), sd2_opt.as_ref()) {
                let s1v = sc.get("sd1").copied().unwrap_or(s1[0]);
                let s2v = sc.get("sd2").copied().unwrap_or(s2[0]);
                let r = sc.get("corr").copied().or(corr_opt.as_ref().map(|v| v[0])).unwrap_or(0.0);
                (s1v * s1v + s2v * s2v - 2.0 * r * s1v * s2v).max(0.0).sqrt()
            } else {
                let sv = sc.get("sd").copied().unwrap_or(1.0);
                let r = sc.get("corr").copied().unwrap_or(0.0);
                (2.0 * sv * sv * (1.0 - r)).max(0.0).sqrt()
            };
            row.put("sd", sigma);
            if sub == "pairedmeans" {
                row.put("sd_d", sigma);
                if sddiff_opt.is_some() { study.push(("sd_d".into(), sigma)); }
            } else {
                study.push(("sd".into(), sigma));
            }
            if sub == "pairedmeans" {
                if let Some(v) = sd1_opt.as_ref() {
                    let s1v = sc.get("sd1").copied().unwrap_or(v[0]);
                    let s2v = sc.get("sd2").copied().unwrap_or(sd2_opt.as_ref().map(|x| x[0]).unwrap_or(s1v));
                    let r = sc.get("corr").copied().unwrap_or(0.0);
                    row.put("sd1", s1v); row.put("sd2", s2v); row.put("corr", r);
                } else if corr_opt.is_some() {
                    let sv = sc.get("sd").copied().unwrap_or(1.0);
                    let r = sc.get("corr").copied().unwrap_or(0.0);
                    row.put("sd", sv); row.put("corr", r);
                }
            }
            let z = inv_normal(1.0 - alpha / if two { 2.0 } else { 1.0 });
            let width_at = |n: f64, pr: f64| -> f64 {
                if knownsd {
                    kcrit * z * sigma * fpc_factor(n) / n.sqrt()
                } else {
                    let df = n - 1.0;
                    if df <= 0.0 { return f64::INFINITY; }
                    let t = t_inv(1.0 - alpha / if two { 2.0 } else { 1.0 }, df);
                    kcrit * t * sigma * fpc_factor(n) * (chi2_inv(pr, df) / (n * df)).sqrt()
                }
            };
            let prob_at = |n: f64, w: f64| -> f64 {
                let df = n - 1.0;
                if knownsd || df <= 0.0 { return f64::NAN; }
                let t = t_inv(1.0 - alpha / if two { 2.0 } else { 1.0 }, df);
                let s_eff = sigma * fpc_factor(n);
                let arg = n * df * w * w / (kcrit * kcrit * s_eff * s_eff * t * t);
                chi2_cdf(arg, df)
            };
            match mode {
                CiMode::Sample => {
                    let w = target_w.ok_or("width() required")?;
                    let n_root = if knownsd && fpc.is_none() {
                        let zz = kcrit * z * sigma / w;
                        zz * zz
                    } else {
                        let f = |n: f64| width_at(n, prob);
                        ci_solve_dec(f, w, 2.0001, c.solver_opts())?
                    };
                    let n = if c.nfractional { n_root } else { n_root.ceil() };
                    let n_actual = if c.nfractional { n_root } else { n_root.ceil() };
                    let w_actual = width_at(n_actual.max(2.0), prob);
                    let pr_actual = if knownsd { f64::NAN } else { prob_at(n_actual.max(2.0), w_actual) };
                    row.put("N", n);
                    row.put("width", w);
                    row.put("width_a", w_actual);
                    if !knownsd { row.put("Pr_width_a", pr_actual); }
                    study.push(("width".into(), w));
                    result.push(("N".into(), n));
                    row.r_scalars = vec![
                        ("N".into(), n), ("Pr_width".into(), prob),
                        ("width".into(), w), ("sd".into(), sigma),
                        ("level".into(), level), ("alpha".into(), alpha),
                        ("knownsd".into(), if knownsd { 1.0 } else { 0.0 }),
                    ];
                    if !knownsd { row.r_scalars.push(("Pr_width_a".into(), pr_actual)); }
                    row.r_scalars.push(("width_a".into(), w_actual));
                }
                CiMode::Width => {
                    let n = sc.get("N").copied().ok_or("n() required")?;
                    let w = width_at(n, prob);
                    row.put("N", n);
                    row.put("width", w);
                    row.put("width_a", w);
                    study.insert(1, ("N".into(), n));
                    result.push(("width".into(), w));
                    row.r_scalars = vec![
                        ("N".into(), n), ("Pr_width".into(), prob), ("width".into(), w),
                        ("sd".into(), sigma), ("level".into(), level), ("alpha".into(), alpha),
                        ("knownsd".into(), if knownsd { 1.0 } else { 0.0 }),
                    ];
                }
                CiMode::Prob => {
                    let n = sc.get("N").copied().ok_or("n() required")?;
                    let w = target_w.ok_or("width() required")?;
                    let pr = prob_at(n, w);
                    row.put("N", n);
                    row.put("width", w);
                    row.put("Pr_width", pr);
                    study.insert(1, ("N".into(), n));
                    study.push(("width".into(), w));
                    result.push(("Pr_width".into(), pr));
                    row.r_scalars = vec![
                        ("N".into(), n), ("Pr_width".into(), pr), ("width".into(), w),
                        ("sd".into(), sigma), ("level".into(), level), ("alpha".into(), alpha),
                        ("knownsd".into(), if knownsd { 1.0 } else { 0.0 }),
                    ];
                }
            }
            if sub == "pairedmeans" {
                if let Some(v) = sd1_opt.as_ref() {
                    if sddiff_opt.is_some() || corr_opt.is_some() {
                        study.push(("sd1".into(), row.val("sd1").unwrap_or(v[0])));
                        study.push(("sd2".into(), row.val("sd2").unwrap_or(sd2_opt.as_ref().map(|x| x[0]).unwrap_or(v[0]))));
                        study.push(("corr".into(), row.val("corr").unwrap_or(0.0)));
                    }
                } else if corr_opt.is_some() {
                    if use_common_sd {
                        study.push(("sd".into(), row.val("sd").unwrap_or(1.0)));
                    }
                    study.push(("corr".into(), row.val("corr").unwrap_or(0.0)));
                }
            }
            if let Some(fv) = fpc { study.push(("fpc".into(), fv)); }
            row.study = study;
            row.result = result;
            res.rows.push(row);
            continue;
        }

        if sub == "onevariance" {
            let val = sc.get("val").copied().unwrap_or(1.0);
            let v_internal = if is_sd_scale { val * val } else { val };
            let v_out = v_internal;
            let s_out = v_internal.sqrt();
            row.put("v", v_out);
            row.put("s", s_out);
            study.push(((if is_sd_scale { "s" } else { "v" }).into(), val));
            let width_at = |n: f64, pr: f64| -> f64 {
                let df = n - 1.0;
                if df <= 1.0 { return f64::INFINITY; }
                let qp = chi2_inv(pr, df);
                if is_sd_scale {
                    let (ql, qh) = if two {
                        (chi2_inv(alpha / 2.0, df), chi2_inv(1.0 - alpha / 2.0, df))
                    } else if lower {
                        (chi2_inv(1.0 - alpha, df), 1.0)
                    } else {
                        (chi2_inv(alpha, df), 1.0)
                    };
                    let fac = if two {
                        1.0 / ql.sqrt() - 1.0 / qh.sqrt()
                    } else if lower {
                        1.0 - (df / ql).sqrt()
                    } else {
                        (df / ql).sqrt() - 1.0
                    };
                    (v_internal * qp).sqrt() * fac.abs().max(1e-12)
                } else {
                    let fac = if two {
                        let ql = chi2_inv(alpha / 2.0, df);
                        let qh = chi2_inv(1.0 - alpha / 2.0, df);
                        1.0 / ql - 1.0 / qh
                    } else if lower {
                        let qcrit = chi2_inv(1.0 - alpha, df);
                        1.0 / df - 1.0 / qcrit
                    } else {
                        let qcrit = chi2_inv(alpha, df);
                        1.0 / qcrit - 1.0 / df
                    };
                    v_internal * qp * fac.abs().max(1e-12)
                }
            };
            let prob_at = |n: f64, w: f64| -> f64 {
                let df = n - 1.0;
                if df <= 1.0 { return f64::NAN; }
                if is_sd_scale {
                    let (ql, qh) = if two {
                        (chi2_inv(alpha / 2.0, df), chi2_inv(1.0 - alpha / 2.0, df))
                    } else if lower {
                        (chi2_inv(1.0 - alpha, df), 1.0)
                    } else {
                        (chi2_inv(alpha, df), 1.0)
                    };
                    let fac = if two {
                        1.0 / ql.sqrt() - 1.0 / qh.sqrt()
                    } else if lower {
                        1.0 - (df / ql).sqrt()
                    } else {
                        (df / ql).sqrt() - 1.0
                    };
                    let qp = (w / (v_internal.sqrt() * fac.abs().max(1e-12))).powi(2);
                    chi2_cdf(qp, df)
                } else {
                    let fac = if two {
                        let ql = chi2_inv(alpha / 2.0, df);
                        let qh = chi2_inv(1.0 - alpha / 2.0, df);
                        1.0 / ql - 1.0 / qh
                    } else if lower {
                        let qcrit = chi2_inv(1.0 - alpha, df);
                        1.0 / df - 1.0 / qcrit
                    } else {
                        let qcrit = chi2_inv(alpha, df);
                        1.0 / qcrit - 1.0 / df
                    };
                    let qp = w / (v_internal * fac.abs().max(1e-12));
                    chi2_cdf(qp, df)
                }
            };
            match mode {
                CiMode::Sample => {
                    let w = target_w.ok_or("width() required")?;
                    let n_root = ci_solve_dec(|n| width_at(n, prob), w, 2.0001, c.solver_opts())?;
                    let n = if c.nfractional { n_root } else { n_root.ceil() };
                    let w_actual = width_at(n.max(2.0), prob);
                    let pr_actual = prob_at(n.max(2.0), w_actual);
                    row.put("N", n); row.put("width", w); row.put("width_a", w_actual);
                    row.put("Pr_width_a", pr_actual);
                    study.push(("width".into(), w));
                    result.push(("N".into(), n));
                    row.r_scalars = vec![
                        ("N".into(), n), ("Pr_width".into(), prob), ("Pr_width_a".into(), pr_actual),
                        ("width".into(), w), ("width_a".into(), w_actual), ("v".into(), v_out), ("s".into(), s_out),
                        ("level".into(), level), ("alpha".into(), alpha),
                    ];
                }
                CiMode::Width => {
                    let n = sc.get("N").copied().ok_or("n() required")?;
                    let w = width_at(n, prob);
                    row.put("N", n); row.put("width", w); row.put("width_a", w);
                    study.insert(1, ("N".into(), n));
                    study.push(("width".into(), w));
                    result.push(("width".into(), w));
                    row.r_scalars = vec![
                        ("N".into(), n), ("Pr_width".into(), prob), ("width".into(), w),
                        ("v".into(), v_out), ("s".into(), s_out), ("level".into(), level), ("alpha".into(), alpha),
                    ];
                }
                CiMode::Prob => {
                    let n = sc.get("N").copied().ok_or("n() required")?;
                    let w = target_w.ok_or("width() required")?;
                    let pr = prob_at(n, w);
                    row.put("N", n); row.put("width", w); row.put("Pr_width", pr);
                    study.insert(1, ("N".into(), n));
                    study.push(("width".into(), w));
                    result.push(("Pr_width".into(), pr));
                    row.r_scalars = vec![
                        ("N".into(), n), ("Pr_width".into(), pr), ("width".into(), w),
                        ("v".into(), v_out), ("s".into(), s_out), ("level".into(), level), ("alpha".into(), alpha),
                    ];
                }
            }
            row.study = study;
            row.result = result;
            res.rows.push(row);
            continue;
        }

        // ciwidth twomeans
        let sd = sc.get("sd").copied().unwrap_or(1.0);
        let sd1 = sc.get("sd1").copied().unwrap_or(sd);
        let sd2 = sc.get("sd2").copied().unwrap_or(sd);
        let ratio = sc.get("nratio").copied().unwrap_or(1.0).max(1e-12);
        row.put("sd", sd);
        if sd1 != sd || knownsds {
            row.put("sd1", sd1); row.put("sd2", sd2);
        }
        if c.nratio_given || ratio != 1.0 { row.put("nratio", ratio); }
        let z = inv_normal(1.0 - alpha / if two { 2.0 } else { 1.0 });
        let width_at = |n1: f64, n2: f64, pr: f64| -> f64 {
            if knownsds {
                kcrit * z * (sd1 * sd1 / n1 + sd2 * sd2 / n2).sqrt()
            } else {
                let nu = n1 + n2 - 2.0;
                if nu <= 0.0 { return f64::INFINITY; }
                let t = t_inv(1.0 - alpha / if two { 2.0 } else { 1.0 }, nu);
                kcrit * t * sd * (chi2_inv(pr, nu) / nu * (1.0 / n1 + 1.0 / n2)).sqrt()
            }
        };
        let prob_at = |n1: f64, n2: f64, w: f64| -> f64 {
            let nu = n1 + n2 - 2.0;
            if knownsds || nu <= 0.0 { return f64::NAN; }
            let t = t_inv(1.0 - alpha / if two { 2.0 } else { 1.0 }, nu);
            let arg = nu * w * w / (kcrit * kcrit * t * t * sd * sd * (1.0 / n1 + 1.0 / n2));
            chi2_cdf(arg, nu)
        };
        match mode {
            CiMode::Sample => {
                let w = target_w.ok_or("width() required")?;
                let compute = c.compute.as_deref();
                let (n1, n2) = if compute == Some("n2") {
                    let n1g = sc.get("N1").copied().ok_or("n1() required")?;
                    let n2_root = if knownsds {
                        let cw = w / (kcrit * z);
                        let denom = cw * cw - sd1 * sd1 / n1g;
                        if denom <= 0.0 { return Err("sample size not feasible".into()); }
                        sd2 * sd2 / denom
                    } else {
                        ci_solve_dec(|n2| width_at(n1g, n2, prob), w, 2.0001, c.solver_opts())?
                    };
                    let n2 = if c.nfractional { n2_root } else { n2_root.ceil() };
                    (n1g, n2)
                } else if compute == Some("n1") {
                    let n2g = sc.get("N2").copied().ok_or("n2() required")?;
                    let n1_root = if knownsds {
                        let cw = w / (kcrit * z);
                        let denom = cw * cw - sd2 * sd2 / n2g;
                        if denom <= 0.0 { return Err("sample size not feasible".into()); }
                        sd1 * sd1 / denom
                    } else {
                        ci_solve_dec(|n1| width_at(n1, n2g, prob), w, 2.0001, c.solver_opts())?
                    };
                    let n1 = if c.nfractional { n1_root } else { n1_root.ceil() };
                    (n1, n2g)
                } else if let Some(n1g) = sc.get("N1").copied() {
                    // n1 given: solve n2
                    let n2_root = if knownsds {
                        let cw = w / (kcrit * z);
                        let denom = cw * cw - sd1 * sd1 / n1g;
                        if denom <= 0.0 { return Err("sample size not feasible".into()); }
                        sd2 * sd2 / denom
                    } else {
                        ci_solve_dec(|n2| width_at(n1g, n2, prob), w, 2.0001, c.solver_opts())?
                    };
                    let n2 = if c.nfractional { n2_root } else { n2_root.ceil() };
                    (n1g, n2)
                } else if let Some(n2g) = sc.get("N2").copied() {
                    let n1_root = if knownsds {
                        let cw = w / (kcrit * z);
                        let denom = cw * cw - sd2 * sd2 / n2g;
                        if denom <= 0.0 { return Err("sample size not feasible".into()); }
                        sd1 * sd1 / denom
                    } else {
                        ci_solve_dec(|n1| width_at(n1, n2g, prob), w, 2.0001, c.solver_opts())?
                    };
                    let n1 = if c.nfractional { n1_root } else { n1_root.ceil() };
                    (n1, n2g)
                } else {
                    let n1_root = if knownsds {
                        let cw = w / (kcrit * z);
                        (sd1 * sd1 + sd2 * sd2 / ratio) / (cw * cw)
                    } else {
                        let f = |n1: f64| width_at(n1, ratio * n1, prob);
                        ci_solve_dec(f, w, 2.0001, c.solver_opts())?
                    };
                    let n1 = if c.nfractional { n1_root } else { n1_root.ceil() };
                    let n2_raw = ratio * n1;
                    let n2 = if c.nfractional { n2_raw } else { n2_raw.ceil() };
                    (n1, n2)
                };
                let n_total = n1 + n2;
                let w_actual = width_at(n1, n2, prob);
                let pr_actual = if knownsds { f64::NAN } else { prob_at(n1, n2, w_actual) };
                row.put("N", n_total);
                row.put("N1", n1);
                row.put("N2", n2);
                row.put("N_per_group", n1);
                row.put("width", w);
                row.put("width_a", w_actual);
                if !knownsds { row.put("Pr_width_a", pr_actual); }
                row.put("nratio", if ratio != 1.0 { ratio } else { n2 / n1 });
                study = vec![("level".into(), level), ("Pr_width".into(), prob), ("width".into(), w), ("sd".into(), sd)];
                if knownsds {
                    study.retain(|(k, _)| k != "sd" && k != "Pr_width");
                    study.push(("sd1".into(), sd1));
                    study.push(("sd2".into(), sd2));
                } else if ratio != 1.0 {
                    study.push(("N2/N1".into(), ratio));
                }
                if compute == Some("n2") {
                    study.push(("N1".into(), n1));
                    result = vec![("N".into(), n_total), ("N2".into(), n2)];
                } else if compute == Some("n1") {
                    study.push(("N2".into(), n2));
                    result = vec![("N".into(), n_total), ("N1".into(), n1)];
                } else if (ratio != 1.0 && c.nratio_given) || (sc.contains_key("N1") && sc.contains_key("N2")) {
                    result = vec![("N".into(), n_total), ("N1".into(), n1), ("N2".into(), n2)];
                } else {
                    result = vec![("N".into(), n_total), ("N per group".into(), n1)];
                }
                row.r_scalars = vec![
                    ("N".into(), n_total), ("N1".into(), n1), ("N2".into(), n2),
                    ("Pr_width".into(), prob), ("width".into(), w), ("sd".into(), sd),
                    ("level".into(), level), ("alpha".into(), alpha),
                ];
                if knownsds { row.r_scalars.push(("knownsds".into(), 1.0)); }
                if !knownsds { row.r_scalars.push(("Pr_width_a".into(), pr_actual)); }
                row.r_scalars.push(("width_a".into(), w_actual));
            }
            CiMode::Width | CiMode::Prob => {
                let n_total_in = sc.get("N").copied().ok_or("n() required")?;
                let (n_total, n1, n2) = if let (Some(a), Some(b)) = (sc.get("N1"), sc.get("N2")) {
                    (*a + *b, *a, *b)
                } else if let Some(a) = sc.get("N1").copied() {
                    let b = if c.nfractional { ratio * a } else { (ratio * a).floor() };
                    (a + b, a, b)
                } else if let Some(b) = sc.get("N2").copied() {
                    let a = if c.nfractional { b / ratio } else { (b / ratio).floor() };
                    (a + b, a, b)
                } else if c.nfractional {
                    let n1 = n_total_in / (1.0 + ratio);
                    (n_total_in, n1, n_total_in - n1)
                } else {
                    let n1 = (n_total_in / (1.0 + ratio)).floor();
                    let n2 = (ratio * n1).floor();
                    (n1 + n2, n1, n2)
                };
                row.put("N", n_total_in); row.put("N1", n1); row.put("N2", n2);
                row.put("N_per_group", n1);
                let actual_rounded = (n_total - n_total_in).abs() > 1e-9 || (n1 + n2 - n_total_in).abs() > 1e-9;
                if actual_rounded {
                    row.actual.push(("N".into(), n_total));
                    if ratio == 1.0 && !sc.contains_key("N1") && !sc.contains_key("N2") {
                        row.actual.push(("N per group".into(), n1));
                    } else {
                        row.actual.push(("N1".into(), n1));
                        row.actual.push(("N2".into(), n2));
                    }
                }
                study = vec![("level".into(), level)];
                study.push(("N".into(), n_total_in));
                if ratio == 1.0 && !sc.contains_key("N1") && !sc.contains_key("N2") {
                    if c.nfractional || (n_total_in / 2.0 - (n_total_in / 2.0).round()).abs() < 1e-9 {
                        study.push(("N per group".into(), n_total_in / 2.0));
                    }
                } else {
                    study.push(("N1".into(), n1));
                    study.push(("N2".into(), n2));
                }
                if mode == CiMode::Width {
                    let w = width_at(n1, n2, prob);
                    row.put("width", w); row.put("width_a", w);
                    study.push(("Pr_width".into(), prob));
                    study.push(("sd".into(), sd));
                    result = vec![("width".into(), w)];
                    row.r_scalars = vec![
                        ("N".into(), n_total), ("N1".into(), n1), ("N2".into(), n2),
                        ("Pr_width".into(), prob), ("width".into(), w), ("sd".into(), sd),
                        ("level".into(), level), ("alpha".into(), alpha),
                    ];
                } else {
                    let w = target_w.ok_or("width() required")?;
                    let pr = prob_at(n1, n2, w);
                    row.put("width", w); row.put("Pr_width", pr);
                    study.push(("width".into(), w));
                    study.push(("sd".into(), sd));
                    result = vec![("Pr_width".into(), pr)];
                    row.r_scalars = vec![
                        ("N".into(), n_total), ("N1".into(), n1), ("N2".into(), n2),
                        ("Pr_width".into(), pr), ("width".into(), w), ("sd".into(), sd),
                        ("level".into(), level), ("alpha".into(), alpha),
                    ];
                }
                if knownsds {
                    row.r_scalars.push(("knownsds".into(), 1.0));
                }
            }
        }
        row.study = study;
        row.result = result;
        res.rows.push(row);
    }
    let cols: Vec<&str> = match sub {
        "onevariance" => if is_sd_scale {
            vec!["level", "N", "Pr_width", "width", "s"]
        } else {
            vec!["level", "N", "Pr_width", "width", "v"]
        },
        "pairedmeans" => {
            let mut v = vec!["level", "N", "Pr_width", "width", "sd_d"];
            if sd_opt != vec![1.0] && (corr_opt.is_some() || sddiff_opt.is_none()) { v.push("sd"); }
            if sd1_opt.is_some() { v.push("sd1"); v.push("sd2"); }
            if corr_opt.is_some() { v.push("corr"); }
            if fpc_list.is_some() { v.push("fpc"); }
            v
        }
        "twomeans" => {
            let mut v = vec!["level", "N", "N1", "N2", "Pr_width", "width", "sd"];
            if fpc_list.is_some() { v.push("fpc"); }
            v
        }
        _ => {
            let mut v = vec!["level", "N", "Pr_width", "width", "sd"];
            if fpc_list.is_some() { v.push("fpc"); }
            v
        }
    };
    c.apply_common(&mut res);
    res.typ = "ci".into();
    res.onesided = onesided;
    res.default_columns = cols.iter().map(|s| s.to_string()).collect();
    res.supports_graph = true;
    res.macros.push(("type".into(), "ci".into()));
    res.macros.push(("method".into(), sub.to_string()));
    if onesided {
        res.macros.push(("onesidedci".into(), side.to_string()));
    }
    Ok(res)
}

// ---------------------------------------------------------------------------
// Cluster randomized design methods (twomeans, twoproportions)
// ---------------------------------------------------------------------------

fn deff(m: f64, rho: f64, cv: f64) -> f64 {
    let de = 1.0 + rho * (m - 1.0);
    if cv == 0.0 {
        de
    } else {
        let lam = rho * m / (rho * m + 1.0 - rho);
        let re = (1.0 - lam * (1.0 - lam) * cv * cv).max(1e-9);
        de / re
    }
}

fn cluster_power_z(delta_signed: f64, se: f64, alpha: f64, one: bool, dir_u: bool) -> f64 {
    let z = delta_signed / se.max(1e-30);
    if one {
        let zc = inv_normal(1.0 - alpha);
        if dir_u { norm_cdf(z - zc) } else { norm_cdf(-z - zc) }
    } else {
        let zc = inv_normal(1.0 - alpha / 2.0);
        (norm_cdf(z - zc) + norm_cdf(-z - zc)).clamp(0.0, 1.0)
    }
}

pub fn eval_twomeans_cluster(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let pos = split_words_balanced(args);
    let m1_list = if !pos.is_empty() { parse_nice(&pos[0])? } else { vec![0.0] };
    let m2_list = if pos.len() >= 2 { Some(parse_nice(&pos[1])?) } else { None };
    let diff_list = opt_f64_list(opts, &["diff"])?;
    let sd_list = opt_f64_list(opts, &["sd"])?.unwrap_or_else(|| vec![1.0]);
    let rho_list = opt_f64_list(opts, &["rho"])?.unwrap_or_else(|| vec![0.05]);
    let cv_list = opt_f64_list(opts, &["cvcluster"])?.unwrap_or_else(|| vec![0.0]);
    let m1_opt = opt_f64_list(opts, &["m1", "m"])?;
    let m2_opt = opt_f64_list(opts, &["m2"])?;
    let mratio_list = opt_f64_list_spec(opts, &[("mratio", 4)])?;
    let k1_opt = opt_f64_list(opts, &["k1", "k"])?;
    let k2_opt = opt_f64_list(opts, &["k2"])?;
    let kratio_list = opt_f64_list_spec(opts, &[("kratio", 4)])?;
    let n1_opt = opt_f64_list(opts, &["n1"])?;
    let n2_opt = opt_f64_list(opts, &["n2"])?;

    let has_k = k1_opt.is_some() || k2_opt.is_some();
    let has_m = m1_opt.is_some() || m2_opt.is_some();
    let has_n = n1_opt.is_some() || n2_opt.is_some();
    if c.compute.is_none() {
        if k2_opt.is_some() && k1_opt.is_none() && kratio_list.is_none() {
            return Err("k1() or kratio() required when k2() is specified without compute(k1)".into());
        }
        if m2_opt.is_some() && m1_opt.is_none() && mratio_list.is_none() {
            return Err("m1() or mratio() required when m2() is specified".into());
        }
        if n2_opt.is_some() && n1_opt.is_none() {
            return Err("n1() required when n2() is specified".into());
        }
    }
    let mode_tag = if c.compute.is_some() {
        "compute"
    } else if has_k && has_m {
        if c.power_given { "effect" } else { "power" }
    } else if has_n && has_k && !has_m {
        "pow_nk"
    } else {
        "sample"
    };

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    let mut base: HashMap<String, f64> = HashMap::new();
    base.insert("alpha".into(), c.alpha[0]);
    if c.alpha.len() > 1 { dims.push(("alpha".into(), c.alpha.clone())); }
    base.insert("power".into(), c.power[0]);
    if c.power.len() > 1 && mode_tag != "power" && mode_tag != "pow_nk" {
        dims.push(("power".into(), c.power.clone()));
    }
    base.insert("m1".into(), m1_list[0]);
    if m1_list.len() > 1 { dims.push(("m1".into(), m1_list.clone())); }
    if let Some(ref v) = m2_list {
        base.insert("m2".into(), v[0]);
        if v.len() > 1 { dims.push(("m2".into(), v.clone())); }
    }
    if let Some(ref v) = diff_list {
        base.insert("diff".into(), v[0]);
        if v.len() > 1 { dims.push(("diff".into(), v.clone())); }
    }
    base.insert("sd".into(), sd_list[0]);
    if sd_list.len() > 1 { dims.push(("sd".into(), sd_list.clone())); }
    base.insert("rho".into(), rho_list[0]);
    if rho_list.len() > 1 { dims.push(("rho".into(), rho_list.clone())); }
    base.insert("cvcluster".into(), cv_list[0]);
    if cv_list.len() > 1 { dims.push(("cvcluster".into(), cv_list.clone())); }
    if let Some(ref v) = m1_opt {
        base.insert("M1".into(), v[0]);
        if v.len() > 1 { dims.push(("M1".into(), v.clone())); }
    }
    if let Some(ref v) = m2_opt {
        base.insert("M2".into(), v[0]);
        if v.len() > 1 { dims.push(("M2".into(), v.clone())); }
    }
    if let Some(ref v) = mratio_list {
        base.insert("mratio".into(), v[0]);
        if v.len() > 1 { dims.push(("mratio".into(), v.clone())); }
    }
    if let Some(ref v) = k1_opt {
        base.insert("K1".into(), v[0]);
        if v.len() > 1 { dims.push(("K1".into(), v.clone())); }
    }
    if let Some(ref v) = k2_opt {
        base.insert("K2".into(), v[0]);
        if v.len() > 1 { dims.push(("K2".into(), v.clone())); }
    }
    if let Some(ref v) = kratio_list {
        base.insert("kratio".into(), v[0]);
        if v.len() > 1 { dims.push(("kratio".into(), v.clone())); }
    }
    if let Some(ref v) = n1_opt {
        base.insert("N1".into(), v[0]);
        if v.len() > 1 { dims.push(("N1".into(), v.clone())); }
    }
    if let Some(ref v) = n2_opt {
        base.insert("N2".into(), v[0]);
        if v.len() > 1 { dims.push(("N2".into(), v.clone())); }
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);
    let one = c.onesided;

    let mut res = base_result(
        "",
        "Cluster randomized design, z test assuming sd1 = sd2 = sd",
        match (one, c.direction.as_str()) {
            (false, _) => "H0: m2 = m1 versus Ha: m2 != m1",
            (true, "lower") => "H0: m2 = m1 versus Ha: m2 < m1",
            (true, _) => "H0: m2 = m1 versus Ha: m2 > m1",
        },
        "twomeans",
    );
    res.crd = true;
    res.macros.push(("design".into(), "CRD".into()));
    res.title = match mode_tag {
        "sample" => "Estimated numbers of clusters for a two-sample means test".into(),
        "compute" => "Estimated number of clusters for a two-sample means test".into(),
        "power" | "pow_nk" => "Estimated power for a two-sample means test".into(),
        _ => "Estimated experimental-group mean for a two-sample means test".into(),
    };
    res.result_heading = match mode_tag {
        "sample" => "Estimated numbers of clusters and cluster sizes:".into(),
        "compute" => "Estimated number of clusters and sample size:".into(),
        "power" | "pow_nk" => "Estimated power:".into(),
        _ => "Estimated effect size and experimental-group mean:".into(),
    };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let m1 = sc["m1"];
        let m2 = sc.get("m2").copied().unwrap_or_else(|| m1 + sc.get("diff").copied().unwrap_or(0.0));
        let delta = m2 - m1;
        let sd = sc["sd"];
        let rho = sc["rho"];
        let cv = sc["cvcluster"];
        let mratio = sc.get("mratio").copied().unwrap_or(1.0);
        let kratio = sc.get("kratio").copied().unwrap_or(1.0);
        let m1_g = sc.get("M1").copied().or_else(|| {
            if mratio_list.is_some() { sc.get("M2").copied().map(|m2| m2 / mratio) } else { None }
        });
        let m2_g = sc.get("M2").copied().or_else(|| m1_g.map(|m| m * mratio));
        let k1_g = sc.get("K1").copied().or_else(|| {
            if kratio_list.is_some() && c.compute.as_deref() != Some("k1") {
                sc.get("K2").copied().map(|k2| (k2 / kratio).ceil().max(1.0))
            } else {
                None
            }
        });
        let k2_g = sc.get("K2").copied().or_else(|| k1_g.map(|k| (k * kratio).ceil().max(1.0)));
        let n1_g = sc.get("N1").copied();
        let n2_g = sc.get("N2").copied().or(n1_g);
        let dir_u = effective_dir_upper(c, delta);
        if mode_tag != "effect" {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let mut row = PssRow::default();
        row.put("alpha", alpha);
        row.put("power", power_t);
        row.put("m1", m1);
        row.put("m2", m2);
        row.put("delta", delta);
        row.put("sd", sd);
        row.put("rho", rho);
        if cv > 0.0 { row.put("cvcluster", cv); }

        match mode_tag {
            "sample" => {
                let (k1, k2, m1s, m2s) = if let (Some(k1v), Some(k2v)) = (k1_g, k2_g) {
                    if let (Some(m1v), Some(m2v)) = (m1_g, m2_g) {
                        (k1v, k2v, m1v, m2v)
                    } else {
                        let f = |m: f64| -> f64 {
                            let m2v = m * mratio;
                            let d1 = deff(m, rho, cv);
                            let d2 = deff(m2v, rho, cv);
                            let se = (sd * sd * d1 / (k1v * m) + sd * sd * d2 / (k2v * m2v)).sqrt();
                            cluster_power_z(delta, se, alpha, one, dir_u) - power_t
                        };
                        let mut hi = 2.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        let m_root = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                        let m1s = if c.nfractional { m_root } else { m_root.ceil() };
                        let m2s = if c.nfractional { m_root * mratio } else { (m_root * mratio).ceil() };
                        (k1v, k2v, m1s, m2s)
                    }
                } else if let (Some(m1v), Some(m2v)) = (m1_g, m2_g) {
                    let f = |k: f64| -> f64 {
                        let k2v = k * kratio;
                        let d1 = deff(m1v, rho, cv);
                        let d2 = deff(m2v, rho, cv);
                        let se = (sd * sd * d1 / (k * m1v) + sd * sd * d2 / (k2v * m2v)).sqrt();
                        cluster_power_z(delta, se, alpha, one, dir_u) - power_t
                    };
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k1 = if c.nfractional { kr } else { kr.ceil() };
                    let k2 = if c.nfractional { kr * kratio } else { (kr * kratio).ceil() };
                    (k1, k2, m1v, m2v)
                } else if let (Some(n1v), Some(n2v)) = (n1_g, n2_g) {
                    let f = |k: f64| -> f64 {
                        let k2v = k * kratio;
                        let m1v = n1v / k;
                        let m2v = n2v / k2v;
                        let d1 = deff(m1v, rho, cv);
                        let d2 = deff(m2v, rho, cv);
                        let se = (sd * sd * d1 / n1v + sd * sd * d2 / n2v).sqrt();
                        cluster_power_z(delta, se, alpha, one, dir_u) - power_t
                    };
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k1 = if c.nfractional { kr } else { kr.ceil() };
                    let k2 = if c.nfractional { kr * kratio } else { (kr * kratio).ceil() };
                    (k1, k2, n1v / k1, n2v / k2)
                } else {
                    return Err("power twomeans, cluster requires m(), k(), or n()".into());
                };
                row.put("K1", k1);
                row.put("K2", k2);
                row.put("M1", m1s);
                row.put("M2", m2s);
                row.put("N1", k1 * m1s);
                row.put("N2", k2 * m2s);
                row.put("N", k1 * m1s + k2 * m2s);
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("m1".into(), m1), ("m2".into(), m2), ("sd".into(), sd), ("rho".into(), rho),
                ];
                if let (Some(n1v), Some(n2v)) = (n1_g, n2_g) {
                    row.study.push(("N1".into(), n1v));
                    row.study.push(("N2".into(), n2v));
                    row.result = vec![("K1".into(), k1), ("K2".into(), k2), ("Average M1".into(), m1s), ("Average M2".into(), m2s)];
                } else if k1_g.is_some() && k2_g.is_some() && m1_opt.is_none() {
                    row.study.push(("K1".into(), k1));
                    row.study.push(("K2".into(), k2));
                    row.result = vec![("M1".into(), m1s), ("M2".into(), m2s), ("N1".into(), k1 * m1s), ("N2".into(), k2 * m2s)];
                } else {
                    row.study.push(("M1".into(), m1s));
                    row.study.push(("M2".into(), m2s));
                    row.result = vec![("K1".into(), k1), ("K2".into(), k2), ("N1".into(), k1 * m1s), ("N2".into(), k2 * m2s)];
                }
                row.r_scalars = vec![
                    ("K1".into(), k1), ("K2".into(), k2), ("M1".into(), m1s), ("M2".into(), m2s),
                    ("N1".into(), k1 * m1s), ("N2".into(), k2 * m2s), ("N".into(), k1 * m1s + k2 * m2s),
                ];
            }
            "compute" => {
                let compute = c.compute.as_deref().unwrap_or("k2");
                let m1v = m1_g.unwrap_or(1.0);
                let m2v = m2_g.unwrap_or(m1v);
                if compute == "k2" {
                    let k1 = k1_g.ok_or("k1() required")?;
                    let d1 = deff(m1v, rho, cv);
                    let d2 = deff(m2v, rho, cv);
                    let f = |k2: f64| -> f64 {
                        let se = (sd * sd * d1 / (k1 * m1v) + sd * sd * d2 / (k2 * m2v)).sqrt();
                        cluster_power_z(delta, se, alpha, one, dir_u) - power_t
                    };
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k2 = if c.nfractional { kr } else { kr.ceil() };
                    row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                    row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                    row.study = vec![
                        ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                        ("m1".into(), m1), ("m2".into(), m2), ("sd".into(), sd),
                        ("K1".into(), k1), ("M1".into(), m1v), ("M2".into(), m2v), ("N1".into(), k1 * m1v), ("rho".into(), rho),
                    ];
                    row.result = vec![("K2".into(), k2), ("N2".into(), k2 * m2v)];
                    row.r_scalars = vec![("K2".into(), k2), ("N2".into(), k2 * m2v)];
                } else {
                    let k2 = k2_g.ok_or("k2() required")?;
                    let d1 = deff(m1v, rho, cv);
                    let d2 = deff(m2v, rho, cv);
                    let f = |k1: f64| -> f64 {
                        let se = (sd * sd * d1 / (k1 * m1v) + sd * sd * d2 / (k2 * m2v)).sqrt();
                        cluster_power_z(delta, se, alpha, one, dir_u) - power_t
                    };
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k1 = if c.nfractional { kr } else { kr.ceil() };
                    row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                    row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                    row.result = vec![("K1".into(), k1), ("N1".into(), k1 * m1v)];
                    row.r_scalars = vec![("K1".into(), k1), ("N1".into(), k1 * m1v)];
                }
            }
            "power" | "pow_nk" => {
                let k1 = k1_g.ok_or("k1() required")?;
                let k2 = k2_g.unwrap_or(k1);
                let m1v = m1_g.or_else(|| n1_g.map(|n| n / k1)).ok_or("m1() or n1() required")?;
                let m2v = m2_g.unwrap_or_else(|| n2_g.map(|n| n / k2).unwrap_or(m1v));
                let d1 = deff(m1v, rho, cv);
                let d2 = deff(m2v, rho, cv);
                let se = (sd * sd * d1 / (k1 * m1v) + sd * sd * d2 / (k2 * m2v)).sqrt();
                let pw = cluster_power_z(delta, se, alpha, one, dir_u);
                row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("K1".into(), k1), ("K2".into(), k2), ("M1".into(), m1v), ("M2".into(), m2v),
                    ("N1".into(), k1 * m1v), ("N2".into(), k2 * m2v), ("delta".into(), delta), ("sd".into(), sd), ("rho".into(), rho),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("K1".into(), k1), ("K2".into(), k2), ("N".into(), k1 * m1v + k2 * m2v)];
            }
            _ => {
                let k1 = k1_g.unwrap_or(1.0);
                let k2 = k2_g.unwrap_or(k1);
                let m1v = m1_g.unwrap_or(1.0);
                let m2v = m2_g.unwrap_or(m1v);
                let d1 = deff(m1v, rho, cv);
                let d2 = deff(m2v, rho, cv);
                let se = (sd * sd * d1 / (k1 * m1v) + sd * sd * d2 / (k2 * m2v)).sqrt();
                let zneed = inv_normal(1.0 - alpha / if one { 1.0 } else { 2.0 }) + inv_normal(power_t);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let d_out = sign * zneed * se;
                let m2_out = m1 + d_out;
                row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                row.put("delta", d_out); row.put("m2", m2_out);
                row.result = vec![("delta".into(), d_out), ("m2".into(), m2_out)];
                row.r_scalars = vec![("delta".into(), d_out), ("m2".into(), m2_out)];
            }
        }
        res.rows.push(row);
    }
    dir_tracker.apply(
        &mut res,
        c,
        "H0: m2 = m1 versus Ha: m2 != m1",
        "H0: m2 = m1 versus Ha: m2 > m1",
        "H0: m2 = m1 versus Ha: m2 < m1",
    );
    finish(&mut res, c, &["alpha", "power", "K1", "K2", "M1", "M2", "N1", "N2", "delta"]);
    Ok(res)
}

pub fn eval_twoproportions_cluster(args: &str, opts: &[Opt], c: &Common) -> Result<PssResult, String> {
    let pos = split_words_balanced(args);
    let p1_list = if !pos.is_empty() { parse_nice(&pos[0])? } else { vec![0.0] };
    let p2_list = if pos.len() >= 2 { Some(parse_nice(&pos[1])?) } else { None };
    let diff_list = opt_f64_list(opts, &["diff", "rdiff"])?;
    let rrisk_list = opt_f64_list(opts, &["rrisk", "ratio"])?;
    let oratio_list = opt_f64_list(opts, &["oratio"])?;
    let rho_list = opt_f64_list(opts, &["rho"])?.unwrap_or_else(|| vec![0.05]);
    let cv_list = opt_f64_list(opts, &["cvcluster"])?.unwrap_or_else(|| vec![0.0]);
    let m1_opt = opt_f64_list(opts, &["m1", "m"])?;
    let m2_opt = opt_f64_list(opts, &["m2"])?;
    let mratio_list = opt_f64_list_spec(opts, &[("mratio", 4)])?;
    let k1_opt = opt_f64_list(opts, &["k1", "k"])?;
    let k2_opt = opt_f64_list(opts, &["k2"])?;
    let kratio_list = opt_f64_list_spec(opts, &[("kratio", 4)])?;
    let n1_opt = opt_f64_list(opts, &["n1"])?;
    let n2_opt = opt_f64_list(opts, &["n2"])?;

    let has_k = k1_opt.is_some() || k2_opt.is_some();
    let has_m = m1_opt.is_some() || m2_opt.is_some();
    if c.compute.is_none() {
        if k2_opt.is_some() && k1_opt.is_none() && kratio_list.is_none() {
            return Err("k1() or kratio() required when k2() is specified without compute(k1)".into());
        }
        if m2_opt.is_some() && m1_opt.is_none() && mratio_list.is_none() {
            return Err("m1() or mratio() required when m2() is specified".into());
        }
        if n2_opt.is_some() && n1_opt.is_none() {
            return Err("n1() required when n2() is specified".into());
        }
    }
    let mode_tag = if c.compute.is_some() {
        "compute"
    } else if has_k && has_m {
        if c.power_given { "effect" } else { "power" }
    } else {
        "sample"
    };

    let mut dims: Vec<(String, Vec<f64>)> = Vec::new();
    let mut base: HashMap<String, f64> = HashMap::new();
    base.insert("alpha".into(), c.alpha[0]);
    if c.alpha.len() > 1 { dims.push(("alpha".into(), c.alpha.clone())); }
    base.insert("power".into(), c.power[0]);
    if c.power.len() > 1 && mode_tag != "power" { dims.push(("power".into(), c.power.clone())); }
    base.insert("p1".into(), p1_list[0]);
    if p1_list.len() > 1 { dims.push(("p1".into(), p1_list.clone())); }
    if let Some(ref v) = p2_list {
        base.insert("p2".into(), v[0]);
        if v.len() > 1 { dims.push(("p2".into(), v.clone())); }
    }
    if let Some(ref v) = diff_list {
        base.insert("diff".into(), v[0]);
        if v.len() > 1 { dims.push(("diff".into(), v.clone())); }
    }
    if let Some(ref v) = rrisk_list {
        base.insert("rrisk".into(), v[0]);
        if v.len() > 1 { dims.push(("rrisk".into(), v.clone())); }
    }
    if let Some(ref v) = oratio_list {
        base.insert("oratio".into(), v[0]);
        if v.len() > 1 { dims.push(("oratio".into(), v.clone())); }
    }
    base.insert("rho".into(), rho_list[0]);
    if rho_list.len() > 1 { dims.push(("rho".into(), rho_list.clone())); }
    base.insert("cvcluster".into(), cv_list[0]);
    if cv_list.len() > 1 { dims.push(("cvcluster".into(), cv_list.clone())); }
    if let Some(ref v) = m1_opt {
        base.insert("M1".into(), v[0]);
        if v.len() > 1 { dims.push(("M1".into(), v.clone())); }
    }
    if let Some(ref v) = m2_opt {
        base.insert("M2".into(), v[0]);
        if v.len() > 1 { dims.push(("M2".into(), v.clone())); }
    }
    if let Some(ref v) = mratio_list {
        base.insert("mratio".into(), v[0]);
        if v.len() > 1 { dims.push(("mratio".into(), v.clone())); }
    }
    if let Some(ref v) = k1_opt {
        base.insert("K1".into(), v[0]);
        if v.len() > 1 { dims.push(("K1".into(), v.clone())); }
    }
    if let Some(ref v) = k2_opt {
        base.insert("K2".into(), v[0]);
        if v.len() > 1 { dims.push(("K2".into(), v.clone())); }
    }
    if let Some(ref v) = kratio_list {
        base.insert("kratio".into(), v[0]);
        if v.len() > 1 { dims.push(("kratio".into(), v.clone())); }
    }
    if let Some(ref v) = n1_opt {
        base.insert("N1".into(), v[0]);
        if v.len() > 1 { dims.push(("N1".into(), v.clone())); }
    }
    if let Some(ref v) = n2_opt {
        base.insert("N2".into(), v[0]);
        if v.len() > 1 { dims.push(("N2".into(), v.clone())); }
    }
    let scenarios = expand_combos(&dims, c.parallel, &base);
    let one = c.onesided;

    let mut res = base_result(
        "",
        "Cluster randomized design, Pearson's chi-squared test",
        match (one, c.direction.as_str()) {
            (false, _) => "H0: p2 = p1 versus Ha: p2 != p1",
            (true, "lower") => "H0: p2 = p1 versus Ha: p2 < p1",
            (true, _) => "H0: p2 = p1 versus Ha: p2 > p1",
        },
        "twoproportions",
    );
    res.crd = true;
    res.macros.push(("design".into(), "CRD".into()));
    res.title = match mode_tag {
        "sample" => "Estimated numbers of clusters for a two-sample proportions test".into(),
        "compute" => "Estimated number of clusters for a two-sample proportions test".into(),
        "power" => "Estimated power for a two-sample proportions test".into(),
        _ => "Estimated target proportion for a two-sample proportions test".into(),
    };
    res.result_heading = match mode_tag {
        "sample" => "Estimated numbers of clusters and sample sizes:".into(),
        "compute" => "Estimated number of clusters and sample size:".into(),
        "power" => "Estimated power:".into(),
        _ => "Estimated effect size and target proportion:".into(),
    };

    let mut dir_tracker = DirectionTracker::default();
    for sc in scenarios {
        let alpha = sc["alpha"];
        let power_t = sc["power"];
        let p1 = sc["p1"];
        let p2 = if let Some(v) = sc.get("p2").copied() {
            v
        } else if let Some(d) = sc.get("diff").copied() {
            p1 + d
        } else if let Some(rr) = sc.get("rrisk").copied() {
            p1 * rr
        } else if let Some(orv) = sc.get("oratio").copied() {
            orv * p1 / (1.0 - p1 + orv * p1)
        } else {
            p1
        };
        let rho = sc["rho"];
        let cv = sc["cvcluster"];
        let mratio = sc.get("mratio").copied().unwrap_or(1.0);
        let kratio = sc.get("kratio").copied().unwrap_or(1.0);
        let m1_g = sc.get("M1").copied().or_else(|| {
            if mratio_list.is_some() { sc.get("M2").copied().map(|m2| m2 / mratio) } else { None }
        });
        let m2_g = sc.get("M2").copied().or_else(|| m1_g.map(|m| m * mratio));
        let k1_g = sc.get("K1").copied().or_else(|| {
            if kratio_list.is_some() && c.compute.as_deref() != Some("k1") {
                sc.get("K2").copied().map(|k2| (k2 / kratio).ceil().max(1.0))
            } else {
                None
            }
        });
        let k2_g = sc.get("K2").copied().or_else(|| k1_g.map(|k| (k * kratio).ceil().max(1.0)));
        let n1_g = sc.get("N1").copied();
        let n2_g = sc.get("N2").copied().or(n1_g);
        let delta = p2 - p1;
        let dir_u = effective_dir_upper(c, delta);
        if mode_tag != "effect" {
            dir_tracker.record(dir_u);
        } else {
            dir_tracker.record(c.direction != "lower");
        }
        let pe_power = |k1: f64, k2: f64, m1v: f64, m2v: f64, p2v: f64, du: bool| -> f64 {
            let d1 = deff(m1v, rho, cv);
            let d2 = deff(m2v, rho, cv);
            let n1 = k1 * m1v;
            let n2 = k2 * m2v;
            let pbar = (p1 * n1 + p2v * n2) / (n1 + n2);
            let sd_d = (p1 * (1.0 - p1) * d1 / n1 + p2v * (1.0 - p2v) * d2 / n2).sqrt();
            let sd_p = (pbar * (1.0 - pbar) * (d1 / n1 + d2 / n2)).sqrt();
            let z = if one { inv_normal(1.0 - alpha) } else { inv_normal(1.0 - alpha / 2.0) };
            let dd = p2v - p1;
            let u = (dd - z * sd_p) / sd_d.max(1e-30);
            let l = (-dd - z * sd_p) / sd_d.max(1e-30);
            if one {
                if du { norm_cdf(u) } else { norm_cdf(l) }
            } else {
                (norm_cdf(u) + norm_cdf(l)).clamp(0.0, 1.0)
            }
        };
        let mut row = PssRow::default();
        row.put("alpha", alpha);
        row.put("power", power_t);
        row.put("p1", p1);
        row.put("p2", p2);
        row.put("delta", delta);
        row.put("rho", rho);
        if cv > 0.0 { row.put("cvcluster", cv); }

        match mode_tag {
            "sample" => {
                let (k1, k2, m1v, m2v) = if let (Some(k1v), Some(k2v)) = (k1_g, k2_g) {
                    if let (Some(m1s), Some(m2s)) = (m1_g, m2_g) {
                        (k1v, k2v, m1s, m2s)
                    } else {
                        let f = |m: f64| pe_power(k1v, k2v, m, m * mratio, p2, dir_u) - power_t;
                        let mut hi = 2.0;
                        while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                        let mr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                        let m1s = if c.nfractional { mr } else { mr.ceil() };
                        let m2s = if c.nfractional { mr * mratio } else { (mr * mratio).ceil() };
                        (k1v, k2v, m1s, m2s)
                    }
                } else if let (Some(m1s), Some(m2s)) = (m1_g, m2_g) {
                    let f = |k: f64| pe_power(k, k * kratio, m1s, m2s, p2, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k1 = if c.nfractional { kr } else { kr.ceil() };
                    let k2 = if c.nfractional { kr * kratio } else { (kr * kratio).ceil() };
                    (k1, k2, m1s, m2s)
                } else if let (Some(n1v), Some(n2v)) = (n1_g, n2_g) {
                    let f = |k: f64| pe_power(k, k * kratio, n1v / k, n2v / (k * kratio), p2, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k1 = if c.nfractional { kr } else { kr.ceil() };
                    let k2 = if c.nfractional { kr * kratio } else { (kr * kratio).ceil() };
                    (k1, k2, n1v / k1, n2v / k2)
                } else {
                    return Err("power twoproportions, cluster requires m(), k(), or n()".into());
                };
                row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                row.put("N", k1 * m1v + k2 * m2v);
                row.result = if n1_g.is_some() && n2_g.is_some() {
                    vec![("K1".into(), k1), ("K2".into(), k2), ("Average M1".into(), m1v), ("Average M2".into(), m2v)]
                } else if k1_g.is_some() && k2_g.is_some() && m1_opt.is_none() {
                    vec![("M1".into(), m1v), ("M2".into(), m2v), ("N1".into(), k1 * m1v), ("N2".into(), k2 * m2v)]
                } else {
                    vec![("K1".into(), k1), ("K2".into(), k2), ("N1".into(), k1 * m1v), ("N2".into(), k2 * m2v)]
                };
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("p1".into(), p1), ("p2".into(), p2), ("M1".into(), m1v), ("M2".into(), m2v), ("rho".into(), rho),
                ];
                row.r_scalars = vec![
                    ("K1".into(), k1), ("K2".into(), k2), ("M1".into(), m1v), ("M2".into(), m2v),
                    ("N1".into(), k1 * m1v), ("N2".into(), k2 * m2v), ("N".into(), k1 * m1v + k2 * m2v),
                ];
            }
            "compute" => {
                let compute = c.compute.as_deref().unwrap_or("k2");
                let m1v = m1_g.unwrap_or(1.0);
                let m2v = m2_g.unwrap_or(m1v);
                if compute == "k2" {
                    let k1 = k1_g.ok_or("k1() required")?;
                    let f = |k2: f64| pe_power(k1, k2, m1v, m2v, p2, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k2 = if c.nfractional { kr } else { kr.ceil() };
                    row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                    row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                    row.result = vec![("K2".into(), k2), ("N2".into(), k2 * m2v)];
                } else {
                    let k2 = k2_g.ok_or("k2() required")?;
                    let f = |k1: f64| pe_power(k1, k2, m1v, m2v, p2, dir_u) - power_t;
                    let mut hi = 2.0;
                    while f(hi) < 0.0 && hi < 1e8 { hi *= 2.0; }
                    let kr = solve_root_with(f, 1.0001, hi, c.solver_opts())?;
                    let k1 = if c.nfractional { kr } else { kr.ceil() };
                    row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                    row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                    row.result = vec![("K1".into(), k1), ("N1".into(), k1 * m1v)];
                }
                row.study = vec![
                    ("alpha".into(), alpha), ("power".into(), power_t), ("delta".into(), delta),
                    ("p1".into(), p1), ("p2".into(), p2), ("rho".into(), rho),
                ];
                row.r_scalars = vec![("K1".into(), row.val("K1").unwrap_or(0.0)), ("K2".into(), row.val("K2").unwrap_or(0.0))];
            }
            "power" => {
                let k1 = k1_g.ok_or("k1() required")?;
                let k2 = k2_g.unwrap_or(k1);
                let m1v = m1_g.or_else(|| n1_g.map(|n| n / k1)).ok_or("m1() or n1() required")?;
                let m2v = m2_g.unwrap_or_else(|| n2_g.map(|n| n / k2).unwrap_or(m1v));
                let pw = pe_power(k1, k2, m1v, m2v, p2, dir_u);
                row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                row.put("power", pw);
                row.study = vec![
                    ("alpha".into(), alpha), ("K1".into(), k1), ("K2".into(), k2),
                    ("M1".into(), m1v), ("M2".into(), m2v), ("N1".into(), k1 * m1v), ("N2".into(), k2 * m2v),
                    ("delta".into(), delta), ("p1".into(), p1), ("p2".into(), p2), ("rho".into(), rho),
                ];
                row.result = vec![("power".into(), pw)];
                row.r_scalars = vec![("power".into(), pw), ("K1".into(), k1), ("K2".into(), k2)];
            }
            _ => {
                let k1 = k1_g.unwrap_or(1.0);
                let k2 = k2_g.unwrap_or(k1);
                let m1v = m1_g.unwrap_or(1.0);
                let m2v = m2_g.unwrap_or(m1v);
                let sign = if c.direction == "lower" { -1.0 } else { 1.0 };
                let mut a = 0.0;
                let mut b = if sign > 0.0 { 1.0 - p1 } else { p1 } * (1.0 - 1e-12);
                for _ in 0..100 {
                    let mid = 0.5 * (a + b);
                    let p2try = if sign > 0.0 { p1 + mid } else { p1 - mid };
                    if pe_power(k1, k2, m1v, m2v, p2try, sign > 0.0) < power_t { a = mid; } else { b = mid; }
                }
                let diff = 0.5 * (a + b);
                let p2_out = if sign > 0.0 { p1 + diff } else { p1 - diff };
                row.put("K1", k1); row.put("K2", k2); row.put("M1", m1v); row.put("M2", m2v);
                row.put("N1", k1 * m1v); row.put("N2", k2 * m2v);
                row.put("delta", p2_out - p1); row.put("p2", p2_out);
                row.result = vec![("delta".into(), p2_out - p1), ("p2".into(), p2_out)];
                row.r_scalars = vec![("delta".into(), p2_out - p1), ("p2".into(), p2_out)];
            }
        }
        res.rows.push(row);
    }
    dir_tracker.apply(
        &mut res,
        c,
        "H0: p2 = p1 versus Ha: p2 != p1",
        "H0: p2 = p1 versus Ha: p2 > p1",
        "H0: p2 = p1 versus Ha: p2 < p1",
    );
    finish(&mut res, c, &["alpha", "power", "K1", "K2", "M1", "M2", "N1", "N2", "delta"]);
    Ok(res)
}
