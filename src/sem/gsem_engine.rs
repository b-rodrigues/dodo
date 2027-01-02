use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::irt::gauss_hermite_standard_normal;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::{invert_matrix, normal_cdf, normal_inv_cdf};
use crate::sem::linear_engine::{cholesky_spd, maximize_bfgs, maximize_bfgs_with_polish, spd_inv_logdet};
use crate::sem::{
    CovStructureKind, GsemEndogSpec, GsemFamily, GsemFitResult, GsemLatentSpec, GsemLink,
    GsemParamMeta, GsemRhsDesignTerm, ParamConstraint, SemModelSpec, SemVce, SvySemDesign,
};

const LN_2PI: f64 = 1.8378770664093453;

#[inline]
fn ln_gamma(z: f64) -> f64 {
    const COEF: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.5203681218851,
        -1259.1392167224028,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507343278686905,
        -0.13857109526572012,
        9.984_369_578_019_572e-6,
        1.5056327351493116e-7,
    ];
    if z < 0.5 {
        std::f64::consts::PI.ln() - (std::f64::consts::PI * z).sin().ln() - ln_gamma(1.0 - z)
    } else {
        let zm = z - 1.0;
        let mut x = COEF[0];
        for (i, &c) in COEF[1..].iter().enumerate() {
            x += c / (zm + (i + 1) as f64);
        }
        let t = zm + 7.5;
        0.5 * (2.0 * std::f64::consts::PI).ln() + (zm + 0.5) * t.ln() - t + x.ln()
    }
}

#[inline]
fn std_norm_log_pdf(z: f64) -> f64 {
    -0.5 * (LN_2PI + z * z)
}

#[inline]
fn std_norm_log_cdf(z: f64) -> f64 {
    let p = normal_cdf(z);
    if p > 1e-300 {
        p.ln()
    } else {
        // Asymptotic tail: log Phi(z) ~ -0.5 z^2 - log(|z|) - 0.5 log(2 pi)
        -0.5 * z * z - (-z).max(1e-8).ln() - 0.5 * LN_2PI
    }
}

#[inline]
fn log_sigmoid(x: f64) -> f64 {
    if x >= 0.0 {
        -((-x).exp()).ln_1p()
    } else {
        x - (x.exp()).ln_1p()
    }
}

#[inline]
fn inv_logit(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn log_1p_exp(x: f64) -> f64 {
    if x >= 0.0 {
        x + (-x).exp().ln_1p()
    } else {
        x.exp().ln_1p()
    }
}

#[inline]
fn log_sum_exp(vals: &[f64]) -> f64 {
    let mx = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !mx.is_finite() {
        return f64::NEG_INFINITY;
    }
    let s: f64 = vals.iter().map(|&v| (v - mx).exp()).sum();
    mx + s.ln()
}

fn cell_f64(c: &crate::dataset::Cell) -> Option<f64> {
    match c {
        crate::dataset::Cell::Number(v) if v.is_finite() => Some(*v),
        _ => None,
    }
}

/// Expand a Stata varlist token like `q1-q8` against the dataset variable order.
fn expand_var_range(tok: &str, ds: &Dataset) -> Vec<String> {
    let clean = tok.trim();
    if let Some((a, b)) = clean.split_once('-') {
        let a = a.trim();
        let b = b.trim();
        if let (Some(ia), Some(ib)) = (ds.variable_index(a), ds.variable_index(b)) {
            if ia <= ib {
                return ds.variables[ia..=ib]
                    .iter()
                    .map(|v| v.name.clone())
                    .collect();
            } else {
                return ds.variables[ib..=ia]
                    .iter()
                    .rev()
                    .map(|v| v.name.clone())
                    .collect();
            }
        }
    }
    vec![clean.to_string()]
}

/// Parse a target token on LHS such as `q1-q8`, `(q1-q8)@1`, `2.insure`, `M1[idcode]`.
fn expand_lhs_target(
    raw: &str,
    ds: &Dataset,
) -> Vec<(String, Option<String>, Option<i64>, ParamConstraint)> {
    let mut s = raw.trim().to_string();
    let mut cns = ParamConstraint::Free;
    if let Some(at) = s.rfind('@') {
        let inside = &s[..at];
        if !inside.contains('[') || s[at..].find(']').is_none() {
            let ann = s[at + 1..].trim();
            if let Ok(v) = ann.parse::<f64>() {
                cns = ParamConstraint::Fixed(v);
            } else if !ann.is_empty() {
                cns = ParamConstraint::Named(ann.to_string());
            }
            s = inside.trim().to_string();
        }
    }
    if s.starts_with('(') && s.ends_with(')') {
        s = s[1..s.len() - 1].trim().to_string();
    }
    // Check for `2.insure` or `i.insure`
    let mut eq_outcome = None;
    if let Some((pref, rest)) = s.split_once('.') {
        if let Ok(k) = pref.trim().parse::<i64>() {
            eq_outcome = Some(k);
            s = rest.trim().to_string();
        } else if pref.trim().eq_ignore_ascii_case("i") {
            s = rest.trim().to_string();
        }
    }
    // Check for `M1[id]`
    if let Some(br) = s.find('[') {
        if let Some(end) = s.rfind(']') {
            let base = s[..br].to_string();
            let lvl = s[br + 1..end].to_string();
            return vec![(base, Some(lvl), eq_outcome, cns)];
        }
    }
    let mut out = Vec::new();
    for piece in s.split_whitespace() {
        for v in expand_var_range(piece, ds) {
            out.push((v, None, eq_outcome, cns.clone()));
        }
    }
    out
}

/// Expand factor variables (i.v, ib#.v, c.x, ##, #) into concrete GsemRhsDesignTerms.
fn expand_rhs_factor_term(
    raw: &str,
    constraint: &ParamConstraint,
    init: Option<f64>,
    ds: &Dataset,
    ds_vars: &HashSet<String>,
    spec: &SemModelSpec,
    sample_rows: &[usize],
) -> Vec<GsemRhsDesignTerm> {
    // Strip enclosing parens if present (e.g. `(q1-q8)`)
    let raw = if raw.starts_with('(') && raw.ends_with(')') {
        raw[1..raw.len() - 1].trim()
    } else {
        raw
    };
    if raw.is_empty() {
        return Vec::new();
    }
    // Check for `##` double-hash full factorial expansion (supports arbitrary k-way `A##B##C`)
    if raw.contains("##") {
        let parts: Vec<&str> = raw
            .split("##")
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .collect();
        if parts.len() >= 2 {
            let m = parts.len();
            let mut subsets: Vec<Vec<usize>> = Vec::new();
            for mask in 1usize..(1usize << m) {
                let idxs: Vec<usize> = (0..m).filter(|&j| mask & (1 << j) != 0).collect();
                subsets.push(idxs);
            }
            subsets.sort_by_key(|v| (v.len(), v.clone()));
            let mut seen_expr: HashSet<String> = HashSet::new();
            let mut terms = Vec::new();
            let last_len = subsets.len();
            for (si, idxs) in subsets.into_iter().enumerate() {
                let expr = idxs
                    .iter()
                    .map(|&j| parts[j])
                    .collect::<Vec<_>>()
                    .join("#");
                if !seen_expr.insert(expr.clone()) {
                    continue;
                }
                let is_last = si + 1 == last_len;
                let (c_ref, i_opt) = if is_last {
                    (constraint, init)
                } else {
                    (&ParamConstraint::Free, None)
                };
                terms.extend(expand_rhs_factor_term(
                    &expr,
                    c_ref,
                    i_opt,
                    ds,
                    ds_vars,
                    spec,
                    sample_rows,
                ));
            }
            return terms;
        }
    }
    // Expand plain hyphenated varlist range on RHS (e.g. `x1-x4`)
    if !raw.contains('#') && !raw.contains('.') && !raw.contains('[') && raw.contains('-') {
        let expanded = expand_var_range(raw, ds);
        if expanded.len() > 1 {
            let mut terms = Vec::new();
            for v in expanded {
                terms.push(GsemRhsDesignTerm {
                    label: v.clone(),
                    raw: v.clone(),
                    is_latent: false,
                    latent_name: None,
                    latent_level: None,
                    factor_conditions: Vec::new(),
                    cont_vars: vec![v],
                    is_base_zero: false,
                    constraint: constraint.clone(),
                    init,
                });
            }
            return terms;
        }
    }

    // Split on single `#` for interactions
    let segs: Vec<&str> = raw.split('#').map(|s| s.trim()).collect();
    // Each segment expands to a list of (label_part, Option<(cat_var, level, is_base)>, Option<cont_var>, Option<(lat_name, lat_lvl)>)
    #[derive(Clone)]
    struct SegChoice {
        lbl: String,
        fac: Option<(String, i64)>,
        cont: Option<String>,
        lat: Option<(String, Option<String>)>,
        is_base: bool,
    }

    let mut per_seg: Vec<Vec<SegChoice>> = Vec::new();
    for seg in &segs {
        // Multilevel latent `M1[id]`
        if let Some(br) = seg.find('[') {
            if let Some(end) = seg.rfind(']') {
                let base = seg[..br].to_string();
                let lvl = seg[br + 1..end].to_string();
                per_seg.push(vec![SegChoice {
                    lbl: seg.to_string(),
                    fac: None,
                    cont: None,
                    lat: Some((base, Some(lvl))),
                    is_base: false,
                }]);
                continue;
            }
        }
        // Prefix syntax: `c.x`, `i.v`, `ib#.v`, `1.v`, `2b.v`
        if let Some((pref, vname)) = seg.split_once('.') {
            let p = pref.trim();
            let v = vname.trim().to_string();
            let plow = p.to_ascii_lowercase();
            if plow == "c" {
                per_seg.push(vec![SegChoice {
                    lbl: format!("c.{v}"),
                    fac: None,
                    cont: Some(v),
                    lat: None,
                    is_base: false,
                }]);
                continue;
            }
            if plow == "i" || plow.starts_with("ib") {
                let levels = distinct_int_levels(ds, &v, sample_rows);
                let base = if let Some(rest) = plow.strip_prefix("ib") {
                    rest.parse::<i64>().ok().unwrap_or_else(|| levels.first().copied().unwrap_or(0))
                } else {
                    levels.first().copied().unwrap_or(0)
                };
                let mut choices = Vec::new();
                for &lv in &levels {
                    let is_b = lv == base;
                    choices.push(SegChoice {
                        lbl: format!("{lv}.{v}"),
                        fac: Some((v.clone(), lv)),
                        cont: None,
                        lat: None,
                        is_base: is_b,
                    });
                }
                per_seg.push(choices);
                continue;
            }
            // Specific numeric level like `1.union`, `0b.union`, `2.race`
            let is_b = plow.ends_with('b') || plow.ends_with("bn");
            let num_s = plow.trim_end_matches("bn").trim_end_matches('b');
            if let Ok(lv) = num_s.parse::<i64>() {
                per_seg.push(vec![SegChoice {
                    lbl: format!("{lv}.{v}"),
                    fac: Some((v, lv)),
                    cont: None,
                    lat: None,
                    is_base: is_b,
                }]);
                continue;
            }
        }
        // Plain variable or latent
        let is_lat = spec.latent_vars.iter().any(|l| l == seg)
            || (!ds_vars.contains(*seg)
                && !spec.nocapslatent
                && seg.chars().next().map(|c| c.is_ascii_uppercase()).unwrap_or(false));
        if is_lat {
            per_seg.push(vec![SegChoice {
                lbl: seg.to_string(),
                fac: None,
                cont: None,
                lat: Some((seg.to_string(), None)),
                is_base: false,
            }]);
        } else {
            per_seg.push(vec![SegChoice {
                lbl: seg.to_string(),
                fac: None,
                cont: Some(seg.to_string()),
                lat: None,
                is_base: false,
            }]);
        }
    }

    // Cartesian product of segment choices
    let mut combos: Vec<Vec<SegChoice>> = vec![Vec::new()];
    for choices in per_seg {
        let mut next = Vec::new();
        for c in &combos {
            for ch in &choices {
                let mut row = c.clone();
                row.push(ch.clone());
                next.push(row);
            }
        }
        combos = next;
    }

    let mut out = Vec::new();
    for combo in combos {
        let is_base_zero = combo.iter().any(|c| c.is_base);
        if is_base_zero {
            continue;
        }
        let mut lbl_parts = Vec::new();
        let mut fac_conds = Vec::new();
        let mut cont_vars = Vec::new();
        let mut lat_name = None;
        let mut lat_lvl = None;
        for c in &combo {
            let part = if combo.len() == 1 {
                c.lbl.strip_prefix("c.").unwrap_or(&c.lbl).to_string()
            } else {
                c.lbl.clone()
            };
            lbl_parts.push(part);
            if let Some(ref f) = c.fac {
                fac_conds.push(f.clone());
            }
            if let Some(ref cv) = c.cont {
                cont_vars.push(cv.clone());
            }
            if let Some((ref ln, ref ll)) = c.lat {
                lat_name = Some(ln.clone());
                lat_lvl = ll.clone();
            }
        }
        out.push(GsemRhsDesignTerm {
            label: lbl_parts.join("#"),
            raw: raw.to_string(),
            is_latent: lat_name.is_some(),
            latent_name: lat_name,
            latent_level: lat_lvl,
            factor_conditions: fac_conds,
            cont_vars,
            is_base_zero: false,
            constraint: constraint.clone(),
            init,
        });
    }
    out
}

fn distinct_int_levels(ds: &Dataset, var: &str, rows: &[usize]) -> Vec<i64> {
    let mut set = BTreeSet::new();
    if let Ok(col) = ds.column_index(var) {
        for &ri in rows {
            if let Some(v) = cell_f64(&ds.rows[ri][col]) {
                set.insert(v.round() as i64);
            }
        }
    }
    set.into_iter().collect()
}

/// Evaluate a single RHS design term for observation index `i` (using `var_data`).
#[inline]
pub(crate) fn eval_design_term_obs(
    term: &GsemRhsDesignTerm,
    var_data: &HashMap<String, Vec<Option<f64>>>,
    i: usize,
) -> Option<f64> {
    let mut val = 1.0;
    for (fv, lv) in &term.factor_conditions {
        let ov = var_data.get(fv)?.get(i)?.as_ref()?;
        if ov.round() as i64 != *lv {
            return Some(0.0);
        }
    }
    for cv in &term.cont_vars {
        let ov = var_data.get(cv)?.get(i)?.as_ref()?;
        val *= *ov;
    }
    Some(val)
}

fn obs_log_dens_trials(
    endog: &GsemEndogSpec,
    y: Option<f64>,
    eta: f64,
    aux1: f64,
    cuts: &[f64],
    extra: (
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
    ),
    trials_val: Option<f64>,
) -> f64 {
    if let GsemFamily::Binomial { count, .. } = endog.family {
        let Some(yv) = y else { return 0.0 };
        let n = trials_val.or(count).unwrap_or(1.0);
        if n <= 0.0 || yv < -1e-9 || yv > n + 1e-9 {
            return -1e30;
        }
        let eta_off = eta
            + extra.1.unwrap_or(0.0)
            + extra.0.map(|e| if e > 0.0 { e.ln() } else { 0.0 }).unwrap_or(0.0);
        let p = match endog.link {
            GsemLink::Probit => normal_cdf(eta_off),
            GsemLink::Cloglog => 1.0 - (-eta_off.clamp(-30.0, 20.0).exp()).exp(),
            _ => inv_logit(eta_off),
        }
        .clamp(1e-15, 1.0 - 1e-15);
        return ln_gamma(n + 1.0) - ln_gamma(yv + 1.0) - ln_gamma(n - yv + 1.0)
            + yv * p.ln()
            + (n - yv) * (1.0 - p).ln();
    }
    obs_log_dens(endog, y, eta, aux1, cuts, extra)
}

/// Conditional log-density log f(y | eta, aux...) for a single observed outcome observation.
fn obs_log_dens(
    endog: &GsemEndogSpec,
    y: Option<f64>,
    eta: f64,
    aux1: f64, // var(e.y) for gaussian/censored, lnalpha for nbreg, ln_p for weibull, lnsigma for lnormal, logs for llogistic
    cuts: &[f64],
    extra: (
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<f64>,
    ),
    // (exposure, offset, lcens, rcens, udep, failure, ltruncated)
) -> f64 {
    let (exposure, offset, lcens, rcens, udep, failure, ltruncated) = extra;
    let eta_off = eta
        + offset.unwrap_or(0.0)
        + exposure.map(|e| if e > 0.0 { e.ln() } else { 0.0 }).unwrap_or(0.0);

    match endog.family {
        GsemFamily::Gaussian => {
            let var = aux1.max(1e-10);
            let sd = var.sqrt();
            let mu = match endog.link {
                GsemLink::Log => eta_off.exp(),
                GsemLink::Logit => inv_logit(eta_off),
                _ => eta_off,
            };
            // Check censoring / udepvar (Tobit, intreg, Heckman)
            let is_left_c = lcens.is_some()
                && y.is_some()
                && y.unwrap() <= lcens.unwrap() + 1e-12;
            let is_right_c = rcens.is_some()
                && y.is_some()
                && y.unwrap() >= rcens.unwrap() - 1e-12;
            if is_left_c {
                let z = (lcens.unwrap() - mu) / sd;
                std_norm_log_cdf(z)
            } else if is_right_c {
                let z = (mu - rcens.unwrap()) / sd;
                std_norm_log_cdf(z)
            } else if endog.udepvar.is_some() {
                // Stata `udepvar(u)` interval/censored Gaussian:
                // - if y observed and u missing: interval [y, +inf) -> log(1 - Phi((y-mu)/sd)) = log Phi((mu-y)/sd)
                // - if y missing and u observed: interval (-inf, u] -> log Phi((u-mu)/sd)
                // - if both observed and |y - u| < tol: exact point density
                // - if both observed and y < u: interval [y, u]
                match (y, udep) {
                    (Some(yv), Some(uv)) if (uv - yv).abs() < 1e-12 => {
                        std_norm_log_pdf((yv - mu) / sd) - sd.ln()
                    }
                    (Some(yv), Some(uv)) => {
                        let p = (normal_cdf((uv - mu) / sd) - normal_cdf((yv - mu) / sd)).max(1e-300);
                        p.ln()
                    }
                    (Some(yv), None) => std_norm_log_cdf((mu - yv) / sd),
                    (None, Some(uv)) => std_norm_log_cdf((uv - mu) / sd),
                    (None, None) => 0.0,
                }
            } else if let Some(yv) = y {
                std_norm_log_pdf((yv - mu) / sd) - sd.ln()
            } else {
                0.0
            }
        }
        GsemFamily::Bernoulli => {
            let Some(yv) = y else { return 0.0 };
            let is_one = yv > 0.5;
            match endog.link {
                GsemLink::Logit => {
                    if is_one {
                        log_sigmoid(eta_off)
                    } else {
                        log_sigmoid(-eta_off)
                    }
                }
                GsemLink::Probit => {
                    if is_one {
                        std_norm_log_cdf(eta_off)
                    } else {
                        std_norm_log_cdf(-eta_off)
                    }
                }
                GsemLink::Cloglog => {
                    let s = (-eta_off.clamp(-30.0, 20.0).exp()).exp(); // 1 - p
                    if is_one {
                        (1.0 - s).max(1e-300).ln()
                    } else {
                        s.max(1e-300).ln()
                    }
                }
                _ => {
                    if is_one {
                        log_sigmoid(eta_off)
                    } else {
                        log_sigmoid(-eta_off)
                    }
                }
            }
        }
        GsemFamily::Binomial { count, .. } => {
            let Some(yv) = y else { return 0.0 };
            let n = count.unwrap_or(1.0);
            let p = match endog.link {
                GsemLink::Probit => normal_cdf(eta_off),
                GsemLink::Cloglog => 1.0 - (-eta_off.clamp(-30.0, 20.0).exp()).exp(),
                _ => inv_logit(eta_off),
            }
            .clamp(1e-15, 1.0 - 1e-15);
            ln_gamma(n + 1.0) - ln_gamma(yv + 1.0) - ln_gamma(n - yv + 1.0)
                + yv * p.ln()
                + (n - yv) * (1.0 - p).ln()
        }
        GsemFamily::Ordinal => {
            let Some(yv) = y else { return 0.0 };
            let yi = yv.round() as i64;
            let k_idx = endog.outcome_levels.iter().position(|&v| v == yi);
            let Some(k) = k_idx else { return 0.0 };
            let cdf_fn = |z: f64| -> f64 {
                match endog.link {
                    GsemLink::Probit => normal_cdf(z),
                    GsemLink::Cloglog => 1.0 - (-z.clamp(-30.0, 20.0).exp()).exp(),
                    _ => inv_logit(z),
                }
            };
            let hi = if k < cuts.len() { cdf_fn(cuts[k] - eta_off) } else { 1.0 };
            let lo = if k > 0 { cdf_fn(cuts[k - 1] - eta_off) } else { 0.0 };
            (hi - lo).max(1e-300).ln()
        }
        GsemFamily::Poisson => {
            let Some(yv) = y else { return 0.0 };
            let mu = eta_off.clamp(-30.0, 30.0).exp();
            yv * eta_off - mu - ln_gamma(yv + 1.0)
        }
        GsemFamily::Nbinomial { mean_disp } => {
            let Some(yv) = y else { return 0.0 };
            let mu = eta_off.clamp(-30.0, 30.0).exp();
            let alpha = aux1.clamp(-20.0, 20.0).exp();
            let r = if mean_disp {
                1.0 / alpha.max(1e-12)
            } else {
                mu / alpha.max(1e-12)
            };
            let p = (r / (r + mu)).clamp(1e-15, 1.0 - 1e-15);
            ln_gamma(yv + r) - ln_gamma(r) - ln_gamma(yv + 1.0) + r * p.ln() + yv * (1.0 - p).ln()
        }
        GsemFamily::Gamma => {
            let Some(yv) = y else { return 0.0 };
            if yv <= 0.0 {
                return -1e30;
            }
            let mu = eta_off.clamp(-30.0, 30.0).exp();
            let scale = aux1.clamp(-20.0, 20.0).exp(); // shape k = 1/scale
            let k = 1.0 / scale.max(1e-12);
            k * (k.ln() - mu.ln()) + (k - 1.0) * yv.ln() - k * yv / mu - ln_gamma(k)
        }
        GsemFamily::Beta => {
            let Some(yv) = y else { return 0.0 };
            if yv <= 0.0 || yv >= 1.0 {
                return -1e30;
            }
            let mu = match endog.link {
                GsemLink::Probit => normal_cdf(eta_off),
                GsemLink::Cloglog => 1.0 - (-eta_off.clamp(-30.0, 20.0).exp()).exp(),
                _ => inv_logit(eta_off),
            }
            .clamp(1e-12, 1.0 - 1e-12);
            let phi = aux1.clamp(-15.0, 15.0).exp().max(1e-8);
            let a = (mu * phi).max(1e-10);
            let b = ((1.0 - mu) * phi).max(1e-10);
            ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)
                + (a - 1.0) * yv.ln()
                + (b - 1.0) * (1.0 - yv).ln()
        }
        GsemFamily::Exponential => {
            let Some(t) = y else { return 0.0 };
            if t <= 0.0 {
                return -1e30;
            }
            let d = failure.unwrap_or(1.0) > 0.5;
            // Stata gsem defaults to PH: h(t) = exp(eta)
            let ln_h = if endog.aft { -eta_off } else { eta_off };
            let h = ln_h.clamp(-30.0, 30.0).exp();
            let cum_h = h * t;
            let mut ll = if d { ln_h - cum_h } else { -cum_h };
            if let Some(t0) = ltruncated {
                if t0 > 0.0 {
                    ll += h * t0;
                }
            }
            ll
        }
        GsemFamily::Weibull => {
            let Some(t) = y else { return 0.0 };
            if t <= 0.0 {
                return -1e30;
            }
            let d = failure.unwrap_or(1.0) > 0.5;
            let p = aux1.clamp(-10.0, 10.0).exp(); // shape p = exp(ln_p)
            // Stata gsem defaults to PH: h(t) = p * t^{p-1} * exp(eta)
            let ln_lam = if endog.aft { -p * eta_off } else { eta_off };
            let lam = ln_lam.clamp(-40.0, 40.0).exp();
            let tp = t.ln() * p;
            let cum_h = lam * tp.clamp(-40.0, 40.0).exp();
            let mut ll = if d {
                aux1 + (p - 1.0) * t.ln() + ln_lam - cum_h
            } else {
                -cum_h
            };
            if let Some(t0) = ltruncated {
                if t0 > 0.0 {
                    ll += lam * (t0.ln() * p).clamp(-40.0, 40.0).exp();
                }
            }
            ll
        }
        GsemFamily::Lognormal => {
            let Some(t) = y else { return 0.0 };
            if t <= 0.0 {
                return -1e30;
            }
            let d = failure.unwrap_or(1.0) > 0.5;
            let sigma = aux1.clamp(-10.0, 10.0).exp();
            let z = (t.ln() - eta_off) / sigma;
            let mut ll = if d {
                std_norm_log_pdf(z) - aux1 - t.ln()
            } else {
                std_norm_log_cdf(-z)
            };
            if let Some(t0) = ltruncated {
                if t0 > 0.0 {
                    let z0 = (t0.ln() - eta_off) / sigma;
                    ll -= std_norm_log_cdf(-z0);
                }
            }
            ll
        }
        GsemFamily::Loglogistic => {
            let Some(t) = y else { return 0.0 };
            if t <= 0.0 {
                return -1e30;
            }
            let d = failure.unwrap_or(1.0) > 0.5;
            let gam = aux1.clamp(-10.0, 10.0).exp();
            let z = (t.ln() - eta_off) / gam;
            let mut ll = if d {
                z - aux1 - t.ln() - 2.0 * log_1p_exp(z)
            } else {
                log_sigmoid(-z)
            };
            if let Some(t0) = ltruncated {
                if t0 > 0.0 {
                    let z0 = (t0.ln() - eta_off) / gam;
                    ll -= log_sigmoid(-z0);
                }
            }
            ll
        }
        _ => 0.0,
    }
}

/// Core `gsem` estimation entry point.
pub fn fit_gsem(
    ds: &Dataset,
    mask: &[bool],
    mut spec: SemModelSpec,
    svy: Option<&SvySemDesign>,
    lookup_mat: impl Fn(&str) -> Option<StataMatrix>,
    raw_constraints: &[(usize, String)],
) -> Result<GsemFitResult, String> {
    // Default pweight to vce(robust) unless user explicitly supplied vce()
    if let Some((crate::regression::WeightKind::PWeight, _)) = spec.weight {
        if !spec.svy_vce_explicit && svy.is_none() {
            spec.vce = SemVce::Robust;
        }
    }
    let n_all = ds.row_count();
    let ds_vars: HashSet<String> = ds.variables.iter().map(|v| v.name.clone()).collect();
    let base_rows: Vec<usize> = (0..n_all).filter(|&i| mask[i]).collect();
    if base_rows.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }

    // Group information (for multi-group gsem, e.g. Example 49g)
    let (group_var, group_levels, group_labels) = if let Some(ref gv) = spec.group_var {
        let gcol = ds.column_index(gv)?;
        let gname = ds.variables[gcol].name.clone();
        let mut s = BTreeSet::new();
        for &ri in &base_rows {
            if let Some(v) = cell_f64(&ds.rows[ri][gcol]) {
                s.insert(v.round() as i64);
            }
        }
        let lvls: Vec<i64> = s.into_iter().collect();
        let lbls: Vec<String> = lvls.iter().map(|v| v.to_string()).collect();
        (Some(gname), lvls, lbls)
    } else {
        (None, vec![1], vec!["1".to_string()])
    };
    let n_groups = group_levels.len();

    // Latent class information (Examples 50g-54g)
    let (lclass_name, n_classes) = if let Some(lc) = spec.lclass.first() {
        (Some(lc.name.clone()), lc.n_classes)
    } else {
        (None, 1)
    };

    // Unpack paths into endogenous equations, latent structural equations, and class membership equations
    let mut endog_map: BTreeMap<(Option<String>, String), GsemEndogSpec> = BTreeMap::new();
    let mut endog_order: Vec<(Option<String>, String)> = Vec::new();
    let mut lat_set: BTreeMap<String, GsemLatentSpec> = BTreeMap::new();
    let mut lat_order: Vec<String> = Vec::new();
    let mut class_rhs: Vec<GsemRhsDesignTerm> = Vec::new();
    let mut needed_vars: HashSet<String> = HashSet::new();

    if let Some(ref gv) = group_var {
        needed_vars.insert(gv.clone());
    }

    let register_latent = |name: &str,
                           lvl: &Option<String>,
                           lat_set: &mut BTreeMap<String, GsemLatentSpec>,
                           lat_order: &mut Vec<String>|
     -> String {
        let full = if let Some(ref l) = lvl {
            format!("{name}[{l}]")
        } else {
            name.to_string()
        };
        if !lat_set.contains_key(&full) {
            let parts = lvl
                .as_ref()
                .map(|l| l.split('>').map(|p| p.trim().to_string()).collect())
                .unwrap_or_default();
            let idx = lat_order.len();
            lat_order.push(full.clone());
            lat_set.insert(
                full.clone(),
                GsemLatentSpec {
                    name: name.to_string(),
                    full_name: full.clone(),
                    level: lvl.clone(),
                    level_parts: parts,
                    cluster_values: Vec::new(),
                    latent_idx: idx,
                    rhs_terms: Vec::new(),
                    var_constraint: ParamConstraint::Free,
                },
            );
        }
        full
    };

    for path in &spec.paths {
        // Expand LHS targets (handles `q1-q8`, `(q1-q8)@1`, `2.insure`, `M1[idcode]`)
        let mut lhs_expanded = Vec::new();
        for raw_l in &path.lhs {
            let lvl_hint = path.lhs_levels.get(raw_l).cloned();
            for (v, lv, eq_out, cns) in expand_lhs_target(raw_l, ds) {
                lhs_expanded.push((v, lv.or(lvl_hint.clone()), eq_out, cns));
            }
        }
        // Check for class membership equation `(C <- x1 x2)`
        if let Some(ref cname) = lclass_name {
            if lhs_expanded.len() == 1 && lhs_expanded[0].0 == *cname {
                for r in &path.rhs {
                    let terms = expand_rhs_factor_term(
                        &r.raw,
                        &r.constraint,
                        r.init,
                        ds,
                        &ds_vars,
                        &spec,
                        &base_rows,
                    );
                    for t in terms {
                        for cv in &t.cont_vars {
                            needed_vars.insert(cv.clone());
                        }
                        for (fv, _) in &t.factor_conditions {
                            needed_vars.insert(fv.clone());
                        }
                        class_rhs.push(t);
                    }
                }
                continue;
            }
        }

        let eff_fam = path
            .opts
            .family
            .clone()
            .or_else(|| spec.global_eq_opts.family.clone())
            .unwrap_or(GsemFamily::Gaussian);
        let eff_link = path
            .opts
            .link
            .clone()
            .or_else(|| spec.global_eq_opts.link.clone())
            .unwrap_or(match eff_fam {
                GsemFamily::Gaussian => GsemLink::Identity,
                GsemFamily::Bernoulli | GsemFamily::Binomial { .. } | GsemFamily::Ordinal | GsemFamily::Multinomial => GsemLink::Logit,
                _ => GsemLink::Log,
            });

        // Expand RHS terms
        let mut rhs_expanded: Vec<GsemRhsDesignTerm> = Vec::new();
        for r in &path.rhs {
            let terms = expand_rhs_factor_term(
                &r.raw,
                &r.constraint,
                r.init,
                ds,
                &ds_vars,
                &spec,
                &base_rows,
            );
            for t in terms {
                if let Some(ref ln) = t.latent_name {
                    register_latent(ln, &t.latent_level, &mut lat_set, &mut lat_order);
                    if let Some(ref lv) = t.latent_level {
                        for part in lv.split('>') {
                            needed_vars.insert(part.trim().to_string());
                        }
                    }
                }
                for cv in &t.cont_vars {
                    needed_vars.insert(cv.clone());
                }
                for (fv, _) in &t.factor_conditions {
                    needed_vars.insert(fv.clone());
                }
                rhs_expanded.push(t);
            }
        }

        for (lhs_v, lhs_lvl, eq_outcome, lhs_cns) in lhs_expanded {
            let is_lat = spec.latent_vars.iter().any(|l| l == &lhs_v)
                || (!ds_vars.contains(&lhs_v)
                    && !spec.nocapslatent
                    && lhs_v.chars().next().map(|c| c.is_ascii_uppercase()).unwrap_or(false));
            if is_lat {
                let full = register_latent(&lhs_v, &lhs_lvl, &mut lat_set, &mut lat_order);
                if let Some(ls) = lat_set.get_mut(&full) {
                    ls.rhs_terms.extend(rhs_expanded.clone());
                }
                continue;
            }
            needed_vars.insert(lhs_v.clone());
            let exp_v = path.opts.exposure.clone().or_else(|| spec.global_eq_opts.exposure.clone());
            let off_v = path.opts.offset.clone().or_else(|| spec.global_eq_opts.offset.clone());
            let lc_v = path.opts.lcensored.clone().or_else(|| spec.global_eq_opts.lcensored.clone());
            let rc_v = path.opts.rcensored.clone().or_else(|| spec.global_eq_opts.rcensored.clone());
            let ud_v = path.opts.udepvar.clone().or_else(|| spec.global_eq_opts.udepvar.clone());
            let fl_v = path.opts.failure.clone().or_else(|| spec.global_eq_opts.failure.clone());
            let lt_v = path.opts.ltruncated.clone().or_else(|| spec.global_eq_opts.ltruncated.clone());
            for name in [&exp_v, &off_v, &lc_v, &rc_v, &ud_v, &fl_v, &lt_v].into_iter().flatten() {
                if ds_vars.contains(name) {
                    needed_vars.insert(name.clone());
                }
            }
            // Expand `i.y` for multinomial logit to one equation per non-base outcome!
            let expanded_outcomes: Vec<Option<i64>> =
                if matches!(eff_fam, GsemFamily::Multinomial) && eq_outcome.is_none() {
                    let levels = distinct_int_levels(ds, &lhs_v, &base_rows);
                    let base = path
                        .opts
                        .base_outcome
                        .or(spec.global_eq_opts.base_outcome)
                        .unwrap_or_else(|| {
                            let mut counts: HashMap<i64, usize> = HashMap::new();
                            if let Ok(col) = ds.column_index(&lhs_v) {
                                for &ri in &base_rows {
                                    if let Some(v) = cell_f64(&ds.rows[ri][col]) {
                                        *counts.entry(v.round() as i64).or_default() += 1;
                                    }
                                }
                            }
                            counts
                                .into_iter()
                                .max_by_key(|&(_, c)| c)
                                .map(|(k, _)| k)
                                .unwrap_or(1)
                        });
                    levels
                        .into_iter()
                        .filter(|&lv| lv != base)
                        .map(Some)
                        .collect()
                } else {
                    vec![eq_outcome]
                };
            if path.selector.is_some() {
                return Err(rc_err(
                    198,
                    "path-level group/class selectors (#: ...) are not supported in gsem; use group() or lclass() options",
                ));
            }
            for eff_eq_out in expanded_outcomes {
            let sel_key = eff_eq_out.map(|k| format!("out:{k}")).or_else(|| path.selector.clone());
            let key = (sel_key.clone(), lhs_v.clone());
            if !endog_map.contains_key(&key) {
                // Determine distinct levels for ordinal/multinomial
                let outcome_levels = if matches!(eff_fam, GsemFamily::Ordinal | GsemFamily::Multinomial) {
                    distinct_int_levels(ds, &lhs_v, &base_rows)
                } else {
                    Vec::new()
                };
                let base_outcome = path
                    .opts
                    .base_outcome
                    .or(spec.global_eq_opts.base_outcome)
                    .unwrap_or_else(|| {
                        if matches!(eff_fam, GsemFamily::Multinomial) {
                            // Most frequent category
                            let mut counts: HashMap<i64, usize> = HashMap::new();
                            if let Ok(col) = ds.column_index(&lhs_v) {
                                for &ri in &base_rows {
                                    if let Some(v) = cell_f64(&ds.rows[ri][col]) {
                                        *counts.entry(v.round() as i64).or_default() += 1;
                                    }
                                }
                            }
                            counts
                                .into_iter()
                                .max_by_key(|&(_, c)| c)
                                .map(|(k, _)| k)
                                .unwrap_or(1)
                        } else {
                            outcome_levels.first().copied().unwrap_or(0)
                        }
                    });
                let n_cuts_or_eqs = if matches!(eff_fam, GsemFamily::Ordinal | GsemFamily::Multinomial) {
                    outcome_levels.len().saturating_sub(1)
                } else {
                    0
                };
                endog_order.push(key.clone());
                endog_map.insert(
                    key.clone(),
                    GsemEndogSpec {
                        var: lhs_v.clone(),
                        family: eff_fam.clone(),
                        link: eff_link.clone(),
                        is_latent: false,
                        level: None,
                        rhs_terms: Vec::new(),
                        noconstant: path.opts.noconstant || spec.global_eq_opts.noconstant,
                        exposure: exp_v.clone(),
                        offset: off_v.clone(),
                        lcensored: lc_v.clone(),
                        rcensored: rc_v.clone(),
                        udepvar: ud_v.clone(),
                        failure: fl_v.clone(),
                        ltruncated: lt_v.clone(),
                        aft: path.opts.aft || spec.global_eq_opts.aft,
                        base_outcome,
                        outcome_levels,
                        n_cuts_or_eqs,
                        selector: sel_key,
                    },
                );
            }
            let es = endog_map.get_mut(&key).unwrap();
            for mut t in rhs_expanded.clone() {
                if !matches!(lhs_cns, ParamConstraint::Free) && matches!(t.constraint, ParamConstraint::Free) {
                    t.constraint = lhs_cns.clone();
                }
                if !es.rhs_terms.iter().any(|x| x.label == t.label) {
                    es.rhs_terms.push(t);
                }
            }
            } // end expanded_outcomes loop
        }
    }

    let endog: Vec<GsemEndogSpec> = endog_order
        .iter()
        .map(|k| endog_map.remove(k).unwrap())
        .collect();
    if endog.is_empty() {
        return Err(rc_err(198, "no endogenous equations specified in gsem"));
    }
    for es in &endog {
        if matches!(es.family, GsemFamily::Pointmass) {
            return Err(rc_err(198, "family(pointmass) is not supported in gsem"));
        }
        if matches!(es.family, GsemFamily::Gamma)
            && (es.failure.is_some() || es.ltruncated.is_some())
        {
            return Err(rc_err(
                198,
                "survival family(gamma, failure()) is not supported in gsem",
            ));
        }
        if let GsemFamily::Binomial { trials: Some(ref tvar), .. } = es.family {
            needed_vars.insert(tvar.clone());
        }
    }

    // Apply var(L@1) constraints on latents
    let mut var_overrides: HashMap<String, ParamConstraint> = HashMap::new();
    for vs in &spec.var_specs {
        var_overrides.insert(vs.var.clone(), vs.constraint.clone());
        if let Some(ls) = lat_set.get_mut(&vs.var) {
            ls.var_constraint = vs.constraint.clone();
        }
    }

    let latents: Vec<GsemLatentSpec> = lat_order
        .iter()
        .map(|k| lat_set.remove(k).unwrap())
        .collect();

    // Check LPA unstructured residual covariance option
    let lpa_unstructured = n_classes > 1
        && spec.cov_structures.iter().any(|cs| {
            let t = cs.target.to_ascii_lowercase();
            (t.contains("_oen") || t.contains("_endog"))
                && matches!(cs.structure, CovStructureKind::Unstructured)
        });

    // Extract needed column data into var_data for all base_rows
    let mut var_data: HashMap<String, Vec<Option<f64>>> = HashMap::new();
    for vn in &needed_vars {
        if let Ok(col) = ds.column_index(vn) {
            let vals: Vec<Option<f64>> = base_rows
                .iter()
                .map(|&ri| cell_f64(&ds.rows[ri][col]))
                .collect();
            var_data.insert(vn.clone(), vals);
        }
    }

    // Determine estimation sample (equation-by-equation available cases by default,
    // except Multinomial equations sharing the same outcome must be jointly complete!)
    let n_base = base_rows.len();
    let mut keep_obs = vec![false; n_base];
    let mut eq_nobs: Vec<(String, usize)> = Vec::new();
    let mut mlogit_vars_seen: HashSet<String> = HashSet::new();
    for es in &endog {
        if matches!(es.family, GsemFamily::Multinomial) {
            if !mlogit_vars_seen.insert(es.var.clone()) {
                continue;
            }
            let group_eqs: Vec<&GsemEndogSpec> = endog
                .iter()
                .filter(|e| e.var == es.var && matches!(e.family, GsemFamily::Multinomial))
                .collect();
            let mut cnt = 0usize;
            for i in 0..n_base {
                let has_y = var_data.get(&es.var).and_then(|v| v[i]).is_some();
                if !has_y {
                    continue;
                }
                let all_rhs_ok = group_eqs.iter().all(|ge| {
                    ge.rhs_terms
                        .iter()
                        .filter(|t| !t.is_latent)
                        .all(|t| eval_design_term_obs(t, &var_data, i).is_some())
                });
                if all_rhs_ok {
                    cnt += 1;
                    keep_obs[i] = true;
                }
            }
            eq_nobs.push((es.var.clone(), cnt));
            continue;
        }
        let mut cnt = 0usize;
        for i in 0..n_base {
            let has_y = if es.udepvar.is_some() {
                let yv = var_data.get(&es.var).and_then(|v| v[i]);
                let uv = es.udepvar.as_ref().and_then(|u| var_data.get(u)).and_then(|v| v[i]);
                yv.is_some() || uv.is_some()
            } else {
                var_data.get(&es.var).and_then(|v| v[i]).is_some()
            };
            if !has_y {
                continue;
            }
            let rhs_ok = es
                .rhs_terms
                .iter()
                .filter(|t| !t.is_latent)
                .all(|t| eval_design_term_obs(t, &var_data, i).is_some());
            if rhs_ok {
                cnt += 1;
                keep_obs[i] = true;
            }
        }
        eq_nobs.push((es.var.clone(), cnt));
    }

    // Also validate missing covariates in latent structural terms and class membership terms
    let extra_rhs_ok: Vec<bool> = (0..n_base)
        .map(|i| {
            let lat_ok = latents.iter().all(|ls| {
                ls.rhs_terms
                    .iter()
                    .filter(|t| !t.is_latent)
                    .all(|t| eval_design_term_obs(t, &var_data, i).is_some())
            });
            let cls_ok = class_rhs
                .iter()
                .filter(|t| !t.is_latent)
                .all(|t| eval_design_term_obs(t, &var_data, i).is_some());
            lat_ok && cls_ok
        })
        .collect();
    if spec.listwise {
        for i in 0..n_base {
            if !keep_obs[i] {
                continue;
            }
            if !extra_rhs_ok[i] {
                keep_obs[i] = false;
                continue;
            }
            let all_eq_ok = endog.iter().all(|es| {
                let has_y = if es.udepvar.is_some() {
                    let yv = var_data.get(&es.var).and_then(|v| v[i]);
                    let uv = es.udepvar.as_ref().and_then(|u| var_data.get(u)).and_then(|v| v[i]);
                    yv.is_some() || uv.is_some()
                } else {
                    var_data.get(&es.var).and_then(|v| v[i]).is_some()
                };
                has_y
                    && es
                        .rhs_terms
                        .iter()
                        .filter(|t| !t.is_latent)
                        .all(|t| eval_design_term_obs(t, &var_data, i).is_some())
            });
            if !all_eq_ok {
                keep_obs[i] = false;
            }
        }
    } else {
        for i in 0..n_base {
            if !extra_rhs_ok[i] {
                keep_obs[i] = false;
            }
        }
    }

    let w_col = if svy.is_none() {
        if let Some((kind, ref wvar)) = spec.weight {
            Some((ds.column_index(wvar)?, kind))
        } else {
            None
        }
    } else {
        None
    };
    let c_col = if let SemVce::Cluster(ref cv) = spec.vce {
        Some(ds.column_index(cv)?)
    } else {
        None
    };
    let is_fweight = matches!(w_col, Some((_, crate::regression::WeightKind::FWeight)));
    if let Some((wc, kind)) = w_col {
        for &ri in &base_rows {
            if let Some(w) = cell_f64(&ds.rows[ri][wc]) {
                if w <= 0.0 {
                    return Err(rc_err(402, "negative or zero weights encountered"));
                }
                if matches!(kind, crate::regression::WeightKind::FWeight)
                    && (w - w.round()).abs() > 1e-6
                {
                    return Err(rc_err(401, "may not use noninteger frequency weights"));
                }
            }
        }
    }
    let sample_local: Vec<usize> = (0..n_base)
        .filter(|&i| {
            if !keep_obs[i] {
                return false;
            }
            let ri = base_rows[i];
            if let Some(sd) = svy {
                let w = sd.weights.get(ri).copied().unwrap_or(0.0);
                if !(w > 0.0 && w.is_finite()) {
                    return false;
                }
                if let Some(ref sm) = sd.subpop_mask {
                    if !sm.get(ri).copied().unwrap_or(false) {
                        return false;
                    }
                }
            } else if let Some((wc, _)) = w_col {
                if cell_f64(&ds.rows[ri][wc]).is_none() {
                    return false;
                }
            }
            if let Some(cc) = c_col {
                if cell_f64(&ds.rows[ri][cc]).is_none() {
                    return false;
                }
            }
            true
        })
        .collect();
    let sample_indices: Vec<usize> = sample_local.iter().map(|&i| base_rows[i]).collect();
    let n_obs = sample_indices.len();
    if n_obs == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    let mut obs_weights: Vec<f64> = if let Some(sd) = svy {
        sample_indices
            .iter()
            .map(|&ri| sd.weights.get(ri).copied().unwrap_or(1.0))
            .collect()
    } else if let Some((wc, kind)) = w_col {
        let mut ws: Vec<f64> = sample_indices
            .iter()
            .map(|&ri| cell_f64(&ds.rows[ri][wc]).unwrap_or(1.0))
            .collect();
        if matches!(kind, crate::regression::WeightKind::AWeight) {
            let wsum: f64 = ws.iter().sum();
            if wsum > 0.0 {
                let scale = n_obs as f64 / wsum;
                for w in &mut ws {
                    *w *= scale;
                }
            }
        }
        ws
    } else {
        vec![1.0; n_obs]
    };
    let obs_clusters: Vec<i64> = if let Some(cc) = c_col {
        sample_indices
            .iter()
            .map(|&ri| cell_f64(&ds.rows[ri][cc]).map(|v| v.round() as i64).unwrap_or(0))
            .collect()
    } else {
        (0..n_obs).map(|i| i as i64).collect()
    };
    let n_clust = if c_col.is_some() {
        let set: HashSet<i64> = obs_clusters.iter().copied().collect();
        Some(set.len())
    } else {
        None
    };
    // Ensure finite weights
    for w in &mut obs_weights {
        if !w.is_finite() || *w <= 0.0 {
            *w = 1.0;
        }
    }
    let mut e_sample = vec![false; n_all];
    for &ri in &sample_indices {
        e_sample[ri] = true;
    }

    // Compact var_data to estimation sample indices
    let mut compact_data: HashMap<String, Vec<Option<f64>>> = HashMap::new();
    for (k, v) in &var_data {
        compact_data.insert(k.clone(), sample_local.iter().map(|&i| v[i]).collect());
    }

    // Build parameter vector, constraints, and starting values
    let (params, mut init_theta, cns_labels, param_map, cov_pairs, cov_indices) =
        build_gsem_params(
            &endog,
            &latents,
            &spec,
            &group_var,
            &group_levels,
            &lclass_name,
            n_classes,
            &class_rhs,
            &var_overrides,
            lpa_unstructured,
            &compact_data,
            n_obs,
        );

    // Check for any user `lclass` startvalues(classid ...)
    let mut user_classid: Option<Vec<usize>> = None;
    if n_classes > 1 && spec.startvalues.method == "classid" {
        if let Some(ref cid_v) = spec.startvalues.classid_var {
            if let Ok(col) = ds.column_index(cid_v) {
                let ids: Vec<usize> = sample_indices
                    .iter()
                    .map(|&ri| {
                        cell_f64(&ds.rows[ri][col])
                            .map(|v| (v.round() as usize).clamp(1, n_classes) - 1)
                            .unwrap_or(0)
                    })
                    .collect();
                user_classid = Some(ids);
            }
        }
    }

    // Build reparameterization theta = T * free + c (supporting user constraints() and from())
    let p_tuples: Vec<(String, String, String)> = params
        .iter()
        .map(|p| (p.name.clone(), p.eq.clone(), p.col.clone()))
        .collect();
    let p_names: Vec<String> = params.iter().map(|p| p.name.clone()).collect();
    let extra_cns = if !raw_constraints.is_empty() {
        crate::sem::linear_engine::parse_user_constraints_by_names(raw_constraints, &p_tuples)?
    } else {
        Vec::new()
    };
    let fixed_flags: Vec<(bool, Option<f64>, Option<String>)> = params
        .iter()
        .enumerate()
        .map(|(i, p)| (p.is_fixed, p.fixed_val, cns_labels[i].clone()))
        .collect();
    let (t_mat, c_vec, mut free_theta, cns_mat) = if !extra_cns.is_empty() {
        crate::sem::linear_engine::build_reparam_from_extra(
            params.len(),
            &fixed_flags,
            &init_theta,
            &extra_cns,
        )
    } else {
        let (t, c, f) = build_simple_reparam(&params, &cns_labels, &init_theta);
        (t, c, f, Vec::new())
    };

    let int_pts = if matches!(spec.intmethod, crate::sem::IntMethod::Laplace) {
        1
    } else {
        spec.intpoints.unwrap_or(7).clamp(3, 31)
    };
    let (gh_nodes, gh_weights) = if int_pts == 1 {
        (vec![0.0], vec![1.0])
    } else {
        gauss_hermite_standard_normal(int_pts)
    };
    // Use 7 mean-variance adaptive points for 1D continuous latent models by default (matches Stata 19 mvaghermite)
    let (gh1_nodes, gh1_weights) = (gh_nodes.clone(), gh_weights.clone());

    // Build per-observation group index
    let obs_group: Vec<usize> = if let Some(ref gv) = group_var {
        let gv_d = &compact_data[gv];
        (0..n_obs)
            .map(|i| {
                let v = gv_d[i].map(|x| x.round() as i64).unwrap_or(group_levels[0]);
                group_levels.iter().position(|&g| g == v).unwrap_or(0)
            })
            .collect()
    } else {
        vec![0; n_obs]
    };

    // Detect multilevel structure
    let has_latents = !latents.is_empty();
    let max_level_parts = latents.iter().map(|l| l.level_parts.len()).max().unwrap_or(0);
    let distinct_lvl1_vars: HashSet<String> = latents
        .iter()
        .filter(|l| l.level_parts.len() == 1)
        .map(|l| l.level_parts[0].clone())
        .collect();
    let is_crossed = distinct_lvl1_vars.len() >= 2;
    let is_three_level = latents.len() >= 2 && max_level_parts >= 2;

    // Smart starting values for latent class models (spread class intercepts!)
    if n_classes > 1 {
        apply_lclass_init(
            &endog,
            &params,
            &mut init_theta,
            n_classes,
            &compact_data,
            n_obs,
            &user_classid,
        );
    }
    if let Some(ref from_s) = spec.from_spec {
        crate::sem::linear_engine::apply_from_spec_by_names(
            from_s,
            &p_names,
            &mut init_theta,
            &lookup_mat,
        );
    }
    if n_classes > 1 || spec.from_spec.is_some() {
        let (_, _, f2) = if !extra_cns.is_empty() {
            let (t2, c2, f2, _) = crate::sem::linear_engine::build_reparam_from_extra(
                params.len(),
                &fixed_flags,
                &init_theta,
                &extra_cns,
            );
            (t2, c2, f2)
        } else {
            build_simple_reparam(&params, &cns_labels, &init_theta)
        };
        free_theta = f2;
    }

    // Compile flat arrays once before optimization (eliminates HashMap/String overhead in hot loops)
    let mut compiled = compile_gsem(
        &endog,
        &latents,
        &params,
        &obs_group,
        &obs_weights,
        n_groups,
        n_classes,
        &class_rhs,
        &compact_data,
        n_obs,
        lpa_unstructured,
        &cov_indices,
        &param_map,
    );

    // Check if 2-level nested latents: one cluster-level latent M1[g] + one obs-level latent MathAb (Example 30g)
    let is_obs_plus_cluster = latents.len() == 2
        && latents.iter().any(|l| l.level_parts.is_empty())
        && latents.iter().any(|l| l.level_parts.len() == 1);

    // Check if all equations are uncensored Gaussian (enables exact Woodbury marginal LL!)
    let all_gauss_uncensored = has_latents
        && !is_crossed
        && !is_three_level
        && !is_obs_plus_cluster
        && n_classes == 1
        && endog.iter().all(|es| {
            matches!(es.family, GsemFamily::Gaussian)
                && matches!(es.link, GsemLink::Identity)
                && es.lcensored.is_none()
                && es.rcensored.is_none()
                && es.udepvar.is_none()
        });

    // Reject unsupported crossed random-effects specifications (non-Gaussian, censored,
    // multi-equation, multi-group, non-unit loadings, weights, or non-OIM VCE).
    if is_crossed {
        let non_unit_w = obs_weights.iter().any(|&w| (w - 1.0).abs() > 1e-12);
        if non_unit_w
            || svy.is_some()
            || matches!(spec.vce, SemVce::Robust | SemVce::Cluster(_) | SemVce::Opg)
        {
            return Err(rc_err(
                198,
                "weights and non-OIM VCE are not supported for crossed random-effects gsem models",
            ));
        }
        let unit_loadings = endog.len() == 1
            && endog[0].rhs_terms.iter().filter(|t| t.is_latent).all(|t| {
                t.factor_conditions.is_empty()
                    && t.cont_vars.is_empty()
                    && params.iter().any(|pm| {
                        !pm.is_aux
                            && pm.target_var == endog[0].var
                            && (pm.col == t.label || pm.col.ends_with(&format!("#{}", t.label)))
                            && pm.is_fixed
                            && pm.fixed_val.is_some_and(|v| (v - 1.0).abs() < 1e-12)
                    })
            });
        if endog.len() != 1
            || n_groups != 1
            || n_classes != 1
            || latents.len() != 2
            || !matches!(endog[0].family, GsemFamily::Gaussian)
            || !matches!(endog[0].link, GsemLink::Identity)
            || endog[0].lcensored.is_some()
            || endog[0].rcensored.is_some()
            || endog[0].udepvar.is_some()
            || !unit_loadings
        {
            return Err(rc_err(
                198,
                "crossed random-effects gsem currently supports only single-equation, single-group uncensored Gaussian random-intercept models",
            ));
        }
    }
    // Reject observed Gaussian error covariances combined with continuous latent variables
    if !latents.is_empty() && !spec.cov_specs.is_empty() {
        let is_obs_gauss = |v: &str| {
            endog
                .iter()
                .any(|e| e.var == v && matches!(e.family, GsemFamily::Gaussian))
        };
        for cs in &spec.cov_specs {
            let b1 = cs.var1.strip_prefix("e.").unwrap_or(&cs.var1);
            let b2 = cs.var2.strip_prefix("e.").unwrap_or(&cs.var2);
            if b1 != b2
                && !latents.iter().any(|l| l.full_name == b1)
                && !latents.iter().any(|l| l.full_name == b2)
                && is_obs_gauss(b1)
                && is_obs_gauss(b2)
            {
                return Err(rc_err(
                    198,
                    "cov(e.y1*e.y2) between observed Gaussian outcomes is not supported with continuous latent variables",
                ));
            }
        }
    }
    let _ = is_fweight;

    // Build evaluation closure
    let eval_ll = |ft: &[f64]| -> Option<f64> {
        let th = expand_theta(&t_mat, &c_vec, ft);
        let ll = if n_classes > 1 {
            eval_gsem_lclass_ll(&compiled, &endog, &th)
        } else if !has_latents {
            eval_gsem_fixed_ll(&compiled, &endog, &th)
        } else if is_three_level {
            eval_gsem_3level_ll(&compiled, &endog, &latents, &th, &gh_nodes, &gh_weights, &param_map)
        } else if is_obs_plus_cluster {
            eval_gsem_obs_plus_cluster_ll(&compiled, &endog, &latents, &th, &gh_nodes, &gh_weights)
        } else if is_crossed {
            eval_gsem_crossed_laplace_ll(&endog, &latents, &params, &th, &compact_data, n_obs, &param_map)
        } else if all_gauss_uncensored {
            eval_gsem_gaussian_woodbury_ll(&compiled, &endog, &latents, &th)
        } else if latents.len() == 1 {
            eval_gsem_latent_ll(&compiled, &endog, &latents, &th, &gh1_nodes, &gh1_weights)
        } else {
            eval_gsem_latent_ll(&compiled, &endog, &latents, &th, &gh_nodes, &gh_weights)
        };
        if ll.is_finite() { Some(ll) } else { None }
    };

    let nf = free_theta.len();
    // Diagonal parameter scaling so BFGS & finite-diff Hessian operate on O(1) coordinates
    let p_scales: Vec<f64> = (0..nf)
        .map(|fi| {
            let v = free_theta[fi].abs();
            if v > 1.0 {
                return v;
            }
            // For fixed-effects slopes initialized at 0, scale by 1 / RMS(product of continuous covariates)
            if let Some(pi) = (0..params.len()).find(|&i| (t_mat[i][fi] - 1.0).abs() < 1e-12) {
                let pm = &params[pi];
                if !pm.is_cons && !pm.is_aux {
                    let cont_cols: Vec<&Vec<Option<f64>>> = pm
                        .col
                        .split('#')
                        .filter_map(|seg| {
                            let s = seg.trim();
                            // Skip factor-level indicators like `1.C`, `1bn.drug`, `2.race`
                            if s.chars().next().map(|c| c.is_ascii_digit()).unwrap_or(false) {
                                return None;
                            }
                            let name = s.strip_prefix("c.").unwrap_or(s);
                            compact_data.get(name)
                        })
                        .collect();
                    if !cont_cols.is_empty() {
                        let mut s2 = 0.0;
                        let mut cnt = 0.0;
                        for i in 0..n_obs {
                            let mut prod = 1.0;
                            let mut ok = true;
                            for col in &cont_cols {
                                if let Some(x) = col[i] {
                                    prod *= x;
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok {
                                s2 += prod * prod;
                                cnt += 1.0;
                            }
                        }
                        if cnt > 0.0 {
                            let rms = (s2 / cnt).sqrt();
                            if rms > 2.0 {
                                return 1.0 / rms;
                            }
                        }
                    }
                }
            }
            1.0
        })
        .collect();
    let eval_u = |u: &[f64]| -> Option<f64> {
        let ft: Vec<f64> = (0..nf).map(|fi| u[fi] * p_scales[fi]).collect();
        eval_ll(&ft)
    };
    let u0: Vec<f64> = (0..nf).map(|fi| free_theta[fi] / p_scales[fi]).collect();

    let max_iter = if spec.noestimate { 0 } else { spec.iterate.unwrap_or(250) };
    let tol = spec.tolerance.unwrap_or(1e-6);

    // Check if 1D continuous latent requiring MV-AGHQ (exact Stata 19 outer-adaptive fixed-(mu, sd))
    let is_1d_mvagh = has_latents
        && !is_crossed
        && !is_three_level
        && !is_obs_plus_cluster
        && !all_gauss_uncensored
        && n_classes == 1
        && latents.len() == 1
        && !matches!(spec.intmethod, crate::sem::IntMethod::Ghermite);

    // Optimize via preconditioned BFGS + NR polish (with multi-start for latent class randomid).
    // For 1D continuous latent models, follow BFGS with Stata 19 fixed-point MV-AGHQ Newton polish
    // (recomputing (mu, sd) at every step and holding (mu, sd) fixed for g, H, and final OIM VCE).
    let mut final_1d_ms: Option<(Vec<f64>, Vec<f64>)> = None;
    let (opt_u, ll_opt, iterations, converged) = if spec.noestimate {
        if is_1d_mvagh {
            if let Some((mus, sds)) =
                compute_1d_mvaghermite_nodes(&compiled, &endog, &init_theta, &gh1_nodes, &gh1_weights)
            {
                let ll = eval_gsem_1d_fixed_ms_ll(
                    &compiled,
                    &endog,
                    &init_theta,
                    &gh1_nodes,
                    &gh1_weights,
                    &mus,
                    &sds,
                );
                final_1d_ms = Some((mus, sds));
                (u0.clone(), ll, 0, true)
            } else {
                (u0.clone(), eval_u(&u0).unwrap_or(f64::NAN), 0, true)
            }
        } else {
            (u0.clone(), eval_u(&u0).unwrap_or(f64::NAN), 0, true)
        }
    } else if is_1d_mvagh {
        let has_gauss_1d = endog.iter().any(|e| matches!(e.family, GsemFamily::Gaussian));
        let (mut u, mut cur_ll, mut total_iters, mut conv) = if has_gauss_1d {
            maximize_bfgs(&eval_u, &u0, max_iter, tol)
        } else {
            (u0.clone(), eval_u(&u0).unwrap_or(f64::NEG_INFINITY), 0, false)
        };
        // Fixed-point MV-AGHQ Newton-Raphson (matches Stata 19 exact point estimates & OIM SEs).
        // For pure non-Gaussian 1D latent models, run directly from u0 (prevents moving-(mu,sd) drift
        // under near-separation such as x4 in Example 27g).
        let is_var_free: Vec<bool> = (0..nf)
            .map(|fi| (0..params.len()).any(|pi| params[pi].is_var && (t_mat[pi][fi] - 1.0).abs() < 1e-12))
            .collect();
        let nr_iters = if has_gauss_1d { 20 } else { 40.min(max_iter.max(1)) };
        let mut prev_max_g = f64::INFINITY;
        for _ in 0..nr_iters {
            if nf == 0 {
                break;
            }
            let ft_cur: Vec<f64> = (0..nf).map(|fi| u[fi] * p_scales[fi]).collect();
            let th_cur = expand_theta(&t_mat, &c_vec, &ft_cur);
            let Some((mus, sds)) =
                compute_1d_mvaghermite_nodes(&compiled, &endog, &th_cur, &gh1_nodes, &gh1_weights)
            else {
                break;
            };
            let eval_u_fixed = |uu: &[f64]| -> Option<f64> {
                let ft: Vec<f64> = (0..nf).map(|fi| uu[fi] * p_scales[fi]).collect();
                let th = expand_theta(&t_mat, &c_vec, &ft);
                let ll = eval_gsem_1d_fixed_ms_ll(
                    &compiled,
                    &endog,
                    &th,
                    &gh1_nodes,
                    &gh1_weights,
                    &mus,
                    &sds,
                );
                if ll.is_finite() { Some(ll) } else { None }
            };
            let Some(f0) = eval_u_fixed(&u) else { break };
            let steps: Vec<f64> = (0..nf).map(|i| 1e-4 * u[i].abs().max(1.0)).collect();
            let mut g = vec![0.0; nf];
            let mut xp = u.clone();
            let mut ok_g = true;
            for i in 0..nf {
                let hi = steps[i];
                xp[i] = u[i] + hi;
                let fp = eval_u_fixed(&xp);
                xp[i] = u[i] - hi;
                let fm = eval_u_fixed(&xp);
                xp[i] = u[i];
                match (fp, fm) {
                    (Some(fp), Some(fm)) => g[i] = (fp - fm) / (2.0 * hi),
                    _ => {
                        ok_g = false;
                        break;
                    }
                }
            }
            if !ok_g {
                break;
            }
            let max_g = g.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
            if max_g < 1e-4 {
                conv = true;
                cur_ll = f0;
                final_1d_ms = Some((mus, sds));
                break;
            }
            if has_gauss_1d && max_g > prev_max_g * 1.5 && prev_max_g.is_finite() {
                break;
            }
            prev_max_g = max_g;
            let mut h = vec![vec![0.0; nf]; nf];
            for i in 0..nf {
                let hi = steps[i];
                xp[i] = u[i] + hi;
                let fp = eval_u_fixed(&xp);
                xp[i] = u[i] - hi;
                let fm = eval_u_fixed(&xp);
                xp[i] = u[i];
                if let (Some(fp), Some(fm)) = (fp, fm) {
                    h[i][i] = -(fp - 2.0 * f0 + fm) / (hi * hi);
                }
                for j in (i + 1)..nf {
                    let hj = steps[j];
                    xp[i] = u[i] + hi;
                    xp[j] = u[j] + hj;
                    let fpp = eval_u_fixed(&xp);
                    xp[j] = u[j] - hj;
                    let fpm = eval_u_fixed(&xp);
                    xp[i] = u[i] - hi;
                    let fmm = eval_u_fixed(&xp);
                    xp[j] = u[j] + hj;
                    let fmp = eval_u_fixed(&xp);
                    xp[i] = u[i];
                    xp[j] = u[j];
                    if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) = (fpp, fpm, fmp, fmm) {
                        let d2 = -(fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                        h[i][j] = d2;
                        h[j][i] = d2;
                    }
                }
            }
            let d_scale: Vec<f64> = (0..nf)
                .map(|i| 1.0 / h[i][i].abs().sqrt().max(1e-12))
                .collect();
            let mut hs = vec![vec![0.0; nf]; nf];
            for i in 0..nf {
                for j in 0..nf {
                    hs[i][j] = h[i][j] * d_scale[i] * d_scale[j];
                }
            }
            let mut hinv_s = None;
            let mut damp = 0.0;
            for _ in 0..10 {
                let mut hd = hs.clone();
                if damp > 0.0 {
                    for i in 0..nf {
                        hd[i][i] += damp * hd[i][i].abs().max(1.0);
                    }
                }
                if let Some((inv, _)) = spd_inv_logdet(&hd) {
                    hinv_s = Some(inv);
                    break;
                }
                damp = if damp == 0.0 { 1e-6 } else { damp * 10.0 };
            }
            let Some(hinv_s) = hinv_s else {
                break;
            };
            let gs: Vec<f64> = (0..nf).map(|i| d_scale[i] * g[i]).collect();
            let mut step = vec![0.0; nf];
            for i in 0..nf {
                let mut s = 0.0;
                for j in 0..nf {
                    s += hinv_s[i][j] * gs[j];
                }
                step[i] = d_scale[i] * s;
            }
            let max_s = step.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
            if !max_s.is_finite() || max_s == 0.0 {
                break;
            }
            let mut sc = (2.0 / max_s).min(1.0);
            let mut accepted = false;
            for _ in 0..10 {
                let mut cand = u.clone();
                let mut ok_var = true;
                for i in 0..nf {
                    cand[i] += sc * step[i];
                    if is_var_free[i] && cand[i] * p_scales[i] <= 1e-4 {
                        ok_var = false;
                        break;
                    }
                }
                if ok_var && eval_u_fixed(&cand).is_some() {
                    u = cand;
                    total_iters += 1;
                    accepted = true;
                    break;
                }
                sc *= 0.5;
            }
            if !accepted {
                break;
            }
            cur_ll = f0;
            final_1d_ms = Some((mus, sds));
        }
        // Refresh (mu, sd) once more at final theta for exact Stata 19 LL and fixed-(mu, sd) OIM VCE
        let ft_fin: Vec<f64> = (0..nf).map(|fi| u[fi] * p_scales[fi]).collect();
        let th_fin = expand_theta(&t_mat, &c_vec, &ft_fin);
        if let Some((mus, sds)) =
            compute_1d_mvaghermite_nodes(&compiled, &endog, &th_fin, &gh1_nodes, &gh1_weights)
        {
            let ll_fin = eval_gsem_1d_fixed_ms_ll(
                &compiled,
                &endog,
                &th_fin,
                &gh1_nodes,
                &gh1_weights,
                &mus,
                &sds,
            );
            if ll_fin.is_finite() {
                cur_ll = ll_fin;
            }
            final_1d_ms = Some((mus, sds));
        }
        (u, cur_ll, total_iters, conv)
    } else if n_classes > 1 && spec.startvalues.method == "randomid" {
        let draws = spec.startvalues.draws.unwrap_or(5).clamp(5, 10);
        let mut rng = spec.startvalues.seed.unwrap_or(15) ^ 0x9E3779B97F4A7C15;
        let next_u = |s: &mut u64| -> f64 {
            *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (((*s >> 33) as f64) / (u32::MAX as f64)) - 0.5
        };
        let em_tol = spec.emopts.tolerance.unwrap_or(tol);
        let screen_iters = spec.emopts.iterate.unwrap_or(max_iter.min(120));
        let mut best = maximize_bfgs_with_polish(&eval_u, &u0, screen_iters, em_tol, 0);
        for _ in 1..draws {
            let mut ui = u0.clone();
            for (fi, v) in ui.iter_mut().enumerate() {
                if v.abs() > 0.0 || fi < nf {
                    *v += 1.2 * next_u(&mut rng);
                }
            }
            let cand = maximize_bfgs_with_polish(&eval_u, &ui, screen_iters, em_tol, 0);
            if cand.1.is_finite() && (!best.1.is_finite() || cand.1 > best.1) {
                best = cand;
            }
        }
        let win_polish = if nf <= 25 { 25 } else { 0 };
        maximize_bfgs_with_polish(&eval_u, &best.0, max_iter, tol, win_polish)
    } else {
        maximize_bfgs(&eval_u, &u0, max_iter, tol)
    };
    let opt_free: Vec<f64> = (0..nf).map(|fi| opt_u[fi] * p_scales[fi]).collect();
    let theta = expand_theta(&t_mat, &c_vec, &opt_free);

    // Compute VCE (OIM via finite-difference negative Hessian in preconditioned space)
    let eval_u_vce = |u: &[f64]| -> Option<f64> {
        if let Some((ref mus, ref sds)) = final_1d_ms {
            let ft: Vec<f64> = (0..nf).map(|fi| u[fi] * p_scales[fi]).collect();
            let th = expand_theta(&t_mat, &c_vec, &ft);
            let ll = eval_gsem_1d_fixed_ms_ll(
                &compiled,
                &endog,
                &th,
                &gh1_nodes,
                &gh1_weights,
                mus,
                sds,
            );
            if ll.is_finite() { Some(ll) } else { None }
        } else {
            eval_u(u)
        }
    };
    let m = params.len();
    let v_free = if nf > 0 && !spec.noestimate {
        let mut h = vec![vec![0.0; nf]; nf];
        let f0 = eval_u_vce(&opt_u).unwrap_or(ll_opt);
        let steps: Vec<f64> = (0..nf).map(|i| 1e-4 * opt_u[i].abs().max(1.0)).collect();
        let mut xp = opt_u.clone();
        for i in 0..nf {
            let hi = steps[i];
            xp[i] = opt_u[i] + hi;
            let fp = eval_u_vce(&xp);
            xp[i] = opt_u[i] - hi;
            let fm = eval_u_vce(&xp);
            xp[i] = opt_u[i];
            if let (Some(fp), Some(fm)) = (fp, fm) {
                h[i][i] = -(fp - 2.0 * f0 + fm) / (hi * hi);
            }
            for j in (i + 1)..nf {
                let hj = steps[j];
                xp[i] = opt_u[i] + hi;
                xp[j] = opt_u[j] + hj;
                let fpp = eval_u_vce(&xp);
                xp[j] = opt_u[j] - hj;
                let fpm = eval_u_vce(&xp);
                xp[i] = opt_u[i] - hi;
                let fmm = eval_u_vce(&xp);
                xp[j] = opt_u[j] + hj;
                let fmp = eval_u_vce(&xp);
                xp[i] = opt_u[i];
                xp[j] = opt_u[j];
                if let (Some(fpp), Some(fpm), Some(fmp), Some(fmm)) = (fpp, fpm, fmp, fmm) {
                    let d2 = -(fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                    h[i][j] = d2;
                    h[j][i] = d2;
                }
            }
        }
        // Scaled inversion in u-space, then transform back by p_scales
        let mut d = vec![1.0; nf];
        for i in 0..nf {
            d[i] = if h[i][i].abs() > 1e-30 {
                1.0 / h[i][i].abs().sqrt()
            } else {
                1.0
            };
        }
        let mut hs = vec![vec![0.0; nf]; nf];
        for i in 0..nf {
            for j in 0..nf {
                hs[i][j] = h[i][j] * d[i] * d[j];
            }
        }
        let inv_u = invert_matrix(&hs)
            .ok()
            .map(|inv_s| {
                let mut v = vec![vec![0.0; nf]; nf];
                for i in 0..nf {
                    for j in 0..nf {
                        v[i][j] = inv_s[i][j] * d[i] * d[j];
                    }
                }
                v
            })
            .unwrap_or_else(|| {
                let mut hd = hs.clone();
                for i in 0..nf {
                    hd[i][i] += 1e-5 * hd[i][i].abs().max(1.0);
                }
                invert_matrix(&hd)
                    .ok()
                    .map(|inv_s| {
                        let mut v = vec![vec![0.0; nf]; nf];
                        for i in 0..nf {
                            for j in 0..nf {
                                v[i][j] = inv_s[i][j] * d[i] * d[j];
                            }
                        }
                        v
                    })
                    .unwrap_or_else(|| vec![vec![0.0; nf]; nf])
            });
        let mut vf = vec![vec![0.0; nf]; nf];
        for i in 0..nf {
            for j in 0..nf {
                vf[i][j] = inv_u[i][j] * (p_scales[i] * p_scales[j]);
            }
        }
        vf
    } else {
        vec![vec![0.0; nf]; nf]
    };

    // Map V_oim = T * V_free_oim * T'
    let v_free_oim = v_free;
    let a_inv_free = v_free_oim.clone();
    let v_modelbased = {
        let mut vm = vec![vec![0.0; m]; m];
        if nf > 0 {
            let mut tv = vec![vec![0.0; nf]; m];
            for i in 0..m {
                for j in 0..nf {
                    let mut s = 0.0;
                    for k in 0..nf {
                        s += t_mat[i][k] * v_free_oim[k][j];
                    }
                    tv[i][j] = s;
                }
            }
            for i in 0..m {
                for j in 0..m {
                    let mut s = 0.0;
                    for k in 0..nf {
                        s += tv[i][k] * t_mat[j][k];
                    }
                    vm[i][j] = s;
                }
            }
        }
        vm
    };

    // Full-space gradient at optimum
    let gradient = if spec.noestimate || m == 0 {
        vec![0.0; m]
    } else {
        let mut g_full = vec![0.0; m];
        if nf > 0 {
            let mut g_free = vec![0.0; nf];
            let mut up = opt_u.clone();
            for i in 0..nf {
                let hi = 1e-5 * opt_u[i].abs().max(1.0);
                up[i] = opt_u[i] + hi;
                let fp = eval_u_vce(&up).unwrap_or(ll_opt);
                up[i] = opt_u[i] - hi;
                let fm = eval_u_vce(&up).unwrap_or(ll_opt);
                up[i] = opt_u[i];
                g_free[i] = ((fp - fm) / (2.0 * hi)) / p_scales[i];
            }
            for i in 0..m {
                let mut s = 0.0;
                for fi in 0..nf {
                    s += t_mat[i][fi] * g_free[fi];
                }
                g_full[i] = s;
            }
        }
        g_full
    };

    // Per-observation unweighted free-parameter scores (needed for opg/robust/cluster/svy and Imhof lcstats)
    let need_scores = !spec.noestimate
        && nf > 0
        && (svy.is_some()
            || matches!(spec.vce, SemVce::Opg | SemVce::Robust | SemVce::Cluster(_))
            || lclass_name.is_some());
    let obs_scores_free: Vec<Vec<f64>> = if need_scores && (!has_latents || n_classes > 1) {
        let mut scores = vec![vec![0.0; nf]; n_obs];
        let mut fp = opt_free.clone();
        for fi in 0..nf {
            let hi = 1e-5 * opt_free[fi].abs().max(1.0);
            fp[fi] = opt_free[fi] + hi;
            let thp = expand_theta(&t_mat, &c_vec, &fp);
            fp[fi] = opt_free[fi] - hi;
            let thm = expand_theta(&t_mat, &c_vec, &fp);
            fp[fi] = opt_free[fi];
            let lp = if n_classes > 1 {
                eval_gsem_lclass_obs_ll(&compiled, &endog, &thp)
            } else {
                eval_gsem_fixed_obs_ll(&compiled, &endog, &thp)
            };
            let lm = if n_classes > 1 {
                eval_gsem_lclass_obs_ll(&compiled, &endog, &thm)
            } else {
                eval_gsem_fixed_obs_ll(&compiled, &endog, &thm)
            };
            let inv_2h = 0.5 / hi;
            for i in 0..n_obs {
                let d = (lp[i] - lm[i]) * inv_2h;
                if d.is_finite() {
                    scores[i][fi] = d;
                }
            }
        }
        scores
    } else if need_scores && has_latents && n_classes == 1 && !is_crossed && !is_three_level {
        // Compute unweighted per-cluster scores by temporarily substituting unit weights
        // and each cluster one at a time, placing the score on the cluster's first row.
        let mut scores = vec![vec![0.0; nf]; n_obs];
        let saved_clusters = std::mem::take(&mut compiled.clusters);
        let saved_weights = std::mem::replace(&mut compiled.obs_weights, vec![1.0; n_obs]);
        let mut fp = opt_free.clone();
        for (ci, (ckey, crows)) in saved_clusters.iter().enumerate() {
            let Some(&first_row) = crows.first() else { continue };
            compiled.clusters = vec![(ckey.clone(), crows.clone())];
            for fi in 0..nf {
                let hi = 1e-5 * opt_free[fi].abs().max(1.0);
                fp[fi] = opt_free[fi] + hi;
                let thp = expand_theta(&t_mat, &c_vec, &fp);
                fp[fi] = opt_free[fi] - hi;
                let thm = expand_theta(&t_mat, &c_vec, &fp);
                fp[fi] = opt_free[fi];
                let eval_one = |th: &[f64]| -> f64 {
                    if is_obs_plus_cluster {
                        eval_gsem_obs_plus_cluster_ll(&compiled, &endog, &latents, th, &gh_nodes, &gh_weights)
                    } else if all_gauss_uncensored {
                        eval_gsem_gaussian_woodbury_ll(&compiled, &endog, &latents, th)
                    } else if let Some((ref mus, ref sds)) = final_1d_ms {
                        eval_gsem_1d_fixed_ms_ll(
                            &compiled,
                            &endog,
                            th,
                            &gh1_nodes,
                            &gh1_weights,
                            &mus[ci..=ci],
                            &sds[ci..=ci],
                        )
                    } else if latents.len() == 1 {
                        eval_gsem_latent_ll(&compiled, &endog, &latents, th, &gh1_nodes, &gh1_weights)
                    } else {
                        eval_gsem_latent_ll(&compiled, &endog, &latents, th, &gh_nodes, &gh_weights)
                    }
                };
                let d = (eval_one(&thp) - eval_one(&thm)) * (0.5 / hi);
                if d.is_finite() {
                    scores[first_row][fi] = d;
                }
            }
        }
        compiled.clusters = saved_clusters;
        compiled.obs_weights = saved_weights;
        scores
    } else if need_scores && is_three_level && n_classes == 1 {
        let mut scores = vec![vec![0.0; nf]; n_obs];
        let mut fp = opt_free.clone();
        if !compiled.tree_3level.is_empty() {
            let saved_tree = std::mem::take(&mut compiled.tree_3level);
            for subs in &saved_tree {
                let Some(&first_row) = subs.first().and_then(|r| r.first()) else {
                    continue;
                };
                compiled.tree_3level = vec![subs.clone()];
                for fi in 0..nf {
                    let hi = 1e-5 * opt_free[fi].abs().max(1.0);
                    fp[fi] = opt_free[fi] + hi;
                    let thp = expand_theta(&t_mat, &c_vec, &fp);
                    fp[fi] = opt_free[fi] - hi;
                    let thm = expand_theta(&t_mat, &c_vec, &fp);
                    fp[fi] = opt_free[fi];
                    let lp = eval_gsem_3level_ll(&compiled, &endog, &latents, &thp, &gh_nodes, &gh_weights, &param_map);
                    let lm = eval_gsem_3level_ll(&compiled, &endog, &latents, &thm, &gh_nodes, &gh_weights, &param_map);
                    let d = (lp - lm) * (0.5 / hi);
                    if d.is_finite() {
                        let w_fr = obs_weights[first_row];
                        scores[first_row][fi] = if w_fr.abs() > 1e-12 { d / w_fr } else { d };
                    }
                }
            }
            compiled.tree_3level = saved_tree;
        } else {
            let saved_clusters = std::mem::take(&mut compiled.clusters);
            for (ckey, crows) in &saved_clusters {
                let Some(&first_row) = crows.first() else {
                    continue;
                };
                compiled.clusters = vec![(ckey.clone(), crows.clone())];
                for fi in 0..nf {
                    let hi = 1e-5 * opt_free[fi].abs().max(1.0);
                    fp[fi] = opt_free[fi] + hi;
                    let thp = expand_theta(&t_mat, &c_vec, &fp);
                    fp[fi] = opt_free[fi] - hi;
                    let thm = expand_theta(&t_mat, &c_vec, &fp);
                    fp[fi] = opt_free[fi];
                    let lp = eval_gsem_3level_ll(&compiled, &endog, &latents, &thp, &gh_nodes, &gh_weights, &param_map);
                    let lm = eval_gsem_3level_ll(&compiled, &endog, &latents, &thm, &gh_nodes, &gh_weights, &param_map);
                    let d = (lp - lm) * (0.5 / hi);
                    if d.is_finite() {
                        let w_fr = obs_weights[first_row];
                        scores[first_row][fi] = if w_fr.abs() > 1e-12 { d / w_fr } else { d };
                    }
                }
            }
            compiled.clusters = saved_clusters;
        }
        scores
    } else {
        Vec::new()
    };

    let v_free_final = if !obs_scores_free.is_empty() && nf > 0 {
        let w_scores: Vec<Vec<f64>> = (0..n_obs)
            .map(|i| {
                let wi = obs_weights[i];
                obs_scores_free[i].iter().map(|&s| s * wi).collect()
            })
            .collect();
        if let Some(sd) = svy {
            let strata: Vec<i64> = sample_indices
                .iter()
                .map(|&ri| sd.strata_ids.get(ri).copied().unwrap_or(1))
                .collect();
            let psus: Vec<i64> = sample_indices
                .iter()
                .map(|&ri| sd.psu_ids.get(ri).copied().unwrap_or(ri as i64))
                .collect();
            crate::sem::compute_svy_linearized_vce(
                &v_free_oim,
                &w_scores,
                &strata,
                &psus,
                &sd.design_psus,
            )
        } else {
            match &spec.vce {
                SemVce::Opg => {
                    let mut meat = vec![vec![0.0; nf]; nf];
                    if is_fweight {
                        for (i, sc) in obs_scores_free.iter().enumerate() {
                            let wi = obs_weights[i];
                            for a in 0..nf {
                                for b in 0..nf {
                                    meat[a][b] += wi * sc[a] * sc[b];
                                }
                            }
                        }
                    } else {
                        for sc in &w_scores {
                            for a in 0..nf {
                                for b in 0..nf {
                                    meat[a][b] += sc[a] * sc[b];
                                }
                            }
                        }
                    }
                    invert_matrix(&meat).unwrap_or_else(|_| v_free_oim.clone())
                }
                SemVce::Robust => {
                    let mut meat = vec![vec![0.0; nf]; nf];
                    if is_fweight {
                        for (i, sc) in obs_scores_free.iter().enumerate() {
                            let wi = obs_weights[i];
                            for a in 0..nf {
                                for b in 0..nf {
                                    meat[a][b] += wi * sc[a] * sc[b];
                                }
                            }
                        }
                    } else {
                        for sc in &w_scores {
                            for a in 0..nf {
                                for b in 0..nf {
                                    meat[a][b] += sc[a] * sc[b];
                                }
                            }
                        }
                    }
                    let n_eff = if is_fweight {
                        obs_weights.iter().sum::<f64>()
                    } else {
                        n_obs as f64
                    };
                    let scale = if n_eff > 1.0 {
                        n_eff / (n_eff - 1.0)
                    } else {
                        1.0
                    };
                    let mut vm = vec![vec![0.0; nf]; nf];
                    for i in 0..nf {
                        for j in 0..nf {
                            let mut s = 0.0;
                            for k in 0..nf {
                                s += v_free_oim[i][k] * meat[k][j];
                            }
                            vm[i][j] = s;
                        }
                    }
                    let mut out = vec![vec![0.0; nf]; nf];
                    for i in 0..nf {
                        for j in 0..nf {
                            let mut s = 0.0;
                            for k in 0..nf {
                                s += vm[i][k] * v_free_oim[j][k];
                            }
                            out[i][j] = s * scale;
                        }
                    }
                    out
                }
                SemVce::Cluster(_) => {
                    let mut cmap: HashMap<i64, Vec<f64>> = HashMap::new();
                    for (i, sc) in w_scores.iter().enumerate() {
                        let entry = cmap.entry(obs_clusters[i]).or_insert_with(|| vec![0.0; nf]);
                        for j in 0..nf {
                            entry[j] += sc[j];
                        }
                    }
                    let mut meat = vec![vec![0.0; nf]; nf];
                    for u in cmap.values() {
                        for a in 0..nf {
                            for b in 0..nf {
                                meat[a][b] += u[a] * u[b];
                            }
                        }
                    }
                    let kc = cmap.len() as f64;
                    let scale = if kc > 1.0 { kc / (kc - 1.0) } else { 1.0 };
                    let mut vm = vec![vec![0.0; nf]; nf];
                    for i in 0..nf {
                        for j in 0..nf {
                            let mut s = 0.0;
                            for k in 0..nf {
                                s += v_free_oim[i][k] * meat[k][j];
                            }
                            vm[i][j] = s;
                        }
                    }
                    let mut out = vec![vec![0.0; nf]; nf];
                    for i in 0..nf {
                        for j in 0..nf {
                            let mut s = 0.0;
                            for k in 0..nf {
                                s += vm[i][k] * v_free_oim[j][k];
                            }
                            out[i][j] = s * scale;
                        }
                    }
                    out
                }
                _ => v_free_oim.clone(),
            }
        }
    } else {
        v_free_oim.clone()
    };

    // Map V = T * V_free_final * T'
    let mut vce_mat = vec![vec![0.0; m]; m];
    if nf > 0 {
        let mut tv = vec![vec![0.0; nf]; m];
        for i in 0..m {
            for j in 0..nf {
                let mut s = 0.0;
                for k in 0..nf {
                    s += t_mat[i][k] * v_free_final[k][j];
                }
                tv[i][j] = s;
            }
        }
        for i in 0..m {
            for j in 0..m {
                let mut s = 0.0;
                for k in 0..nf {
                    s += tv[i][k] * t_mat[j][k];
                }
                vce_mat[i][j] = s;
            }
        }
    }

    // Compute posterior class probabilities if latent class model
    let (class_probs, class_priors, class_posteriors) = if n_classes > 1 {
        compute_lclass_posteriors(&compiled, &endog, &theta)
    } else {
        (vec![1.0], vec![vec![1.0]; n_obs], vec![vec![1.0]; n_obs])
    };

    // Compute empirical Bayes posterior means/modes if continuous latents present
    let (eb_means, eb_modes) = if has_latents && !is_crossed && !is_three_level && !is_obs_plus_cluster {
        compute_eb_scores(
            &compiled,
            &endog,
            &latents,
            &theta,
            &gh_nodes,
            &gh_weights,
            all_gauss_uncensored,
        )
    } else {
        (HashMap::new(), HashMap::new())
    };

    let has_class_covs = !class_rhs.is_empty();
    let intmethod = spec.intmethod;
    let svy_info = svy.map(|sd| {
        let mut strata_set = HashSet::new();
        for &(h, _c) in &sd.design_psus {
            strata_set.insert(h);
        }
        let mut pop_size = 0.0;
        for (ri, &keep) in e_sample.iter().enumerate() {
            if !keep {
                continue;
            }
            pop_size += sd.weights.get(ri).copied().unwrap_or(1.0);
        }
        let ns = strata_set.len().max(1);
        let np = sd.design_psus.len().max(1);
        (ns, np, pop_size, np.saturating_sub(ns))
    });
    Ok(GsemFitResult {
        spec,
        endog,
        latents,
        cov_pairs,
        params,
        theta,
        vce_mat,
        v_modelbased,
        gradient,
        cns_mat,
        t_mat,
        c_vec,
        free_theta: opt_free,
        n_obs,
        n_clust,
        n_groups,
        group_var,
        group_levels,
        group_labels,
        n_classes,
        lclass_name,
        class_probs,
        class_posteriors,
        class_priors,
        eb_means,
        eb_modes,
        sample_indices,
        e_sample,
        ll: ll_opt,
        iterations,
        converged,
        intmethod,
        intpoints: int_pts,
        eq_nobs,
        var_data: compact_data,
        class_rhs,
        has_class_covs,
        lpa_unstructured,
        param_map,
        cov_indices,
        svy_info,
        obs_weights,
        obs_scores_free,
        a_inv_free,
    })
}

fn expand_theta(t: &[Vec<f64>], c: &[f64], free: &[f64]) -> Vec<f64> {
    let m = c.len();
    let mut theta = c.to_vec();
    for i in 0..m {
        for (j, &fj) in free.iter().enumerate() {
            theta[i] += t[i][j] * fj;
        }
    }
    theta
}

fn build_simple_reparam(
    params: &[GsemParamMeta],
    cns_labels: &[Option<String>],
    init: &[f64],
) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>) {
    let m = params.len();
    let mut parent: Vec<usize> = (0..m).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut label_rep: HashMap<String, usize> = HashMap::new();
    let mut fixed_map: HashMap<usize, f64> = HashMap::new();
    for (i, pm) in params.iter().enumerate() {
        if pm.is_fixed {
            if let Some(fv) = pm.fixed_val {
                fixed_map.insert(i, fv);
            }
        }
        if let Some(ref lbl) = cns_labels[i] {
            if let Some(&rep) = label_rep.get(lbl) {
                let ra = find(&mut parent, rep);
                let rb = find(&mut parent, i);
                if ra != rb {
                    parent[rb] = ra;
                    if let Some(&fv) = fixed_map.get(&rb) {
                        fixed_map.entry(ra).or_insert(fv);
                    }
                }
            } else {
                label_rep.insert(lbl.clone(), i);
            }
        }
    }
    for i in 0..m {
        if let Some(&fv) = fixed_map.get(&i) {
            let r = find(&mut parent, i);
            fixed_map.entry(r).or_insert(fv);
        }
    }
    let mut rep_to_free: HashMap<usize, usize> = HashMap::new();
    let mut free_cols: Vec<usize> = Vec::new();
    for i in 0..m {
        let r = find(&mut parent, i);
        if !fixed_map.contains_key(&r) && !rep_to_free.contains_key(&r) {
            rep_to_free.insert(r, free_cols.len());
            free_cols.push(i);
        }
    }
    let nf = free_cols.len();
    let mut t = vec![vec![0.0; nf]; m];
    let mut c = vec![0.0; m];
    for i in 0..m {
        let r = find(&mut parent, i);
        if let Some(&fv) = fixed_map.get(&r) {
            c[i] = fv;
        } else {
            t[i][rep_to_free[&r]] = 1.0;
        }
    }
    let free0: Vec<f64> = free_cols.iter().map(|&ci| init[ci]).collect();
    (t, c, free0)
}

#[allow(clippy::too_many_arguments)]
fn build_gsem_params(
    endog: &[GsemEndogSpec],
    latents: &[GsemLatentSpec],
    spec: &SemModelSpec,
    group_var: &Option<String>,
    group_levels: &[i64],
    lclass_name: &Option<String>,
    n_classes: usize,
    class_rhs: &[GsemRhsDesignTerm],
    var_overrides: &HashMap<String, ParamConstraint>,
    lpa_unstructured: bool,
    var_data: &HashMap<String, Vec<Option<f64>>>,
    n_obs: usize,
) -> (
    Vec<GsemParamMeta>,
    Vec<f64>,
    Vec<Option<String>>,
    HashMap<String, usize>,
    Vec<(String, String, usize)>,
    HashMap<(String, String), usize>,
) {
    let mut params = Vec::new();
    let mut init = Vec::new();
    let mut cns_labels = Vec::new();
    let mut pmap = HashMap::new();
    let mut cov_pairs = Vec::new();
    let mut cov_indices = HashMap::new();
    let n_groups = group_levels.len();

    let ginv_set: HashSet<String> = match &spec.ginvariant {
        None => ["mcoef", "mcons"].iter().map(|s| s.to_string()).collect(),
        Some(v) => {
            let mut s = HashSet::new();
            for t in v {
                match t.as_str() {
                    "none" => {
                        s.clear();
                        break;
                    }
                    "all" => {
                        for k in ["coef", "cons", "errvar", "errcov", "mcoef", "mcons", "scoef", "scons"] {
                            s.insert(k.to_string());
                        }
                    }
                    other => {
                        s.insert(other.to_string());
                    }
                }
            }
            s
        }
    };
    let lcinv_set: HashSet<String> = match &spec.lcinvariant {
        None => ["errvar", "errcov"].iter().map(|s| s.to_string()).collect(),
        Some(v) => {
            let mut s = HashSet::new();
            for t in v {
                match t.as_str() {
                    "none" => {
                        s.clear();
                        break;
                    }
                    "all" => {
                        for k in ["coef", "cons", "errvar", "errcov", "scale"] {
                            s.insert(k.to_string());
                        }
                    }
                    other => {
                        s.insert(other.to_string());
                    }
                }
            }
            s
        }
    };

    let mut push = |meta: GsemParamMeta, val: f64, cns: Option<String>| -> usize {
        let idx = params.len();
        pmap.insert(meta.name.clone(), idx);
        params.push(meta);
        init.push(val);
        cns_labels.push(cns);
        idx
    };

    // Determine auto-normalization anchor per continuous latent (prefer distinct observed targets;
    // cluster-level latents claim first target before obs-level latents, matching Stata 19 Example 30g).
    let mut lat_first_target: HashMap<String, String> = HashMap::new();
    let mut lat_user_norm: HashSet<String> = HashSet::new();
    for ls in latents {
        if !matches!(ls.var_constraint, ParamConstraint::Free) {
            lat_user_norm.insert(ls.full_name.clone());
        }
    }
    let mut lat_targets: HashMap<String, Vec<String>> = HashMap::new();
    for es in endog {
        for t in &es.rhs_terms {
            if let Some(ref ln) = t.latent_name {
                let full = if let Some(ref ll) = t.latent_level {
                    format!("{ln}[{ll}]")
                } else {
                    ln.clone()
                };
                if !matches!(t.constraint, ParamConstraint::Free) {
                    lat_user_norm.insert(full.clone());
                }
                let list = lat_targets.entry(full).or_default();
                if !list.contains(&es.var) {
                    list.push(es.var.clone());
                }
            }
        }
    }
    let mut lat_order_anchor: Vec<&GsemLatentSpec> = latents.iter().collect();
    lat_order_anchor.sort_by_key(|l| if l.level_parts.is_empty() { 1usize } else { 0usize });
    let mut used_anchors: HashSet<String> = HashSet::new();
    for ls in lat_order_anchor {
        if lat_user_norm.contains(&ls.full_name) {
            continue;
        }
        if let Some(targets) = lat_targets.get(&ls.full_name) {
            let pick = targets
                .iter()
                .find(|v| !used_anchors.contains(*v))
                .or_else(|| targets.first())
                .cloned();
            if let Some(p) = pick {
                used_anchors.insert(p.clone());
                lat_first_target.insert(ls.full_name.clone(), p);
            }
        }
    }

    // Class membership multinomial logit parameters (C=1 is base)
    if n_classes > 1 {
        let cname = lclass_name.as_deref().unwrap_or("C");
        for c in 1..n_classes {
            let eq = format!("{}.{}", c + 1, cname);
            for t in class_rhs {
                let name = format!("{eq}:{}", t.label);
                push(
                    GsemParamMeta {
                        name,
                        eq: eq.clone(),
                        col: t.label.clone(),
                        is_aux: false,
                        is_var: false,
                        is_cov: false,
                        is_cut: false,
                        is_cons: false,
                        is_fixed: false,
                        fixed_val: None,
                        class_idx: Some(c),
                        group_idx: None,
                        target_var: cname.to_string(),
                    },
                    0.0,
                    None,
                );
            }
            let name = format!("{eq}:_cons");
            push(
                GsemParamMeta {
                    name,
                    eq: eq.clone(),
                    col: "_cons".to_string(),
                    is_aux: false,
                    is_var: false,
                    is_cov: false,
                    is_cut: false,
                    is_cons: true,
                    is_fixed: false,
                    fixed_val: None,
                    class_idx: Some(c),
                    group_idx: None,
                    target_var: cname.to_string(),
                },
                0.0,
                None,
            );
        }
    }

    // Equation parameters across groups x classes
    for g in 0..n_groups {
        let gval = group_levels[g];
        let g_tag = if g == 0 {
            format!("{gval}bn.{}", group_var.as_deref().unwrap_or("_g"))
        } else {
            format!("{gval}.{}", group_var.as_deref().unwrap_or("_g"))
        };
        for c in 0..n_classes {
            let cls_pref = if n_classes > 1 {
                format!("{}.{}#", c + 1, lclass_name.as_deref().unwrap_or("C"))
            } else {
                String::new()
            };
            for es in endog {
                let eq_base = match &es.selector {
                    Some(s) if s.starts_with("out:") => format!("{}.{}", &s[4..], es.var),
                    _ => es.var.clone(),
                };
                // Compute empirical mean/var of outcome for smart starting values
                let (y_mean, y_var) = {
                    let mut s = 0.0;
                    let mut s2 = 0.0;
                    let mut cnt = 0.0;
                    if let Some(vd) = var_data.get(&es.var) {
                        for &ov in vd {
                            if let Some(v) = ov {
                                s += v;
                                s2 += v * v;
                                cnt += 1.0;
                            }
                        }
                    }
                    if cnt > 1.0 {
                        let m = s / cnt;
                        (m, ((s2 / cnt) - m * m).max(1e-3))
                    } else {
                        (0.0, 1.0)
                    }
                };

                // RHS slopes
                for t in &es.rhs_terms {
                    let col = if n_groups > 1 {
                        format!("{cls_pref}{g_tag}#c.{}", t.label)
                    } else {
                        format!("{cls_pref}{}", t.label)
                    };
                    let mut is_fixed = false;
                    let mut fixed_val = None;
                    let mut cns = None;
                    let mut init_v = if t.is_latent {
                        if matches!(es.family, GsemFamily::Gaussian) && y_var > 4.0 {
                            let full = if let Some(ref ll) = t.latent_level {
                                format!("{}[{ll}]", t.latent_name.as_deref().unwrap_or(""))
                            } else {
                                t.latent_name.clone().unwrap_or_default()
                            };
                            if !lat_user_norm.contains(&full) {
                                // Anchor is scaled to 1.0, so latent variance ~ anchor_var/2; scale relative to anchor!
                                if let Some(anchor_v) = lat_first_target.get(&full) {
                                    let a_var = {
                                        let mut s = 0.0;
                                        let mut s2 = 0.0;
                                        let mut cnt = 0.0;
                                        if let Some(vd) = var_data.get(anchor_v) {
                                            for &ov in vd {
                                                if let Some(v) = ov {
                                                    s += v;
                                                    s2 += v * v;
                                                    cnt += 1.0;
                                                }
                                            }
                                        }
                                        if cnt > 1.0 {
                                            let m = s / cnt;
                                            ((s2 / cnt) - m * m).max(1.0)
                                        } else {
                                            1.0
                                        }
                                    };
                                    (y_var / a_var).sqrt().clamp(0.1, 100.0)
                                } else {
                                    (y_var * 0.5).sqrt()
                                }
                            } else {
                                (y_var * 0.5).sqrt()
                            }
                        } else {
                            0.5
                        }
                    } else {
                        0.0
                    };

                    // Flip initial loading sign when item is negatively correlated with the anchor
                    // (e.g. reverse-coded Likert items att3/att4 in Examples 31g/32g).
                    if t.is_latent && init_v > 0.0 {
                        let full = if let Some(ref ll) = t.latent_level {
                            format!("{}[{ll}]", t.latent_name.as_deref().unwrap_or(""))
                        } else {
                            t.latent_name.clone().unwrap_or_default()
                        };
                        if !lat_user_norm.contains(&full) {
                            if let Some(anchor_v) = lat_first_target.get(&full) {
                                if anchor_v != &es.var {
                                    if let (Some(va), Some(vy)) =
                                        (var_data.get(anchor_v), var_data.get(&es.var))
                                    {
                                        let mut sx = 0.0;
                                        let mut sy = 0.0;
                                        let mut sxx = 0.0;
                                        let mut syy = 0.0;
                                        let mut sxy = 0.0;
                                        let mut cnt = 0.0;
                                        for (oa, oy) in va.iter().zip(vy.iter()) {
                                            if let (Some(x), Some(y)) = (oa, oy) {
                                                sx += x;
                                                sy += y;
                                                sxx += x * x;
                                                syy += y * y;
                                                sxy += x * y;
                                                cnt += 1.0;
                                            }
                                        }
                                        if cnt > 2.0 {
                                            let cov = sxy - sx * sy / cnt;
                                            let vx = sxx - sx * sx / cnt;
                                            let vyv = syy - sy * sy / cnt;
                                            if vx > 1e-12 && vyv > 1e-12 {
                                                let r = cov / (vx * vyv).sqrt();
                                                if r < -0.05 {
                                                    init_v = -init_v;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }

                    match &t.constraint {
                        ParamConstraint::Fixed(v) => {
                            is_fixed = true;
                            fixed_val = Some(*v);
                            init_v = *v;
                        }
                        ParamConstraint::Named(nm) => {
                            cns = Some(format!("@u_{nm}"));
                            if t.is_latent {
                                init_v = 0.8;
                            }
                        }
                        ParamConstraint::Free => {
                            if let Some(ref ln) = t.latent_name {
                                let full = if let Some(ref ll) = t.latent_level {
                                    format!("{ln}[{ll}]")
                                } else {
                                    ln.clone()
                                };
                                // Anchor first observed target to 1.0 unless user fixed var/loadings
                                if !lat_user_norm.contains(&full)
                                    && lat_first_target.get(&full).map(|s| s.as_str()) == Some(es.var.as_str())
                                {
                                    is_fixed = true;
                                    fixed_val = Some(1.0);
                                    init_v = 1.0;
                                }
                            }
                            if !is_fixed && n_groups > 1 && ginv_set.contains("coef") {
                                cns = Some(format!("ginv_coef_{eq_base}_{}", t.label));
                            }
                            if !is_fixed && n_classes > 1 && lcinv_set.contains("coef") {
                                cns = Some(format!("lcinv_coef_{eq_base}_{}", t.label));
                            }
                        }
                    }
                    if let Some(iv) = t.init {
                        init_v = iv;
                    }
                    let name = format!("{eq_base}:{col}");
                    push(
                        GsemParamMeta {
                            name,
                            eq: eq_base.clone(),
                            col,
                            is_aux: false,
                            is_var: false,
                            is_cov: false,
                            is_cut: false,
                            is_cons: false,
                            is_fixed,
                            fixed_val,
                            class_idx: Some(c),
                            group_idx: Some(g),
                            target_var: es.var.clone(),
                        },
                        init_v,
                        cns,
                    );
                }

                // Intercept `_cons` (omitted for Ordinal which uses cutpoints instead!)
                if !es.noconstant && !matches!(es.family, GsemFamily::Ordinal) {
                    let col = if n_groups > 1 {
                        format!("{cls_pref}{g_tag}")
                    } else {
                        format!("{cls_pref}_cons")
                    };
                    let init_c = match es.family {
                        GsemFamily::Gaussian => y_mean,
                        GsemFamily::Bernoulli => {
                            let p = y_mean.clamp(0.05, 0.95);
                            (p / (1.0 - p)).ln()
                        }
                        GsemFamily::Poisson | GsemFamily::Nbinomial { .. } | GsemFamily::Gamma => {
                            y_mean.max(0.1).ln()
                        }
                        GsemFamily::Exponential | GsemFamily::Weibull => -y_mean.max(0.5).ln(),
                        GsemFamily::Lognormal | GsemFamily::Loglogistic => y_mean.max(0.5).ln(),
                        _ => 0.0,
                    };
                    let mut cns = None;
                    if n_groups > 1 && ginv_set.contains("cons") {
                        cns = Some(format!("ginv_cons_{eq_base}"));
                    }
                    if n_classes > 1 && lcinv_set.contains("cons") {
                        cns = Some(format!("lcinv_cons_{eq_base}"));
                    }
                    let name = format!("{eq_base}:{col}");
                    push(
                        GsemParamMeta {
                            name,
                            eq: eq_base.clone(),
                            col,
                            is_aux: false,
                            is_var: false,
                            is_cov: false,
                            is_cut: false,
                            is_cons: true,
                            is_fixed: false,
                            fixed_val: None,
                            class_idx: Some(c),
                            group_idx: Some(g),
                            target_var: es.var.clone(),
                        },
                        init_c,
                        cns,
                    );
                }

                // Ordinal cutpoints `/y:cut1`, ... (empirical cumulative-logit initialization)
                if matches!(es.family, GsemFamily::Ordinal) {
                    let mut emp_cuts: Vec<f64> = Vec::with_capacity(es.n_cuts_or_eqs);
                    let mut tot = 0.0f64;
                    let mut counts: Vec<f64> = vec![0.0; es.outcome_levels.len()];
                    if let Some(vd) = var_data.get(&es.var) {
                        for &ov in vd {
                            if let Some(v) = ov {
                                let yi = v.round() as i64;
                                if let Some(pos) = es.outcome_levels.iter().position(|&lv| lv == yi) {
                                    counts[pos] += 1.0;
                                    tot += 1.0;
                                }
                            }
                        }
                    }
                    let mut cum = 0.0;
                    for k in 0..es.n_cuts_or_eqs {
                        let ic = if tot > 0.0 {
                            cum += counts[k];
                            let p = (cum / tot).clamp(0.02, 0.98);
                            match es.link {
                                GsemLink::Probit => normal_inv_cdf(p),
                                _ => (p / (1.0 - p)).ln(),
                            }
                        } else {
                            -1.0 + 2.0 * (k as f64) / es.n_cuts_or_eqs.max(1) as f64
                        };
                        emp_cuts.push(ic);
                    }
                    for k in 0..es.n_cuts_or_eqs {
                        let cname = format!("{cls_pref}{}:cut{}", es.var, k + 1);
                        let init_cut = emp_cuts[k];
                        let cns = if n_classes > 1 && lcinv_set.contains("cons") {
                            Some(format!("lcinv_cut_{}_{k}", es.var))
                        } else {
                            None
                        };
                        push(
                            GsemParamMeta {
                                name: format!("/{cname}"),
                                eq: "/".to_string(),
                                col: cname,
                                is_aux: true,
                                is_var: false,
                                is_cov: false,
                                is_cut: true,
                                is_cons: false,
                                is_fixed: false,
                                fixed_val: None,
                                class_idx: Some(c),
                                group_idx: Some(g),
                                target_var: es.var.clone(),
                            },
                            init_cut,
                            cns,
                        );
                    }
                }

                // Error variance / auxiliary scale parameter
                let aux_lbl = match es.family {
                    GsemFamily::Gaussian => Some(("var", format!("var(e.{})", es.var), y_var.max(0.1))),
                    GsemFamily::Nbinomial { .. } => Some(("lnalpha", format!("{}:lnalpha", es.var), -1.0)),
                    GsemFamily::Gamma => Some(("lnscale", format!("{}:lnscale", es.var), 0.0)),
                    GsemFamily::Beta => Some(("lnscale", format!("{}:lnscale", es.var), 1.0)),
                    GsemFamily::Weibull => Some(("ln_p", format!("{}:ln_p", es.var), 0.0)),
                    GsemFamily::Lognormal => Some(("lnsigma", format!("{}:lnsigma", es.var), 0.0)),
                    GsemFamily::Loglogistic => Some(("logs", format!("{}:logs", es.var), 0.0)),
                    _ => None,
                };
                if let Some((kind, base_lbl, init_a)) = aux_lbl {
                    let col = if n_groups > 1 {
                        format!("{cls_pref}{base_lbl}#{g_tag}")
                    } else {
                        format!("{cls_pref}{base_lbl}")
                    };
                    let mut is_fixed = false;
                    let mut fixed_val = None;
                    let mut cns = None;
                    let mut iv = init_a;
                    if kind == "var" {
                        if let Some(ov) = var_overrides.get(&format!("e.{}", es.var)) {
                            match ov {
                                ParamConstraint::Fixed(v) => {
                                    is_fixed = true;
                                    fixed_val = Some(*v);
                                    iv = *v;
                                }
                                ParamConstraint::Named(nm) => {
                                    cns = Some(format!("@u_{nm}"));
                                }
                                ParamConstraint::Free => {}
                            }
                        }
                        if cns.is_none() && n_classes > 1 && lcinv_set.contains("errvar") {
                            cns = Some(format!("lcinv_errvar_{}", es.var));
                        }
                    }
                    push(
                        GsemParamMeta {
                            name: format!("/{col}"),
                            eq: "/".to_string(),
                            col,
                            is_aux: true,
                            is_var: kind == "var",
                            is_cov: false,
                            is_cut: false,
                            is_cons: false,
                            is_fixed,
                            fixed_val,
                            class_idx: Some(c),
                            group_idx: Some(g),
                            target_var: es.var.clone(),
                        },
                        iv,
                        cns,
                    );
                }
            }

            // LPA unstructured residual covariances cov(e.y1, e.y2) per class
            if lpa_unstructured {
                let gauss_vars: Vec<String> = endog
                    .iter()
                    .filter(|e| matches!(e.family, GsemFamily::Gaussian))
                    .map(|e| e.var.clone())
                    .collect();
                for i in 0..gauss_vars.len() {
                    for j in (i + 1)..gauss_vars.len() {
                        let v1 = &gauss_vars[i];
                        let v2 = &gauss_vars[j];
                        let col = format!("{cls_pref}cov(e.{v1},e.{v2})");
                        let cns = if n_classes > 1 && lcinv_set.contains("errcov") {
                            Some(format!("lcinv_errcov_{v1}_{v2}"))
                        } else {
                            None
                        };
                        let idx = push(
                            GsemParamMeta {
                                name: format!("/{col}"),
                                eq: "/".to_string(),
                                col,
                                is_aux: true,
                                is_var: false,
                                is_cov: true,
                                is_cut: false,
                                is_cons: false,
                                is_fixed: false,
                                fixed_val: None,
                                class_idx: Some(c),
                                group_idx: Some(g),
                                target_var: format!("{v1},{v2}"),
                            },
                            0.0,
                            cns,
                        );
                        cov_indices.insert((format!("c{c}:{v1}"), format!("c{c}:{v2}")), idx);
                        cov_pairs.push((v1.clone(), v2.clone(), idx));
                    }
                }
            }
        }
    }

    // Continuous latent structural predictors (e.g. `(M1[id] <- grade)` or MIMIC `(L <- x1 x2)`)
    for ls in latents {
        for t in &ls.rhs_terms {
            let mut is_fixed = false;
            let mut fixed_val = None;
            let mut cns = None;
            let mut init_v = 0.0;
            match &t.constraint {
                ParamConstraint::Fixed(v) => {
                    is_fixed = true;
                    fixed_val = Some(*v);
                    init_v = *v;
                }
                ParamConstraint::Named(nm) => {
                    cns = Some(format!("@u_{nm}"));
                }
                ParamConstraint::Free => {}
            }
            if let Some(iv) = t.init {
                init_v = iv;
            }
            let name = format!("{}:{}", ls.full_name, t.label);
            push(
                GsemParamMeta {
                    name,
                    eq: ls.full_name.clone(),
                    col: t.label.clone(),
                    is_aux: false,
                    is_var: false,
                    is_cov: false,
                    is_cut: false,
                    is_cons: false,
                    is_fixed,
                    fixed_val,
                    class_idx: None,
                    group_idx: None,
                    target_var: ls.full_name.clone(),
                },
                init_v,
                cns,
            );
        }
        // Latent variance `var(L)` or `var(M1[id])`
        let mut is_fixed = false;
        let mut fixed_val = None;
        let mut cns = None;
        let mut iv = if !lat_user_norm.contains(&ls.full_name) {
            if let Some(anchor_v) = lat_first_target.get(&ls.full_name) {
                if endog.iter().any(|e| e.var == *anchor_v && matches!(e.family, GsemFamily::Gaussian)) {
                    let mut s = 0.0;
                    let mut s2 = 0.0;
                    let mut cnt = 0.0;
                    if let Some(vd) = var_data.get(anchor_v) {
                        for &ov in vd {
                            if let Some(v) = ov {
                                s += v;
                                s2 += v * v;
                                cnt += 1.0;
                            }
                        }
                    }
                    if cnt > 1.0 {
                        let m = s / cnt;
                        (((s2 / cnt) - m * m) * 0.5).max(0.5)
                    } else {
                        0.5
                    }
                } else {
                    0.5
                }
            } else {
                0.5
            }
        } else {
            0.5
        };
        if let Some(ov) = var_overrides
            .get(&ls.full_name)
            .or_else(|| var_overrides.get(&format!("e.{}", ls.full_name)))
        {
            match ov {
                ParamConstraint::Fixed(v) => {
                    is_fixed = true;
                    fixed_val = Some(*v);
                    iv = *v;
                }
                ParamConstraint::Named(nm) => {
                    cns = Some(format!("@u_{nm}"));
                }
                ParamConstraint::Free => {}
            }
        }
        let col = if !ls.rhs_terms.is_empty() {
            format!("var(e.{})", ls.full_name)
        } else {
            format!("var({})", ls.full_name)
        };
        push(
            GsemParamMeta {
                name: format!("/{col}"),
                eq: "/".to_string(),
                col,
                is_aux: true,
                is_var: true,
                is_cov: false,
                is_cut: false,
                is_cons: false,
                is_fixed,
                fixed_val,
                class_idx: None,
                group_idx: None,
                target_var: ls.full_name.clone(),
            },
            iv,
            cns,
        );
    }

    // Explicit latent covariances from `cov(L1*L2)` or `cov(e.M1[id]*e.M2[id])`,
    // and observed uncensored Gaussian error covariances `cov(e.y1*e.y2)`.
    let is_obs_gauss = |v: &str| -> bool {
        endog.iter().any(|es| {
            es.var == v
                && matches!(es.family, GsemFamily::Gaussian)
                && matches!(es.link, GsemLink::Identity)
                && es.lcensored.is_none()
                && es.rcensored.is_none()
                && es.udepvar.is_none()
        })
    };
    let ginv_errcov = spec
        .ginvariant
        .as_ref()
        .is_some_and(|v| v.iter().any(|s| s == "all" || s == "errcov"));
    for cs in &spec.cov_specs {
        let b1 = cs.var1.strip_prefix("e.").unwrap_or(&cs.var1).to_string();
        let b2 = cs.var2.strip_prefix("e.").unwrap_or(&cs.var2).to_string();
        if latents.iter().any(|l| l.full_name == b1) && latents.iter().any(|l| l.full_name == b2) {
            let col = format!("cov({b1},{b2})");
            let idx = push(
                GsemParamMeta {
                    name: format!("/{col}"),
                    eq: "/".to_string(),
                    col,
                    is_aux: true,
                    is_var: false,
                    is_cov: true,
                    is_cut: false,
                    is_cons: false,
                    is_fixed: matches!(cs.constraint, ParamConstraint::Fixed(_)),
                    fixed_val: if let ParamConstraint::Fixed(v) = cs.constraint { Some(v) } else { None },
                    class_idx: None,
                    group_idx: None,
                    target_var: format!("{b1},{b2}"),
                },
                cs.init.unwrap_or(0.0),
                None,
            );
            cov_indices.insert((b1.clone(), b2.clone()), idx);
            cov_indices.insert((b2.clone(), b1.clone()), idx);
            cov_pairs.push((b1, b2, idx));
        } else if b1 != b2 && is_obs_gauss(&b1) && is_obs_gauss(&b2) && n_classes == 1 {
            let ng = group_levels.len().max(1);
            for g in 0..ng {
                let col = if ng > 1 {
                    format!("{}.{}:cov(e.{b1},e.{b2})", group_levels[g], group_var.as_deref().unwrap_or("group"))
                } else {
                    format!("cov(e.{b1},e.{b2})")
                };
                let cns = if let ParamConstraint::Named(ref nm) = cs.constraint {
                    Some(format!("@u_{nm}"))
                } else if ginv_errcov && ng > 1 {
                    Some(format!("@gec_{b1}_{b2}"))
                } else {
                    None
                };
                let idx = push(
                    GsemParamMeta {
                        name: format!("/{col}"),
                        eq: "/".to_string(),
                        col,
                        is_aux: true,
                        is_var: false,
                        is_cov: true,
                        is_cut: false,
                        is_cons: false,
                        is_fixed: matches!(cs.constraint, ParamConstraint::Fixed(_)),
                        fixed_val: if let ParamConstraint::Fixed(v) = cs.constraint { Some(v) } else { None },
                        class_idx: None,
                        group_idx: if ng > 1 { Some(g) } else { None },
                        target_var: format!("e.{b1},e.{b2}"),
                    },
                    cs.init.unwrap_or(0.0),
                    cns,
                );
                let k1 = if ng > 1 { format!("g{g}:e.{b1}") } else { format!("e.{b1}") };
                let k2 = if ng > 1 { format!("g{g}:e.{b2}") } else { format!("e.{b2}") };
                cov_indices.insert((k1.clone(), k2.clone()), idx);
                cov_indices.insert((k2.clone(), k1.clone()), idx);
                cov_pairs.push((k1, k2, idx));
            }
        }
    }

    // Auto-add unstructured covariances between exogenous latents at the same level
    // (e.g., `MathAb`/`MathAtt` in Example 31g and `M1[idcode]`/`M2[idcode]` in Example 38g RS1)
    // unless explicitly specified in cov_specs or endogenous (Example 32g `MathAtt -> MathAb`).
    for i in 0..latents.len() {
        for j in (i + 1)..latents.len() {
            let l1 = &latents[i];
            let l2 = &latents[j];
            if l1.level_parts == l2.level_parts
                && l1.rhs_terms.is_empty()
                && l2.rhs_terms.is_empty()
                && !cov_indices.contains_key(&(l1.full_name.clone(), l2.full_name.clone()))
            {
                let b1 = l1.full_name.clone();
                let b2 = l2.full_name.clone();
                let col = format!("cov({b1},{b2})");
                let idx = push(
                    GsemParamMeta {
                        name: format!("/{col}"),
                        eq: "/".to_string(),
                        col,
                        is_aux: true,
                        is_var: false,
                        is_cov: true,
                        is_cut: false,
                        is_cons: false,
                        is_fixed: false,
                        fixed_val: None,
                        class_idx: None,
                        group_idx: None,
                        target_var: format!("{b1},{b2}"),
                    },
                    0.0,
                    None,
                );
                cov_indices.insert((b1.clone(), b2.clone()), idx);
                cov_indices.insert((b2.clone(), b1.clone()), idx);
                cov_pairs.push((b1, b2, idx));
            }
        }
    }

    let _ = n_obs;
    (params, init, cns_labels, pmap, cov_pairs, cov_indices)
}

// ---------------------------------------------------------------------------
// Precompiled flat representation for fast, allocation-free gsem evaluation
// ---------------------------------------------------------------------------

struct CompiledLatentTerm {
    lat_idx: usize,
    param_idx: usize,
    mult: Option<Vec<f64>>, // None means always 1.0
}

struct CompiledEqGc {
    cons_param: Option<usize>,
    fixed_terms: Vec<(usize, Vec<f64>)>, // (param_idx, x_vals[0..n_obs])
    rhs_ok: Vec<bool>,
    aux_param: Option<usize>,
    cut_params: Vec<usize>,
    latent_terms: Vec<CompiledLatentTerm>,
}

struct CompiledEqData {
    y: Vec<Option<f64>>,
    exp: Vec<Option<f64>>,
    off: Vec<Option<f64>>,
    lc: Vec<Option<f64>>,
    rc: Vec<Option<f64>>,
    ud: Vec<Option<f64>>,
    fl: Vec<Option<f64>>,
    lt: Vec<Option<f64>>,
    tr: Vec<Option<f64>>,
    is_mlogit: bool,
    gc: Vec<Vec<CompiledEqGc>>, // [g][c]
}

struct CompiledGsem {
    n_obs: usize,
    n_groups: usize,
    n_classes: usize,
    obs_group: Vec<usize>,
    obs_weights: Vec<f64>,
    eqs: Vec<CompiledEqData>,
    // Multinomial logit groups: (base_outcome, Vec<(level, eq_idx)>)
    mlogit_groups: Vec<(i64, Vec<(i64, usize)>)>,
    // Class membership multinomial logit for c = 1..n_classes (indexed by c - 1)
    class_cons: Vec<Option<usize>>,
    class_terms: Vec<Vec<(usize, Vec<f64>)>>,
    // LPA unstructured Gaussian residual covariance metadata
    lpa_unstructured: bool,
    lpa_gauss_eqs: Vec<usize>,
    lpa_cov_idx: Vec<Vec<Vec<Option<usize>>>>, // [c][a][b]
    // Observed uncensored Gaussian error covariance metadata
    has_obs_gauss_cov: bool,
    obs_gauss_eqs: Vec<usize>,
    obs_gauss_cov_idx: Vec<Vec<Vec<Option<usize>>>>, // [g][a][b]
    // Continuous latent metadata
    lat_var_idx: Vec<usize>,
    lat_cov_idx: Vec<Vec<Option<usize>>>,
    lat_struct_terms: Vec<Vec<(usize, Vec<f64>)>>,
    /// Structural latent-to-latent edges: lat_lat_terms[target_li] = Vec<(src_li, param_idx)>
    lat_lat_terms: Vec<Vec<(usize, usize)>>,
    clusters: Vec<(String, Vec<usize>)>,
    /// Nested 3-level cluster tree: Vec<Vec<Vec<obs_idx>>> (top -> sub -> rows)
    tree_3level: Vec<Vec<Vec<usize>>>,
}

#[allow(clippy::too_many_arguments)]
fn compile_gsem(
    endog: &[GsemEndogSpec],
    latents: &[GsemLatentSpec],
    params: &[GsemParamMeta],
    obs_group: &[usize],
    obs_weights: &[f64],
    n_groups: usize,
    n_classes: usize,
    class_rhs: &[GsemRhsDesignTerm],
    var_data: &HashMap<String, Vec<Option<f64>>>,
    n_obs: usize,
    lpa_unstructured: bool,
    cov_indices: &HashMap<(String, String), usize>,
    pmap: &HashMap<String, usize>,
) -> CompiledGsem {
    let mut eqs = Vec::with_capacity(endog.len());
    let mut mlogit_by_var: BTreeMap<String, (i64, Vec<(i64, usize)>)> = BTreeMap::new();

    for (ei, es) in endog.iter().enumerate() {
        let eq_base = match &es.selector {
            Some(s) if s.starts_with("out:") => format!("{}.{}", &s[4..], es.var),
            _ => es.var.clone(),
        };
        let is_mlogit = matches!(es.family, GsemFamily::Multinomial);
        if is_mlogit {
            let lv = es
                .selector
                .as_ref()
                .and_then(|s| s.strip_prefix("out:"))
                .and_then(|s| s.parse::<i64>().ok())
                .unwrap_or(es.base_outcome + 1);
            mlogit_by_var
                .entry(es.var.clone())
                .or_insert_with(|| (es.base_outcome, Vec::new()))
                .1
                .push((lv, ei));
        }

        let y = var_data.get(&es.var).cloned().unwrap_or_else(|| vec![None; n_obs]);
        let exp = es
            .exposure
            .as_ref()
            .and_then(|v| var_data.get(v).cloned())
            .unwrap_or_else(|| vec![None; n_obs]);
        let off = es
            .offset
            .as_ref()
            .and_then(|v| var_data.get(v).cloned())
            .unwrap_or_else(|| vec![None; n_obs]);
        let lc = es
            .lcensored
            .as_ref()
            .map(|s| {
                if let Ok(c) = s.parse::<f64>() {
                    vec![Some(c); n_obs]
                } else {
                    var_data.get(s).cloned().unwrap_or_else(|| vec![None; n_obs])
                }
            })
            .unwrap_or_else(|| vec![None; n_obs]);
        let rc = es
            .rcensored
            .as_ref()
            .map(|s| {
                if let Ok(c) = s.parse::<f64>() {
                    vec![Some(c); n_obs]
                } else {
                    var_data.get(s).cloned().unwrap_or_else(|| vec![None; n_obs])
                }
            })
            .unwrap_or_else(|| vec![None; n_obs]);
        let ud = es
            .udepvar
            .as_ref()
            .and_then(|v| var_data.get(v).cloned())
            .unwrap_or_else(|| vec![None; n_obs]);
        let fl = es
            .failure
            .as_ref()
            .and_then(|v| var_data.get(v).cloned())
            .unwrap_or_else(|| vec![None; n_obs]);
        let lt = es
            .ltruncated
            .as_ref()
            .and_then(|v| var_data.get(v).cloned())
            .unwrap_or_else(|| vec![None; n_obs]);
        let tr = match &es.family {
            GsemFamily::Binomial { trials: Some(tvar), .. } => var_data
                .get(tvar)
                .cloned()
                .unwrap_or_else(|| vec![None; n_obs]),
            _ => vec![None; n_obs],
        };

        // Precompute non-latent RHS term arrays & obs validity once per equation
        let mut rhs_ok = vec![true; n_obs];
        let mut term_vals: Vec<Option<Vec<f64>>> = Vec::with_capacity(es.rhs_terms.len());
        for t in &es.rhs_terms {
            if t.is_latent {
                if !t.factor_conditions.is_empty() || !t.cont_vars.is_empty() {
                    let mut mv = Vec::with_capacity(n_obs);
                    for i in 0..n_obs {
                        mv.push(eval_design_term_obs(t, var_data, i).unwrap_or(0.0));
                    }
                    term_vals.push(Some(mv));
                } else {
                    term_vals.push(None);
                }
            } else {
                let mut xv = Vec::with_capacity(n_obs);
                for i in 0..n_obs {
                    if let Some(v) = eval_design_term_obs(t, var_data, i) {
                        xv.push(v);
                    } else {
                        rhs_ok[i] = false;
                        xv.push(0.0);
                    }
                }
                term_vals.push(Some(xv));
            }
        }

        let mut gc = Vec::with_capacity(n_groups);
        for g in 0..n_groups {
            let mut cs = Vec::with_capacity(n_classes);
            for c in 0..n_classes {
                let mut cons_param = None;
                let mut aux_param = None;
                let mut cut_params = Vec::new();
                let mut slope_map: HashMap<String, usize> = HashMap::new();
                for (pi, p) in params.iter().enumerate() {
                    if p.target_var != es.var {
                        continue;
                    }
                    if p.is_aux {
                        let gm = p.group_idx.map(|x| x == g).unwrap_or(true);
                        let cm = p.class_idx.map(|x| x == c).unwrap_or(true);
                        if gm && cm {
                            if p.is_cut {
                                cut_params.push(pi);
                            } else if !p.is_cov {
                                aux_param = Some(pi);
                            }
                        }
                        continue;
                    }
                    if p.group_idx != Some(g) || p.class_idx != Some(c) || p.eq != eq_base {
                        continue;
                    }
                    if p.is_cons {
                        cons_param = Some(pi);
                    } else {
                        let mut base_label = p.col.as_str();
                        if n_classes > 1 {
                            if let Some((_, rest)) = base_label.split_once('#') {
                                base_label = rest;
                            }
                        }
                        if n_groups > 1 {
                            if let Some((_, rest)) = base_label.split_once("#c.") {
                                base_label = rest;
                            }
                        }
                        slope_map.insert(base_label.to_string(), pi);
                        slope_map.entry(p.col.clone()).or_insert(pi);
                    }
                }
                // Match each RHS term exactly by stripped base label (no suffix collisions like `age` vs `c.age#c.age`)
                let mut fixed_terms = Vec::new();
                let mut latent_terms = Vec::new();
                for (ti, t) in es.rhs_terms.iter().enumerate() {
                    let Some(pi) = slope_map.get(&t.label).copied() else { continue };
                    if t.is_latent {
                        let full = if let Some(ref ll) = t.latent_level {
                            format!("{}[{ll}]", t.latent_name.as_deref().unwrap_or(""))
                        } else {
                            t.latent_name.clone().unwrap_or_default()
                        };
                        if let Some(li) = latents.iter().position(|l| l.full_name == full) {
                            latent_terms.push(CompiledLatentTerm {
                                lat_idx: li,
                                param_idx: pi,
                                mult: term_vals[ti].clone(),
                            });
                        }
                    } else if let Some(ref xv) = term_vals[ti] {
                        fixed_terms.push((pi, xv.clone()));
                    }
                }
                cs.push(CompiledEqGc {
                    cons_param,
                    fixed_terms,
                    rhs_ok: rhs_ok.clone(),
                    aux_param,
                    cut_params,
                    latent_terms,
                });
            }
            gc.push(cs);
        }

        eqs.push(CompiledEqData {
            y,
            exp,
            off,
            lc,
            rc,
            ud,
            fl,
            lt,
            tr,
            is_mlogit,
            gc,
        });
    }

    let mlogit_groups: Vec<(i64, Vec<(i64, usize)>)> = mlogit_by_var.into_values().collect();

    // Class membership terms
    let endog_vars: HashSet<&str> = endog.iter().map(|e| e.var.as_str()).collect();
    let mut class_cons = Vec::new();
    let mut class_terms = Vec::new();
    if n_classes > 1 {
        let mut crhs_vals: HashMap<String, Vec<f64>> = HashMap::new();
        for t in class_rhs {
            let mut xv = Vec::with_capacity(n_obs);
            for i in 0..n_obs {
                xv.push(eval_design_term_obs(t, var_data, i).unwrap_or(0.0));
            }
            crhs_vals.insert(t.label.clone(), xv);
        }
        for c in 1..n_classes {
            let mut cc = None;
            let mut ct = Vec::new();
            for (pi, p) in params.iter().enumerate() {
                if p.class_idx == Some(c) && !p.is_aux && !endog_vars.contains(p.target_var.as_str()) {
                    if p.is_cons {
                        cc = Some(pi);
                    } else if let Some(xv) = crhs_vals.get(&p.col) {
                        ct.push((pi, xv.clone()));
                    }
                }
            }
            class_cons.push(cc);
            class_terms.push(ct);
        }
    }

    // LPA Gaussian eq indices & cov parameter matrix
    let lpa_gauss_eqs: Vec<usize> = endog
        .iter()
        .enumerate()
        .filter(|(_, e)| matches!(e.family, GsemFamily::Gaussian))
        .map(|(i, _)| i)
        .collect();
    let d_gauss = lpa_gauss_eqs.len();
    let mut lpa_cov_idx = vec![vec![vec![None; d_gauss]; d_gauss]; n_classes];
    if lpa_unstructured {
        for c in 0..n_classes {
            for a in 0..d_gauss {
                for b in (a + 1)..d_gauss {
                    let v1 = &endog[lpa_gauss_eqs[a]].var;
                    let v2 = &endog[lpa_gauss_eqs[b]].var;
                    if let Some(&ci) = cov_indices.get(&(format!("c{c}:{v1}"), format!("c{c}:{v2}"))) {
                        lpa_cov_idx[c][a][b] = Some(ci);
                        lpa_cov_idx[c][b][a] = Some(ci);
                    }
                }
            }
        }
    }

    // Continuous latent indices & clusters
    let q = latents.len();
    let mut lat_var_idx = Vec::with_capacity(q);
    let mut lat_cov_idx = vec![vec![None; q]; q];
    let mut lat_struct_terms = vec![Vec::new(); q];
    let mut lat_lat_terms = vec![Vec::new(); q];
    for (li, ls) in latents.iter().enumerate() {
        let vi = pmap
            .get(&format!("/var({})", ls.full_name))
            .or_else(|| pmap.get(&format!("/var(e.{})", ls.full_name)))
            .copied()
            .unwrap_or(0);
        lat_var_idx.push(vi);
        for t in &ls.rhs_terms {
            if t.is_latent {
                let full = if let Some(ref ll) = t.latent_level {
                    format!("{}[{ll}]", t.latent_name.as_deref().unwrap_or(""))
                } else {
                    t.latent_name.clone().unwrap_or_default()
                };
                if let (Some(src_li), Some(&pi)) = (
                    latents.iter().position(|l| l.full_name == full),
                    pmap.get(&format!("{}:{}", ls.full_name, t.label)),
                ) {
                    lat_lat_terms[li].push((src_li, pi));
                }
            } else if let Some(&pi) = pmap.get(&format!("{}:{}", ls.full_name, t.label)) {
                let mut xv = Vec::with_capacity(n_obs);
                for i in 0..n_obs {
                    xv.push(eval_design_term_obs(t, var_data, i).unwrap_or(0.0));
                }
                lat_struct_terms[li].push((pi, xv));
            }
        }
    }
    for i in 0..q {
        for j in (i + 1)..q {
            if let Some(&ci) =
                cov_indices.get(&(latents[i].full_name.clone(), latents[j].full_name.clone()))
            {
                lat_cov_idx[i][j] = Some(ci);
                lat_cov_idx[j][i] = Some(ci);
            }
        }
    }

    let cluster_parts: Option<Vec<String>> = latents
        .iter()
        .find(|l| !l.level_parts.is_empty())
        .map(|l| l.level_parts.clone());
    let mut cmap: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for i in 0..n_obs {
        let key = if let Some(ref parts) = cluster_parts {
            parts
                .iter()
                .map(|cv| {
                    var_data
                        .get(cv)
                        .and_then(|v| v[i])
                        .map(|x| x.round().to_string())
                        .unwrap_or_else(|| "0".to_string())
                })
                .collect::<Vec<_>>()
                .join(">")
        } else {
            i.to_string()
        };
        cmap.entry(key).or_default().push(i);
    }
    let clusters: Vec<(String, Vec<usize>)> = cmap.into_iter().collect();

    // Build 3-level nested tree if any latent has 2+ level parts (e.g. M1[nation] M2[nation>region])
    let tree_3level: Vec<Vec<Vec<usize>>> = if latents.len() >= 2 && latents.iter().any(|l| l.level_parts.len() >= 2) {
        let top_var = latents
            .iter()
            .find(|l| l.level_parts.len() == 1)
            .and_then(|l| l.level_parts.first())
            .or_else(|| latents.iter().find(|l| l.level_parts.len() >= 2).and_then(|l| l.level_parts.first()));
        let sub_var = latents
            .iter()
            .find(|l| l.level_parts.len() >= 2)
            .and_then(|l| l.level_parts.last());
        if let (Some(tv), Some(sv)) = (top_var, sub_var) {
            let mut tmap: BTreeMap<String, BTreeMap<String, Vec<usize>>> = BTreeMap::new();
            for i in 0..n_obs {
                let tk = var_data.get(tv).and_then(|v| v[i]).map(|x| x.round().to_string()).unwrap_or_default();
                let sk = var_data.get(sv).and_then(|v| v[i]).map(|x| x.round().to_string()).unwrap_or_default();
                tmap.entry(tk).or_default().entry(sk).or_default().push(i);
            }
            tmap.into_values().map(|m| m.into_values().collect()).collect()
        } else {
            Vec::new()
        }
    } else {
        Vec::new()
    };

    let obs_gauss_eqs: Vec<usize> = endog
        .iter()
        .enumerate()
        .filter(|(_, e)| {
            matches!(e.family, GsemFamily::Gaussian)
                && matches!(e.link, GsemLink::Identity)
                && e.lcensored.is_none()
                && e.rcensored.is_none()
                && e.udepvar.is_none()
        })
        .map(|(i, _)| i)
        .collect();
    let d_obs_g = obs_gauss_eqs.len();
    let mut obs_gauss_cov_idx = vec![vec![vec![None; d_obs_g]; d_obs_g]; n_groups];
    let mut has_obs_gauss_cov = false;
    if n_classes == 1 && d_obs_g >= 2 {
        for g in 0..n_groups {
            for a in 0..d_obs_g {
                for b in (a + 1)..d_obs_g {
                    let v1 = &endog[obs_gauss_eqs[a]].var;
                    let v2 = &endog[obs_gauss_eqs[b]].var;
                    let k1 = if n_groups > 1 { format!("g{g}:e.{v1}") } else { format!("e.{v1}") };
                    let k2 = if n_groups > 1 { format!("g{g}:e.{v2}") } else { format!("e.{v2}") };
                    if let Some(&ci) = cov_indices.get(&(k1, k2)) {
                        obs_gauss_cov_idx[g][a][b] = Some(ci);
                        obs_gauss_cov_idx[g][b][a] = Some(ci);
                        has_obs_gauss_cov = true;
                    }
                }
            }
        }
    }

    CompiledGsem {
        n_obs,
        n_groups,
        n_classes,
        obs_group: obs_group.to_vec(),
        obs_weights: obs_weights.to_vec(),
        eqs,
        mlogit_groups,
        class_cons,
        class_terms,
        lpa_unstructured,
        lpa_gauss_eqs,
        lpa_cov_idx,
        has_obs_gauss_cov,
        obs_gauss_eqs,
        obs_gauss_cov_idx,
        lat_var_idx,
        lat_cov_idx,
        lat_struct_terms,
        lat_lat_terms,
        clusters,
        tree_3level,
    }
}

#[inline]
fn eval_eq_eta(gc: &CompiledEqGc, theta: &[f64], i: usize) -> f64 {
    let mut eta = gc.cons_param.map(|p| theta[p]).unwrap_or(0.0);
    for &(pi, ref xv) in &gc.fixed_terms {
        eta += theta[pi] * xv[i];
    }
    eta
}

fn eval_gsem_fixed_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
) -> f64 {
    let obs = eval_gsem_fixed_obs_ll_inner(comp, endog, theta, true);
    if obs.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut total = 0.0;
    for i in 0..comp.n_obs {
        total += comp.obs_weights[i] * obs[i];
    }
    total
}

fn eval_gsem_fixed_obs_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
) -> Vec<f64> {
    let obs = eval_gsem_fixed_obs_ll_inner(comp, endog, theta, false);
    if obs.is_empty() {
        vec![f64::NAN; comp.n_obs]
    } else {
        obs
    }
}

fn eval_gsem_fixed_obs_ll_inner(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
    abort_on_bad: bool,
) -> Vec<f64> {
    // Validate variances & ordinal cutpoints once
    let mut eq_aux: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(endog.len());
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            if matches!(es.family, GsemFamily::Gaussian) && aux1 <= 1e-10 {
                return Vec::new();
            }
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            if matches!(es.family, GsemFamily::Ordinal) {
                for k in 1..cuts.len() {
                    if cuts[k] <= cuts[k - 1] + 1e-10 {
                        return Vec::new();
                    }
                }
            }
            gaux.push((aux1, cuts));
        }
        eq_aux.push(gaux);
    }

    let mut obs_ll = vec![0.0; comp.n_obs];
    let skip_gauss: HashSet<usize> = if comp.has_obs_gauss_cov {
        comp.obs_gauss_eqs.iter().copied().collect()
    } else {
        HashSet::new()
    };

    if comp.has_obs_gauss_cov {
        let d = comp.obs_gauss_eqs.len();
        let mut g_chol: Vec<(Vec<Vec<f64>>, Vec<Vec<f64>>, f64)> = Vec::with_capacity(comp.n_groups);
        for g in 0..comp.n_groups {
            let mut sig = vec![vec![0.0; d]; d];
            for a in 0..d {
                sig[a][a] = eq_aux[g][comp.obs_gauss_eqs[a]].0;
                for b in (a + 1)..d {
                    if let Some(ci) = comp.obs_gauss_cov_idx[g][a][b] {
                        sig[a][b] = theta[ci];
                        sig[b][a] = theta[ci];
                    }
                }
            }
            let Some((sinv, ld)) = spd_inv_logdet(&sig) else {
                return Vec::new();
            };
            g_chol.push((sig, sinv, ld));
        }
        let mut present = Vec::with_capacity(d);
        let mut diffs = Vec::with_capacity(d);
        for i in 0..comp.n_obs {
            let g = comp.obs_group[i];
            present.clear();
            diffs.clear();
            for (a, &ei) in comp.obs_gauss_eqs.iter().enumerate() {
                let ed = &comp.eqs[ei];
                let Some(y) = ed.y[i] else { continue };
                let gc = &ed.gc[g][0];
                if !gc.rhs_ok[i] {
                    continue;
                }
                present.push(a);
                diffs.push(y - eval_eq_eta(gc, theta, i));
            }
            let k = present.len();
            if k == 0 {
                continue;
            }
            let (ref sig, ref sinv_full, ld_full) = g_chol[g];
            let ll_i = if k == d {
                let mut q = 0.0;
                for a in 0..d {
                    let da = diffs[a];
                    for b in 0..d {
                        q += da * sinv_full[a][b] * diffs[b];
                    }
                }
                -0.5 * (d as f64 * LN_2PI + ld_full + q)
            } else {
                let mut sub = vec![vec![0.0; k]; k];
                for ra in 0..k {
                    for rb in 0..k {
                        sub[ra][rb] = sig[present[ra]][present[rb]];
                    }
                }
                let Some((sub_inv, ld_sub)) = spd_inv_logdet(&sub) else {
                    return Vec::new();
                };
                let mut q = 0.0;
                for a in 0..k {
                    let da = diffs[a];
                    for b in 0..k {
                        q += da * sub_inv[a][b] * diffs[b];
                    }
                }
                -0.5 * (k as f64 * LN_2PI + ld_sub + q)
            };
            if abort_on_bad && !ll_i.is_finite() {
                return Vec::new();
            }
            obs_ll[i] += ll_i;
        }
    }

    for (ei, es) in endog.iter().enumerate() {
        let ed = &comp.eqs[ei];
        if ed.is_mlogit || skip_gauss.contains(&ei) {
            continue;
        }
        for i in 0..comp.n_obs {
            let y = ed.y[i];
            let ud = ed.ud[i];
            if y.is_none() && ud.is_none() {
                continue;
            }
            let g = comp.obs_group[i];
            let gc = &ed.gc[g][0];
            if !gc.rhs_ok[i] {
                continue;
            }
            let eta = eval_eq_eta(gc, theta, i);
            let (aux1, ref cuts) = eq_aux[g][ei];
            let d = obs_log_dens_trials(
                es,
                y,
                eta,
                aux1,
                cuts,
                (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ud, ed.fl[i], ed.lt[i]),
                ed.tr[i],
            );
            if abort_on_bad && !d.is_finite() {
                return Vec::new();
            }
            obs_ll[i] += d;
        }
    }

    // Multinomial logit groups
    for &(base, ref lvl_eqs) in &comp.mlogit_groups {
        let first_ei = lvl_eqs[0].1;
        let y_col = &comp.eqs[first_ei].y;
        let mut etas = vec![0.0; 1 + lvl_eqs.len()];
        for i in 0..comp.n_obs {
            let Some(y) = y_col[i] else { continue };
            let yi = y.round() as i64;
            let g = comp.obs_group[i];
            let mut ok = true;
            let mut match_pos = if yi == base { Some(0) } else { None };
            etas[0] = 0.0;
            for (k, &(lv, ei)) in lvl_eqs.iter().enumerate() {
                let gc = &comp.eqs[ei].gc[g][0];
                if !gc.rhs_ok[i] {
                    ok = false;
                    break;
                }
                etas[k + 1] = eval_eq_eta(gc, theta, i);
                if lv == yi {
                    match_pos = Some(k + 1);
                }
            }
            if !ok {
                continue;
            }
            if let Some(pos) = match_pos {
                obs_ll[i] += etas[pos] - log_sum_exp(&etas);
            }
        }
    }
    obs_ll
}

fn build_latent_phi(
    comp: &CompiledGsem,
    theta: &[f64],
) -> Option<(Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<Vec<f64>>, f64)> {
    let q = comp.lat_var_idx.len();
    let mut phi = vec![vec![0.0; q]; q];
    for i in 0..q {
        let v = theta[comp.lat_var_idx[i]];
        if v <= 1e-8 || !v.is_finite() {
            return None;
        }
        phi[i][i] = v;
        for j in (i + 1)..q {
            if let Some(ci) = comp.lat_cov_idx[i][j] {
                let cv = theta[ci];
                phi[i][j] = cv;
                phi[j][i] = cv;
            }
        }
    }
    let l_phi = cholesky_spd(&phi)?;
    let (phi_inv, ld_phi) = spd_inv_logdet(&phi)?;
    Some((phi, l_phi, phi_inv, ld_phi))
}

/// Exact closed-form marginal Gaussian log-likelihood via Woodbury identity.
fn eval_gsem_gaussian_woodbury_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    _latents: &[GsemLatentSpec],
    theta: &[f64],
) -> f64 {
    let q = comp.lat_var_idx.len();
    let Some((_, _, phi_inv, ld_phi)) = build_latent_phi(comp, theta) else {
        return f64::NEG_INFINITY;
    };
    let n_eq = endog.len();
    let mut r_inv = vec![vec![0.0; n_eq]; comp.n_groups];
    let mut r_log = vec![vec![0.0; n_eq]; comp.n_groups];
    for g in 0..comp.n_groups {
        for ei in 0..n_eq {
            let gc = &comp.eqs[ei].gc[g][0];
            let v = gc.aux_param.map(|p| theta[p]).unwrap_or(1.0);
            if v <= 1e-10 || !v.is_finite() {
                return f64::NEG_INFINITY;
            }
            r_inv[g][ei] = 1.0 / v;
            r_log[g][ei] = v.ln();
        }
    }

    let mut total_ll = 0.0;
    let mut a_mat = vec![vec![0.0; q]; q];
    let mut b_vec = vec![0.0; q];
    let mut z_row = vec![0.0; q];
    let mut lat_shift = vec![0.0; q];

    for (_, rows) in &comp.clusters {
        let first_i = rows[0];
        for li in 0..q {
            let mut sh = 0.0;
            for &(pi, ref xv) in &comp.lat_struct_terms[li] {
                sh += theta[pi] * xv[first_i];
            }
            lat_shift[li] = sh;
        }

        for r in 0..q {
            b_vec[r] = 0.0;
            for c in 0..q {
                a_mat[r][c] = phi_inv[r][c];
            }
        }
        let mut n_j = 0usize;
        let mut sum_log_r = 0.0;
        let mut quad_d = 0.0;

        for &i in rows {
            for ei in 0..n_eq {
                let ed = &comp.eqs[ei];
                let Some(y) = ed.y[i] else { continue };
                let gc = &ed.gc[comp.obs_group[i]][0];
                if !gc.rhs_ok[i] {
                    continue;
                }
                let mut mu = eval_eq_eta(gc, theta, i) + ed.off[i].unwrap_or(0.0);
                z_row.fill(0.0);
                for lt in &gc.latent_terms {
                    let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                    let lam = theta[lt.param_idx] * mult;
                    z_row[lt.lat_idx] += lam;
                    mu += lam * lat_shift[lt.lat_idx];
                }
                let g = comp.obs_group[i];
                let d = y - mu;
                let ri = r_inv[g][ei];
                n_j += 1;
                sum_log_r += r_log[g][ei];
                quad_d += d * d * ri;
                for r in 0..q {
                    let zr = z_row[r];
                    if zr == 0.0 {
                        continue;
                    }
                    b_vec[r] += d * ri * zr;
                    for c in r..q {
                        let zc = z_row[c];
                        if zc != 0.0 {
                            a_mat[r][c] += ri * zr * zc;
                        }
                    }
                }
            }
        }
        if n_j == 0 {
            continue;
        }
        for r in 0..q {
            for c in 0..r {
                a_mat[r][c] = a_mat[c][r];
            }
        }
        let Some((a_inv, ld_a)) = spd_inv_logdet(&a_mat) else {
            return f64::NEG_INFINITY;
        };
        let mut b_ainv_b = 0.0;
        for r in 0..q {
            let mut s = 0.0;
            for c in 0..q {
                s += a_inv[r][c] * b_vec[c];
            }
            b_ainv_b += b_vec[r] * s;
        }
        let logdet_v = sum_log_r + ld_phi + ld_a;
        let quad = (quad_d - b_ainv_b).max(0.0);
        let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
        total_ll += cl_w * (-0.5 * (n_j as f64 * LN_2PI + logdet_v + quad));
    }
    total_ll
}

/// Compute converged per-cluster `(mu_c, sd_c)` for 1D Mean-Variance Adaptive Gauss-Hermite
/// quadrature (Stata 19 `mvaghermite`).
fn compute_1d_mvaghermite_nodes(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
    gh_nodes: &[f64],
    gh_weights: &[f64],
) -> Option<(Vec<f64>, Vec<f64>)> {
    let (_, l_phi, _, _) = build_latent_phi(comp, theta)?;
    let sd0 = l_phi[0][0];
    let n_eq = endog.len();
    let mut eq_aux: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_eq);
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            if matches!(es.family, GsemFamily::Gaussian) && aux1 <= 1e-10 {
                return None;
            }
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            if matches!(es.family, GsemFamily::Ordinal) {
                for k in 1..cuts.len() {
                    if cuts[k] <= cuts[k - 1] + 1e-10 {
                        return None;
                    }
                }
            }
            gaux.push((aux1, cuts));
        }
        eq_aux.push(gaux);
    }

    let gh_logw: Vec<f64> = gh_weights.iter().map(|w| w.ln()).collect();
    let k_pts = gh_nodes.len();
    let mut mus = Vec::with_capacity(comp.clusters.len());
    let mut sds = Vec::with_capacity(comp.clusters.len());
    let mut fixed_eta_buf: Vec<(usize, usize, f64)> = Vec::new();
    let mut lterms = vec![0.0; k_pts];

    for (_, rows) in &comp.clusters {
        let first_i = rows[0];
        let mut lat_shift0 = 0.0;
        for &(pi, ref xv) in &comp.lat_struct_terms[0] {
            lat_shift0 += theta[pi] * xv[first_i];
        }
        fixed_eta_buf.clear();
        for &i in rows {
            let g = comp.obs_group[i];
            for ei in 0..n_eq {
                let ed = &comp.eqs[ei];
                if ed.y[i].is_none() && ed.ud[i].is_none() {
                    continue;
                }
                let gc = &ed.gc[g][0];
                if !gc.rhs_ok[i] {
                    continue;
                }
                fixed_eta_buf.push((ei, i, eval_eq_eta(gc, theta, i)));
            }
        }

        let mut prec_init = 1.0;
        let mut rhs_init = 0.0;
        for &(ei, i, eta0) in &fixed_eta_buf {
            if matches!(endog[ei].family, GsemFamily::Gaussian)
                && matches!(endog[ei].link, GsemLink::Identity)
                && endog[ei].udepvar.is_none()
                && endog[ei].lcensored.is_none()
                && endog[ei].rcensored.is_none()
            {
                if let Some(y) = comp.eqs[ei].y[i] {
                    let g = comp.obs_group[i];
                    let mut lam_z = 0.0;
                    for lt in &comp.eqs[ei].gc[g][0].latent_terms {
                        let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                        lam_z += theta[lt.param_idx] * mult * sd0;
                    }
                    let ri = 1.0 / eq_aux[g][ei].0.max(1e-10);
                    let mu0 = eta0
                        + comp.eqs[ei].off[i].unwrap_or(0.0)
                        + (lam_z / sd0.max(1e-12)) * lat_shift0;
                    prec_init += lam_z * lam_z * ri;
                    rhs_init += lam_z * (y - mu0) * ri;
                }
            }
        }

        let eval_cond_z1 = |zk: f64| -> f64 {
            let u0 = lat_shift0 + sd0 * zk;
            let mut s = 0.0;
            for &(ei, i, eta0) in &fixed_eta_buf {
                let ed = &comp.eqs[ei];
                if ed.is_mlogit {
                    continue;
                }
                let g = comp.obs_group[i];
                let gc = &ed.gc[g][0];
                let mut eta = eta0;
                for lt in &gc.latent_terms {
                    let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                    eta += theta[lt.param_idx] * mult * u0;
                }
                s += obs_log_dens_trials(
                    &endog[ei],
                    ed.y[i],
                    eta,
                    eq_aux[g][ei].0,
                    &eq_aux[g][ei].1,
                    (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                    ed.tr[i],
                );
            }
            if !comp.mlogit_groups.is_empty() {
                for &(base, ref lvl_eqs) in &comp.mlogit_groups {
                    let first_ei = lvl_eqs[0].1;
                    let y_col = &comp.eqs[first_ei].y;
                    let mut etas = [0.0f64; 16];
                    let n_cat = (1 + lvl_eqs.len()).min(16);
                    for &i in rows {
                        let Some(y) = y_col[i] else { continue };
                        let yi = y.round() as i64;
                        let g = comp.obs_group[i];
                        let mut ok = true;
                        let mut match_pos = if yi == base { Some(0) } else { None };
                        etas[0] = 0.0;
                        for (k, &(lv, ei)) in lvl_eqs.iter().enumerate() {
                            if k + 1 >= n_cat {
                                break;
                            }
                            let gc = &comp.eqs[ei].gc[g][0];
                            if !gc.rhs_ok[i] {
                                ok = false;
                                break;
                            }
                            let mut eta = eval_eq_eta(gc, theta, i);
                            for lt in &gc.latent_terms {
                                let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                                eta += theta[lt.param_idx] * mult * u0;
                            }
                            etas[k + 1] = eta;
                            if lv == yi {
                                match_pos = Some(k + 1);
                            }
                        }
                        if ok {
                            if let Some(pos) = match_pos {
                                s += etas[pos] - log_sum_exp(&etas[..n_cat]);
                            }
                        }
                    }
                }
            }
            s
        };

        let mut mu = rhs_init / prec_init;
        let mut sd = (1.0 / prec_init).sqrt().clamp(1e-4, 20.0);
        for _ in 0..30 {
            let lsd = sd.ln();
            for k in 0..k_pts {
                let t = gh_nodes[k];
                let zk = mu + sd * t;
                lterms[k] = gh_logw[k] + lsd + 0.5 * (t * t - zk * zk) + eval_cond_z1(zk);
            }
            let lse = log_sum_exp(&lterms);
            let mut new_mu = 0.0;
            for k in 0..k_pts {
                let w = (lterms[k] - lse).exp();
                new_mu += w * (mu + sd * gh_nodes[k]);
            }
            let mut new_var = 0.0;
            for k in 0..k_pts {
                let w = (lterms[k] - lse).exp();
                let d = (mu + sd * gh_nodes[k]) - new_mu;
                new_var += w * d * d;
            }
            let new_sd = new_var.max(1e-10).sqrt().clamp(1e-4, 20.0);
            let delta = (new_mu - mu).abs() + (new_sd - sd).abs();
            mu = new_mu;
            sd = new_sd;
            if !mu.is_finite() || !sd.is_finite() {
                return None;
            }
            if delta < 1e-12 {
                break;
            }
        }
        mus.push(mu);
        sds.push(sd);
    }
    Some((mus, sds))
}

/// Evaluate 1D shifted-scaled GH log-likelihood holding per-cluster `(mus, sds)` fixed.
fn eval_gsem_1d_fixed_ms_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
    gh_nodes: &[f64],
    gh_weights: &[f64],
    mus: &[f64],
    sds: &[f64],
) -> f64 {
    let Some((_, l_phi, _, _)) = build_latent_phi(comp, theta) else {
        return f64::NEG_INFINITY;
    };
    let sd0 = l_phi[0][0];
    let n_eq = endog.len();
    let mut eq_aux: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_eq);
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            if matches!(es.family, GsemFamily::Gaussian) && aux1 <= 1e-10 {
                return f64::NEG_INFINITY;
            }
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            if matches!(es.family, GsemFamily::Ordinal) {
                for k in 1..cuts.len() {
                    if cuts[k] <= cuts[k - 1] + 1e-10 {
                        return f64::NEG_INFINITY;
                    }
                }
            }
            gaux.push((aux1, cuts));
        }
        eq_aux.push(gaux);
    }

    let gh_logw: Vec<f64> = gh_weights.iter().map(|w| w.ln()).collect();
    let k_pts = gh_nodes.len();
    let mut total_ll = 0.0;
    let mut fixed_eta_buf: Vec<(usize, usize, f64)> = Vec::new();
    let mut lterms = vec![0.0; k_pts];

    for (ci, (_, rows)) in comp.clusters.iter().enumerate() {
        let first_i = rows[0];
        let mut lat_shift0 = 0.0;
        for &(pi, ref xv) in &comp.lat_struct_terms[0] {
            lat_shift0 += theta[pi] * xv[first_i];
        }
        fixed_eta_buf.clear();
        for &i in rows {
            let g = comp.obs_group[i];
            for ei in 0..n_eq {
                let ed = &comp.eqs[ei];
                if ed.y[i].is_none() && ed.ud[i].is_none() {
                    continue;
                }
                let gc = &ed.gc[g][0];
                if !gc.rhs_ok[i] {
                    continue;
                }
                fixed_eta_buf.push((ei, i, eval_eq_eta(gc, theta, i)));
            }
        }
        let mu = mus[ci];
        let sd = sds[ci];
        let lsd = sd.ln();
        for k in 0..k_pts {
            let t = gh_nodes[k];
            let zk = mu + sd * t;
            let u0 = lat_shift0 + sd0 * zk;
            let mut s = 0.0;
            for &(ei, i, eta0) in &fixed_eta_buf {
                let ed = &comp.eqs[ei];
                if ed.is_mlogit {
                    continue;
                }
                let g = comp.obs_group[i];
                let gc = &ed.gc[g][0];
                let mut eta = eta0;
                for lt in &gc.latent_terms {
                    let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                    eta += theta[lt.param_idx] * mult * u0;
                }
                s += obs_log_dens_trials(
                    &endog[ei],
                    ed.y[i],
                    eta,
                    eq_aux[g][ei].0,
                    &eq_aux[g][ei].1,
                    (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                    ed.tr[i],
                );
            }
            if !comp.mlogit_groups.is_empty() {
                for &(base, ref lvl_eqs) in &comp.mlogit_groups {
                    let first_ei = lvl_eqs[0].1;
                    let y_col = &comp.eqs[first_ei].y;
                    let mut etas = [0.0f64; 16];
                    let n_cat = (1 + lvl_eqs.len()).min(16);
                    for &i in rows {
                        let Some(y) = y_col[i] else { continue };
                        let yi = y.round() as i64;
                        let g = comp.obs_group[i];
                        let mut ok = true;
                        let mut match_pos = if yi == base { Some(0) } else { None };
                        etas[0] = 0.0;
                        for (m, &(lv, ei)) in lvl_eqs.iter().enumerate() {
                            if m + 1 >= n_cat {
                                break;
                            }
                            let gc = &comp.eqs[ei].gc[g][0];
                            if !gc.rhs_ok[i] {
                                ok = false;
                                break;
                            }
                            let mut eta = eval_eq_eta(gc, theta, i);
                            for lt in &gc.latent_terms {
                                let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                                eta += theta[lt.param_idx] * mult * u0;
                            }
                            etas[m + 1] = eta;
                            if lv == yi {
                                match_pos = Some(m + 1);
                            }
                        }
                        if ok {
                            if let Some(pos) = match_pos {
                                s += etas[pos] - log_sum_exp(&etas[..n_cat]);
                            }
                        }
                    }
                }
            }
            lterms[k] = gh_logw[k] + lsd + 0.5 * (t * t - zk * zk) + s;
        }
        let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
        total_ll += cl_w * log_sum_exp(&lterms);
    }
    total_ll
}

/// Evaluate single-level OR 2-level continuous latent model via adaptive MV-AGHQ.
fn eval_gsem_latent_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    _latents: &[GsemLatentSpec],
    theta: &[f64],
    gh_nodes: &[f64],
    gh_weights: &[f64],
) -> f64 {
    let q = comp.lat_var_idx.len();
    let Some((_, l_phi, _, _)) = build_latent_phi(comp, theta) else {
        return f64::NEG_INFINITY;
    };

    // Validate eq aux & cutpoints once per group
    let n_eq = endog.len();
    let mut eq_aux: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_eq);
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            if matches!(es.family, GsemFamily::Gaussian) && aux1 <= 1e-10 {
                return f64::NEG_INFINITY;
            }
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            if matches!(es.family, GsemFamily::Ordinal) {
                for k in 1..cuts.len() {
                    if cuts[k] <= cuts[k - 1] + 1e-10 {
                        return f64::NEG_INFINITY;
                    }
                }
            }
            gaux.push((aux1, cuts));
        }
        eq_aux.push(gaux);
    }

    let gh_logw: Vec<f64> = gh_weights.iter().map(|w| w.ln()).collect();
    let k_pts = gh_nodes.len();
    let mut total_ll = 0.0;
    let mut lat_shift = vec![0.0; q];

    // Helper: evaluate conditional log p(y_j | u + lat_shift) given fixed_eta buffer
    let mut fixed_eta_buf: Vec<(usize, usize, f64)> = Vec::new(); // (ei, i, eta0)

    for (_, rows) in &comp.clusters {
        let first_i = rows[0];
        for li in 0..q {
            let mut sh = 0.0;
            for &(pi, ref xv) in &comp.lat_struct_terms[li] {
                sh += theta[pi] * xv[first_i];
            }
            lat_shift[li] = sh;
        }
        fixed_eta_buf.clear();
        for &i in rows {
            let g = comp.obs_group[i];
            for ei in 0..n_eq {
                let ed = &comp.eqs[ei];
                if ed.y[i].is_none() && ed.ud[i].is_none() {
                    continue;
                }
                let gc = &ed.gc[g][0];
                if !gc.rhs_ok[i] {
                    continue;
                }
                fixed_eta_buf.push((ei, i, eval_eq_eta(gc, theta, i)));
            }
        }

        let eval_cond_z = |z: &[f64]| -> f64 {
            let mut u_base = [0.0f64; 8];
            for r in 0..q {
                let mut ur = lat_shift[r];
                for c in 0..=r {
                    ur += l_phi[r][c] * z[c];
                }
                u_base[r] = ur;
            }
            let mut u = u_base;
            if comp.lat_lat_terms.iter().any(|v| !v.is_empty()) {
                for _ in 0..2 {
                    let prev = u;
                    for r in 0..q {
                        let mut ur = u_base[r];
                        for &(src, pi) in &comp.lat_lat_terms[r] {
                            ur += theta[pi] * prev[src];
                        }
                        u[r] = ur;
                    }
                }
            }
            let mut s = 0.0;
            for &(ei, i, eta0) in &fixed_eta_buf {
                let ed = &comp.eqs[ei];
                if ed.is_mlogit {
                    continue;
                }
                let g = comp.obs_group[i];
                let gc = &ed.gc[g][0];
                let mut eta = eta0;
                for lt in &gc.latent_terms {
                    let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                    eta += theta[lt.param_idx] * mult * u[lt.lat_idx];
                }
                s += obs_log_dens_trials(
                    &endog[ei],
                    ed.y[i],
                    eta,
                    eq_aux[g][ei].0,
                    &eq_aux[g][ei].1,
                    (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                    ed.tr[i],
                );
            }
            // Joint multinomial logit equations with random effects
            if !comp.mlogit_groups.is_empty() {
                for &(base, ref lvl_eqs) in &comp.mlogit_groups {
                    let first_ei = lvl_eqs[0].1;
                    let y_col = &comp.eqs[first_ei].y;
                    let mut etas = [0.0f64; 16];
                    let n_cat = (1 + lvl_eqs.len()).min(16);
                    for &i in rows {
                        let Some(y) = y_col[i] else { continue };
                        let yi = y.round() as i64;
                        let g = comp.obs_group[i];
                        let mut ok = true;
                        let mut match_pos = if yi == base { Some(0) } else { None };
                        etas[0] = 0.0;
                        for (k, &(lv, ei)) in lvl_eqs.iter().enumerate() {
                            if k + 1 >= n_cat {
                                break;
                            }
                            let gc = &comp.eqs[ei].gc[g][0];
                            if !gc.rhs_ok[i] {
                                ok = false;
                                break;
                            }
                            let mut eta = eval_eq_eta(gc, theta, i);
                            for lt in &gc.latent_terms {
                                let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                                eta += theta[lt.param_idx] * mult * u[lt.lat_idx];
                            }
                            etas[k + 1] = eta;
                            if lv == yi {
                                match_pos = Some(k + 1);
                            }
                        }
                        if ok {
                            if let Some(pos) = match_pos {
                                s += etas[pos] - log_sum_exp(&etas[..n_cat]);
                            }
                        }
                    }
                }
            }
            s
        };

        // Initial guess for posterior mode from any uncensored Gaussian outcomes (exact!)
        if q == 1 {
            let sd0 = l_phi[0][0];
            let mut prec_init = 1.0;
            let mut rhs_init = 0.0;
            for &(ei, i, eta0) in &fixed_eta_buf {
                if matches!(endog[ei].family, GsemFamily::Gaussian)
                    && matches!(endog[ei].link, GsemLink::Identity)
                    && endog[ei].udepvar.is_none()
                    && endog[ei].lcensored.is_none()
                    && endog[ei].rcensored.is_none()
                {
                    if let Some(y) = comp.eqs[ei].y[i] {
                        let g = comp.obs_group[i];
                        let mut lam_z = 0.0;
                        for lt in &comp.eqs[ei].gc[g][0].latent_terms {
                            let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                            lam_z += theta[lt.param_idx] * mult * sd0;
                        }
                        let ri = 1.0 / eq_aux[g][ei].0.max(1e-10);
                        let mu0 = eta0
                            + comp.eqs[ei].off[i].unwrap_or(0.0)
                            + (lam_z / sd0.max(1e-12)) * lat_shift[0];
                        prec_init += lam_z * lam_z * ri;
                        rhs_init += lam_z * (y - mu0) * ri;
                    }
                }
            }
            // Mean-Variance Adaptive Gauss-Hermite quadrature (Stata 19 mvaghermite)
            let mut mu = rhs_init / prec_init;
            let mut sd = (1.0 / prec_init).sqrt().clamp(1e-4, 20.0);
            let mut lterms = vec![0.0; k_pts];
            for _ in 0..30 {
                let lsd = sd.ln();
                for k in 0..k_pts {
                    let t = gh_nodes[k];
                    let zk = mu + sd * t;
                    lterms[k] = gh_logw[k] + lsd + 0.5 * (t * t - zk * zk) + eval_cond_z(&[zk]);
                }
                let lse = log_sum_exp(&lterms);
                let mut new_mu = 0.0;
                for k in 0..k_pts {
                    let w = (lterms[k] - lse).exp();
                    new_mu += w * (mu + sd * gh_nodes[k]);
                }
                let mut new_var = 0.0;
                for k in 0..k_pts {
                    let w = (lterms[k] - lse).exp();
                    let d = (mu + sd * gh_nodes[k]) - new_mu;
                    new_var += w * d * d;
                }
                let new_sd = new_var.max(1e-10).sqrt().clamp(1e-4, 20.0);
                let delta = (new_mu - mu).abs() + (new_sd - sd).abs();
                mu = new_mu;
                sd = new_sd;
                if delta < 1e-12 {
                    break;
                }
            }
            let lsd = sd.ln();
            for k in 0..k_pts {
                let t = gh_nodes[k];
                let zk = mu + sd * t;
                lterms[k] = gh_logw[k] + lsd + 0.5 * (t * t - zk * zk) + eval_cond_z(&[zk]);
            }
            let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
            total_ll += cl_w * log_sum_exp(&lterms);
        } else if q == 2 && (3..=11).contains(&k_pts) {
            let has_gauss = endog.iter().any(|e| matches!(e.family, GsemFamily::Gaussian));
            let has_mlogit = !comp.mlogit_groups.is_empty();
            if !has_gauss && !has_mlogit {
                // Fast exact hoisted 2D GH in standardized z-space for non-Gaussian q=2 models (Examples 31g, 32g).
                // Map any structural latent-to-latent edges `u = B*u + lat_shift + e` to exact reduced form:
                //   mean_u = (I - B)^{-1} lat_shift,  Sigma_u = (I - B)^{-1} Phi (I - B)^{-T},  l_eff = chol(Sigma_u).
                let (mean_u, l_eff) = if comp.lat_lat_terms[0].is_empty() && comp.lat_lat_terms[1].is_empty() {
                    ([lat_shift[0], lat_shift[1]], [[l_phi[0][0], 0.0], [l_phi[1][0], l_phi[1][1]]])
                } else {
                    let mut b = [[0.0f64; 2]; 2];
                    for r in 0..2 {
                        for &(src, pi) in &comp.lat_lat_terms[r] {
                            if src < 2 {
                                b[r][src] += theta[pi];
                            }
                        }
                    }
                    let m00 = 1.0 - b[0][0];
                    let m01 = -b[0][1];
                    let m10 = -b[1][0];
                    let m11 = 1.0 - b[1][1];
                    let det = m00 * m11 - m01 * m10;
                    if det.abs() < 1e-12 || !det.is_finite() {
                        return f64::NEG_INFINITY;
                    }
                    let inv = [[m11 / det, -m01 / det], [-m10 / det, m00 / det]];
                    let mu0 = inv[0][0] * lat_shift[0] + inv[0][1] * lat_shift[1];
                    let mu1 = inv[1][0] * lat_shift[0] + inv[1][1] * lat_shift[1];
                    // Phi = L_phi * L_phi^T; M = inv * L_phi; Sigma_u = M * M^T
                    let ml00 = inv[0][0] * l_phi[0][0] + inv[0][1] * l_phi[1][0];
                    let ml01 = inv[0][1] * l_phi[1][1];
                    let ml10 = inv[1][0] * l_phi[0][0] + inv[1][1] * l_phi[1][0];
                    let ml11 = inv[1][1] * l_phi[1][1];
                    let s00 = ml00 * ml00 + ml01 * ml01;
                    let s10 = ml10 * ml00 + ml11 * ml01;
                    let s11 = ml10 * ml10 + ml11 * ml11;
                    if s00 <= 1e-12 || !s00.is_finite() {
                        return f64::NEG_INFINITY;
                    }
                    let c00 = s00.sqrt();
                    let c10 = s10 / c00;
                    let rem = s11 - c10 * c10;
                    if rem <= 1e-12 || !rem.is_finite() {
                        return f64::NEG_INFINITY;
                    }
                    let c11 = rem.sqrt();
                    ([mu0, mu1], [[c00, 0.0], [c10, c11]])
                };
                let no_lat1_in = l_eff[1][0].abs() < 1e-14;
                let ll_eq_at = |ei: usize, i: usize, eta0: f64, u0: f64, u1: f64| -> f64 {
                    let ed = &comp.eqs[ei];
                    let g = comp.obs_group[i];
                    let gc = &ed.gc[g][0];
                    let mut eta = eta0;
                    for lt in &gc.latent_terms {
                        let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                        let uval = if lt.lat_idx == 0 { u0 } else { u1 };
                        eta += theta[lt.param_idx] * mult * uval;
                    }
                    obs_log_dens_trials(
                        &endog[ei],
                        ed.y[i],
                        eta,
                        eq_aux[g][ei].0,
                        &eq_aux[g][ei].1,
                        (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                        ed.tr[i],
                    )
                };
                // Partition items in this cluster into depends-only-on-z0, depends-only-on-z1, and joint
                let mut only0 = Vec::new();
                let mut only1 = Vec::new();
                let mut both = Vec::new();
                for &(ei, i, eta0) in &fixed_eta_buf {
                    let ed = &comp.eqs[ei];
                    if ed.is_mlogit {
                        continue;
                    }
                    let gc = &ed.gc[comp.obs_group[i]][0];
                    let uses0 = gc.latent_terms.iter().any(|lt| lt.lat_idx == 0);
                    let uses1 = gc.latent_terms.iter().any(|lt| lt.lat_idx == 1);
                    if uses0 && !uses1 {
                        only0.push((ei, i, eta0));
                    } else if uses1 && !uses0 && no_lat1_in {
                        only1.push((ei, i, eta0));
                    } else {
                        both.push((ei, i, eta0));
                    }
                }
                let compute_u = |z0: f64, z1: f64| -> (f64, f64) {
                    (
                        mean_u[0] + l_eff[0][0] * z0,
                        mean_u[1] + l_eff[1][0] * z0 + l_eff[1][1] * z1,
                    )
                };
                let mut ll_o0 = vec![0.0; k_pts];
                if !only0.is_empty() {
                    for k1 in 0..k_pts {
                        let u0 = mean_u[0] + l_eff[0][0] * gh_nodes[k1];
                        let mut s = 0.0;
                        for &(ei, i, eta0) in &only0 {
                            s += ll_eq_at(ei, i, eta0, u0, 0.0);
                        }
                        ll_o0[k1] = s;
                    }
                }
                let mut ll_o1 = vec![0.0; k_pts];
                if !only1.is_empty() {
                    for k2 in 0..k_pts {
                        let u1 = mean_u[1] + l_eff[1][1] * gh_nodes[k2];
                        let mut s = 0.0;
                        for &(ei, i, eta0) in &only1 {
                            s += ll_eq_at(ei, i, eta0, 0.0, u1);
                        }
                        ll_o1[k2] = s;
                    }
                }
                let mut lterms = Vec::with_capacity(k_pts * k_pts);
                for k1 in 0..k_pts {
                    let z0 = gh_nodes[k1];
                    let base1 = gh_logw[k1] + ll_o0[k1];
                    for k2 in 0..k_pts {
                        let z1 = gh_nodes[k2];
                        let mut s = base1 + gh_logw[k2] + ll_o1[k2];
                        if !both.is_empty() {
                            let (u0, u1) = compute_u(z0, z1);
                            for &(ei, i, eta0) in &both {
                                s += ll_eq_at(ei, i, eta0, u0, u1);
                            }
                        }
                        lterms.push(s);
                    }
                }
                let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
                total_ll += cl_w * log_sum_exp(&lterms);
                continue;
            }
            // 2D Adaptive MV-AGHQ for mixed/Gaussian/mlogit q=2 models
            let mut z_hat = [0.0f64; 2];
            let h = 1e-3;
            let lp2 = |z: [f64; 2]| -> f64 { -0.5 * (z[0] * z[0] + z[1] * z[1]) + eval_cond_z(&z) };
            let mut h00;
            let mut h11;
            for _ in 0..3 {
                let f0 = lp2(z_hat);
                let fp0 = lp2([z_hat[0] + h, z_hat[1]]);
                let fm0 = lp2([z_hat[0] - h, z_hat[1]]);
                let fp1 = lp2([z_hat[0], z_hat[1] + h]);
                let fm1 = lp2([z_hat[0], z_hat[1] - h]);
                let g0 = (fp0 - fm0) / (2.0 * h);
                let g1 = (fp1 - fm1) / (2.0 * h);
                h00 = (-(fp0 - 2.0 * f0 + fm0) / (h * h)).max(1e-4);
                h11 = (-(fp1 - 2.0 * f0 + fm1) / (h * h)).max(1e-4);
                let s0 = (g0 / h00).clamp(-4.0, 4.0);
                let s1 = (g1 / h11).clamp(-4.0, 4.0);
                if s0.abs() + s1.abs() < 1e-3 {
                    break;
                }
                let mut alpha = 1.0;
                let mut accepted = false;
                while alpha > 1e-3 {
                    let zn = [z_hat[0] + alpha * s0, z_hat[1] + alpha * s1];
                    if lp2(zn) >= f0 - 1e-12 {
                        z_hat = zn;
                        accepted = true;
                        break;
                    }
                    alpha *= 0.5;
                }
                if !accepted {
                    break;
                }
            }
            // Final full Hessian (including cross-derivative) at mode
            let f0 = lp2(z_hat);
            let fp0 = lp2([z_hat[0] + h, z_hat[1]]);
            let fm0 = lp2([z_hat[0] - h, z_hat[1]]);
            let fp1 = lp2([z_hat[0], z_hat[1] + h]);
            let fm1 = lp2([z_hat[0], z_hat[1] - h]);
            let fpp = lp2([z_hat[0] + h, z_hat[1] + h]);
            let fpm = lp2([z_hat[0] + h, z_hat[1] - h]);
            let fmp = lp2([z_hat[0] - h, z_hat[1] + h]);
            let fmm = lp2([z_hat[0] - h, z_hat[1] - h]);
            h00 = (-(fp0 - 2.0 * f0 + fm0) / (h * h)).max(1e-4);
            h11 = (-(fp1 - 2.0 * f0 + fm1) / (h * h)).max(1e-4);
            let h01 = -(fpp - fpm - fmp + fmm) / (4.0 * h * h);
            let det = h00 * h11 - h01 * h01;
            let nh = if det > 1e-8 {
                [[h00, h01], [h01, h11]]
            } else {
                [[h00, 0.0], [0.0, h11]]
            };
            // Inverse negative Hessian covariance S = nh^{-1}, Cholesky L_j L_j' = S
            let det = nh[0][0] * nh[1][1] - nh[0][1] * nh[1][0];
            let (s00, s01, s11) = if det > 1e-10 {
                (nh[1][1] / det, -nh[0][1] / det, nh[0][0] / det)
            } else {
                (1.0 / nh[0][0].max(1e-4), 0.0, 1.0 / nh[1][1].max(1e-4))
            };
            let l00 = s00.max(1e-10).sqrt();
            let l10 = s01 / l00;
            let l11 = (s11 - l10 * l10).max(1e-10).sqrt();
            let log_det_l = (l00 * l11).ln();
            let mut lterms = Vec::with_capacity(k_pts * k_pts);
            for k1 in 0..k_pts {
                let t1 = gh_nodes[k1];
                for k2 in 0..k_pts {
                    let t2 = gh_nodes[k2];
                    let z0 = z_hat[0] + l00 * t1;
                    let z1 = z_hat[1] + l10 * t1 + l11 * t2;
                    lterms.push(
                        gh_logw[k1]
                            + gh_logw[k2]
                            + log_det_l
                            + 0.5 * (t1 * t1 + t2 * t2 - z0 * z0 - z1 * z1)
                            + eval_cond_z(&[z0, z1]),
                    );
                }
            }
            let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
            total_ll += cl_w * log_sum_exp(&lterms);
        } else {
            // Laplace approximation in standardized z space for q >= 3
            let lp = |z: &[f64]| -> Option<f64> {
                let mut prior = 0.0;
                for i in 0..q {
                    prior += std_norm_log_pdf(z[i]);
                }
                let v = prior + eval_cond_z(z);
                if v.is_finite() { Some(v) } else { None }
            };
            let z0 = vec![0.0; q];
            let (z_hat, lp_hat, _, _) = maximize_bfgs(&lp, &z0, 30, 1e-5);
            let mut neg_h = vec![vec![0.0; q]; q];
            let mut zp = z_hat.clone();
            let h = 1e-3;
            for i in 0..q {
                zp[i] = z_hat[i] + h;
                let fp = lp(&zp).unwrap_or(lp_hat);
                zp[i] = z_hat[i] - h;
                let fm = lp(&zp).unwrap_or(lp_hat);
                zp[i] = z_hat[i];
                neg_h[i][i] = (-(fp - 2.0 * lp_hat + fm) / (h * h)).max(1e-6);
            }
            let ld = spd_inv_logdet(&neg_h).map(|x| x.1).unwrap_or(0.0);
            let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
            total_ll += cl_w * (lp_hat + 0.5 * q as f64 * LN_2PI - 0.5 * ld);
        }
    }
    total_ll
}

/// Nested 1D×1D quadrature for 2-level measurement model:
/// one cluster-level latent (e.g. `M1[school]`) + one obs-level latent (e.g. `MathAb`) — Example 30g.
fn eval_gsem_obs_plus_cluster_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    latents: &[GsemLatentSpec],
    theta: &[f64],
    gh_nodes: &[f64],
    gh_weights: &[f64],
) -> f64 {
    let obs_li = latents.iter().position(|l| l.level_parts.is_empty()).unwrap();
    let cl_li = latents.iter().position(|l| l.level_parts.len() == 1).unwrap();
    let v_obs = theta[comp.lat_var_idx[obs_li]];
    let v_cl = theta[comp.lat_var_idx[cl_li]];
    if v_obs <= 1e-8 || v_cl <= 1e-8 || !v_obs.is_finite() || !v_cl.is_finite() {
        return f64::NEG_INFINITY;
    }
    let sd_obs = v_obs.sqrt();
    let sd_cl = v_cl.sqrt();
    let n_eq = endog.len();
    let mut eq_aux: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_eq);
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            gaux.push((aux1, cuts));
        }
        eq_aux.push(gaux);
    }
    let gh_logw: Vec<f64> = gh_weights.iter().map(|w| w.ln()).collect();
    let k_pts = gh_nodes.len();
    let mut total = 0.0;
    let mut outer = vec![0.0; k_pts];
    let mut inner = vec![0.0; k_pts];

    for (_, rows) in &comp.clusters {
        for k_cl in 0..k_pts {
            let u_cl = sd_cl * gh_nodes[k_cl];
            let mut cl_ll = 0.0;
            for &i in rows {
                for k_ob in 0..k_pts {
                    let u_ob = sd_obs * gh_nodes[k_ob];
                    let mut obs_ll = 0.0;
                    for ei in 0..n_eq {
                        let ed = &comp.eqs[ei];
                        if ed.y[i].is_none() && ed.ud[i].is_none() {
                            continue;
                        }
                        let g = comp.obs_group[i];
                        let gc = &ed.gc[g][0];
                        if !gc.rhs_ok[i] {
                            continue;
                        }
                        let mut eta = eval_eq_eta(gc, theta, i);
                        for lt in &gc.latent_terms {
                            let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                            let uval = if lt.lat_idx == cl_li { u_cl } else { u_ob };
                            eta += theta[lt.param_idx] * mult * uval;
                        }
                        obs_ll += obs_log_dens_trials(
                            &endog[ei],
                            ed.y[i],
                            eta,
                            eq_aux[g][ei].0,
                            &eq_aux[g][ei].1,
                            (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                            ed.tr[i],
                        );
                    }
                    inner[k_ob] = gh_logw[k_ob] + obs_ll;
                }
                cl_ll += log_sum_exp(&inner);
            }
            outer[k_cl] = gh_logw[k_cl] + cl_ll;
        }
        let cl_w = rows.first().map(|&r| comp.obs_weights[r]).unwrap_or(1.0);
        total += cl_w * log_sum_exp(&outer);
    }
    total
}

/// 3-level nested quadrature (Example 39g: `M1[nation] M2[nation>region]`).
#[allow(clippy::too_many_arguments)]
fn eval_gsem_3level_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    latents: &[GsemLatentSpec],
    theta: &[f64],
    gh_nodes: &[f64],
    gh_weights: &[f64],
    _pmap: &HashMap<String, usize>,
) -> f64 {
    let outer_li = latents.iter().position(|l| l.level_parts.len() == 1).unwrap_or(0);
    let inner_li = latents
        .iter()
        .position(|l| l.level_parts.len() >= 2)
        .unwrap_or(if outer_li == 0 { 1 } else { 0 });
    if outer_li == inner_li
        || outer_li >= comp.lat_var_idx.len()
        || inner_li >= comp.lat_var_idx.len()
    {
        return f64::NEG_INFINITY;
    }
    let v1 = theta[comp.lat_var_idx[outer_li]];
    let v2 = theta[comp.lat_var_idx[inner_li]];
    if v1 <= 1e-8 || v2 <= 1e-8 {
        return f64::NEG_INFINITY;
    }
    let s1 = v1.sqrt();
    let s2 = v2.sqrt();
    let n_eq = endog.len();
    let mut eq_aux_g: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_eq);
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            gaux.push((aux1, cuts));
        }
        eq_aux_g.push(gaux);
    }
    let gh_logw: Vec<f64> = gh_weights.iter().map(|w| w.ln()).collect();

    let mut fixed_eta: Vec<Vec<f64>> = vec![vec![0.0; comp.n_obs]; n_eq];
    for (ei, fe_row) in fixed_eta.iter_mut().enumerate().take(n_eq) {
        let ed = &comp.eqs[ei];
        for (i, slot) in fe_row.iter_mut().enumerate().take(comp.n_obs) {
            let g = comp.obs_group[i];
            *slot = eval_eq_eta(&ed.gc[g][0], theta, i);
        }
    }

    let mut total = 0.0;
    if !comp.tree_3level.is_empty() {
        let k_pts = gh_nodes.len();
        let eval_sub_adaptive = |rows: &[usize], u1: f64| -> f64 {
            let eval_u2 = |z2: f64| -> f64 {
                let u2 = s2 * z2;
                let mut rll = 0.0;
                for &i in rows {
                    let g = comp.obs_group[i];
                    let wi = comp.obs_weights[i];
                    for (ei, es) in endog.iter().enumerate() {
                        let ed = &comp.eqs[ei];
                        if ed.y[i].is_none() && ed.ud[i].is_none() {
                            continue;
                        }
                        let gc = &ed.gc[g][0];
                        if !gc.rhs_ok[i] {
                            continue;
                        }
                        let mut eta = fixed_eta[ei][i];
                        for lt in &gc.latent_terms {
                            let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                            let u_val = if lt.lat_idx == outer_li {
                                u1
                            } else if lt.lat_idx == inner_li {
                                u2
                            } else {
                                0.0
                            };
                            eta += theta[lt.param_idx] * mult * u_val;
                        }
                        rll += wi
                            * obs_log_dens_trials(
                                es,
                                ed.y[i],
                                eta,
                                eq_aux_g[g][ei].0,
                                &eq_aux_g[g][ei].1,
                                (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                                ed.tr[i],
                            );
                    }
                }
                rll
            };
            let mut z_hat = 0.0f64;
            let h = 1e-4;
            let mut nh = 1.0f64;
            for _ in 0..8 {
                let f0 = -0.5 * z_hat * z_hat + eval_u2(z_hat);
                let fp = -0.5 * (z_hat + h) * (z_hat + h) + eval_u2(z_hat + h);
                let fm = -0.5 * (z_hat - h) * (z_hat - h) + eval_u2(z_hat - h);
                let g = (fp - fm) / (2.0 * h);
                nh = (-(fp - 2.0 * f0 + fm) / (h * h)).max(1e-4);
                let step = (g / nh).clamp(-4.0, 4.0);
                if step.abs() < 1e-5 {
                    break;
                }
                z_hat += step;
            }
            let sig = (1.0 / nh.max(1e-4)).sqrt();
            let lsig = sig.ln();
            let mut inner = Vec::with_capacity(k_pts);
            for k2 in 0..k_pts {
                let t2 = gh_nodes[k2];
                let z2 = z_hat + sig * t2;
                inner.push(gh_logw[k2] + lsig + 0.5 * (t2 * t2 - z2 * z2) + eval_u2(z2));
            }
            log_sum_exp(&inner)
        };
        for subs in &comp.tree_3level {
            let eval_u1 = |z1: f64| -> f64 {
                let u1 = s1 * z1;
                let mut sub_sum = 0.0;
                for rows in subs {
                    sub_sum += eval_sub_adaptive(rows, u1);
                }
                sub_sum
            };
            let mut z1_hat = 0.0f64;
            let h = 1e-3;
            let mut nh1 = 1.0f64;
            for _ in 0..5 {
                let f0 = -0.5 * z1_hat * z1_hat + eval_u1(z1_hat);
                let fp = -0.5 * (z1_hat + h) * (z1_hat + h) + eval_u1(z1_hat + h);
                let fm = -0.5 * (z1_hat - h) * (z1_hat - h) + eval_u1(z1_hat - h);
                let g = (fp - fm) / (2.0 * h);
                nh1 = (-(fp - 2.0 * f0 + fm) / (h * h)).max(1e-4);
                let step = (g / nh1).clamp(-4.0, 4.0);
                if step.abs() < 1e-4 {
                    break;
                }
                z1_hat += step;
            }
            let sig1 = (1.0 / nh1.max(1e-4)).sqrt();
            let lsig1 = sig1.ln();
            let mut outer = Vec::with_capacity(k_pts);
            for k1 in 0..k_pts {
                let t1 = gh_nodes[k1];
                let z1 = z1_hat + sig1 * t1;
                outer.push(gh_logw[k1] + lsig1 + 0.5 * (t1 * t1 - z1 * z1) + eval_u1(z1));
            }
            total += log_sum_exp(&outer);
        }
        return total;
    }
    for (_, rows) in &comp.clusters {
        let mut outer = Vec::with_capacity(gh_nodes.len());
        for (k1, &z1) in gh_nodes.iter().enumerate() {
            let u1 = s1 * z1;
            let mut inner = Vec::with_capacity(gh_nodes.len());
            for (k2, &z2) in gh_nodes.iter().enumerate() {
                let u2 = s2 * z2;
                let mut rll = 0.0;
                for &i in rows {
                    let g = comp.obs_group[i];
                    let wi = comp.obs_weights[i];
                    for (ei, es) in endog.iter().enumerate() {
                        let ed = &comp.eqs[ei];
                        if ed.y[i].is_none() && ed.ud[i].is_none() {
                            continue;
                        }
                        let gc = &ed.gc[g][0];
                        if !gc.rhs_ok[i] {
                            continue;
                        }
                        let mut eta = fixed_eta[ei][i];
                        for lt in &gc.latent_terms {
                            let mult = lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                            let u_val = if lt.lat_idx == outer_li {
                                u1
                            } else if lt.lat_idx == inner_li {
                                u2
                            } else {
                                0.0
                            };
                            eta += theta[lt.param_idx] * mult * u_val;
                        }
                        rll += wi
                            * obs_log_dens_trials(
                                es,
                                ed.y[i],
                                eta,
                                eq_aux_g[g][ei].0,
                                &eq_aux_g[g][ei].1,
                                (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                                ed.tr[i],
                            );
                    }
                }
                inner.push(gh_logw[k2] + rll);
            }
            outer.push(gh_logw[k1] + log_sum_exp(&inner));
        }
        total += log_sum_exp(&outer);
    }
    total
}

/// Exact marginal Gaussian likelihood for crossed random intercepts (`M1[pid] M2[sid]`, Example 40g).
fn eval_gsem_crossed_laplace_ll(
    endog: &[GsemEndogSpec],
    latents: &[GsemLatentSpec],
    params: &[GsemParamMeta],
    theta: &[f64],
    var_data: &HashMap<String, Vec<Option<f64>>>,
    n_obs: usize,
    pmap: &HashMap<String, usize>,
) -> f64 {
    let es = &endog[0];
    let v_e = get_aux_for_eq(params, theta, &es.var, 0, 0, true).0;
    let v1 = find_eq_param(pmap, theta, "/", &format!("var({})", latents[0].full_name));
    let v2 = find_eq_param(pmap, theta, "/", &format!("var({})", latents[1].full_name));
    if v_e <= 1e-8 || v1 <= 1e-8 || v2 <= 1e-8 {
        return f64::NEG_INFINITY;
    }
    // Exact crossed random-intercept Gaussian marginal log-likelihood via sparse Cholesky / Woodbury:
    // y - Xb ~ N(0, v_e I + v1 Z1 Z1' + v2 Z2 Z2').
    let g1_var = &latents[0].level_parts[0];
    let g2_var = &latents[1].level_parts[0];
    let mut map1: HashMap<i64, usize> = HashMap::new();
    let mut map2: HashMap<i64, usize> = HashMap::new();
    let mut id1 = Vec::with_capacity(n_obs);
    let mut id2 = Vec::with_capacity(n_obs);
    let mut r = Vec::with_capacity(n_obs);
    for i in 0..n_obs {
        let Some(y) = var_data.get(&es.var).and_then(|v| v[i]) else { continue };
        let Some(eta) = eval_fixed_eta(es, params, theta, 0, 0, var_data, i) else { continue };
        let k1 = var_data.get(g1_var).and_then(|v| v[i]).map(|x| x.round() as i64).unwrap_or(0);
        let k2 = var_data.get(g2_var).and_then(|v| v[i]).map(|x| x.round() as i64).unwrap_or(0);
        let next1 = map1.len();
        let i1 = *map1.entry(k1).or_insert(next1);
        let next2 = map2.len();
        let i2 = *map2.entry(k2).or_insert(next2);
        id1.push(i1);
        id2.push(i2);
        r.push(y - eta);
    }
    let m1 = map1.len();
    let m2 = map2.len();
    let n = r.len();
    // Absorb m1 (larger dimension) analytically using Schur complement to reduce to m2 x m2!
    let mut cnt1 = vec![0.0; m1];
    let mut sum_r1 = vec![0.0; m1];
    let mut sum_r2 = vec![0.0; m2];
    let mut cnt2 = vec![0.0; m2];
    let mut rtr = 0.0;
    for i in 0..n {
        cnt1[id1[i]] += 1.0;
        sum_r1[id1[i]] += r[i];
        cnt2[id2[i]] += 1.0;
        sum_r2[id2[i]] += r[i];
        rtr += r[i] * r[i];
    }
    let inv_ve = 1.0 / v_e;
    // Diagonal block A11 = (1/v1) I + (1/v_e) diag(cnt1)
    let a11_inv: Vec<f64> = cnt1.iter().map(|&c| 1.0 / (1.0 / v1 + c * inv_ve)).collect();
    let ld_a11: f64 = a11_inv.iter().map(|&x| -x.ln()).sum();

    // Cross block C = Z2' Z1 / v_e (m2 x m1), compute Schur S = A22 - C A11^{-1} C' (m2 x m2)
    let mut s_mat = vec![vec![0.0; m2]; m2];
    for j in 0..m2 {
        s_mat[j][j] = 1.0 / v2 + cnt2[j] * inv_ve;
    }
    // Group obs by pid (id1) to accumulate C_j1 * a11_inv[p] * C_k1
    let mut by_pid: Vec<Vec<usize>> = vec![Vec::new(); m1];
    for i in 0..n {
        by_pid[id1[i]].push(id2[i]);
    }
    let mut c_a11_rhs = vec![0.0; m2];
    for p in 0..m1 {
        let wt = a11_inv[p] * inv_ve * inv_ve;
        let rhs_p = sum_r1[p] * inv_ve * a11_inv[p];
        for &j in &by_pid[p] {
            c_a11_rhs[j] += inv_ve * rhs_p;
            for &k in &by_pid[p] {
                s_mat[j][k] -= wt;
            }
        }
    }
    let Some((s_inv, ld_s)) = spd_inv_logdet(&s_mat) else {
        return f64::NEG_INFINITY;
    };
    let rhs2: Vec<f64> = (0..m2).map(|j| sum_r2[j] * inv_ve - c_a11_rhs[j]).collect();
    let mut u2 = vec![0.0; m2];
    for j in 0..m2 {
        for k in 0..m2 {
            u2[j] += s_inv[j][k] * rhs2[k];
        }
    }
    let mut u1_sum = 0.0;
    for i in 0..n {
        u1_sum += r[i] * inv_ve * (a11_inv[id1[i]] * (sum_r1[id1[i]] * inv_ve));
    }
    // Exact quadratic form r' V^{-1} r = r'r / ve - rhs1' A11^{-1} rhs1 - rhs2' S^{-1} rhs2
    let mut quad = rtr * inv_ve;
    for p in 0..m1 {
        let b1 = sum_r1[p] * inv_ve;
        quad -= b1 * b1 * a11_inv[p];
    }
    for j in 0..m2 {
        quad -= rhs2[j] * u2[j];
    }
    let _ = u1_sum;
    let logdet_v = n as f64 * v_e.ln() + m1 as f64 * v1.ln() + m2 as f64 * v2.ln() + ld_a11 + ld_s;
    -0.5 * (n as f64 * LN_2PI + logdet_v + quad)
}

fn find_eq_param(
    pmap: &HashMap<String, usize>,
    theta: &[f64],
    eq: &str,
    col: &str,
) -> f64 {
    let key = if eq == "/" {
        format!("/{col}")
    } else {
        format!("{eq}:{col}")
    };
    if let Some(&i) = pmap.get(&key) {
        return theta[i];
    }
    0.0
}

fn get_aux_for_eq(
    params: &[GsemParamMeta],
    theta: &[f64],
    target_var: &str,
    g: usize,
    c: usize,
    is_var: bool,
) -> (f64, Vec<f64>) {
    let mut aux = if is_var { 1.0 } else { 0.0 };
    let mut cuts = Vec::new();
    for (i, pm) in params.iter().enumerate() {
        if pm.is_aux && pm.target_var == target_var {
            let gm = pm.group_idx.map(|x| x == g).unwrap_or(true);
            let cm = pm.class_idx.map(|x| x == c).unwrap_or(true);
            if gm && cm {
                if pm.is_cut {
                    cuts.push(theta[i]);
                } else if !pm.is_cov {
                    aux = theta[i];
                }
            }
        }
    }
    (aux, cuts)
}

fn eval_fixed_eta(
    es: &GsemEndogSpec,
    params: &[GsemParamMeta],
    theta: &[f64],
    g: usize,
    c: usize,
    var_data: &HashMap<String, Vec<Option<f64>>>,
    i: usize,
) -> Option<f64> {
    let mut eta = 0.0;
    for (pi, p) in params.iter().enumerate() {
        if p.is_aux || p.target_var != es.var {
            continue;
        }
        if p.group_idx != Some(g) || p.class_idx != Some(c) {
            continue;
        }
        if let Some(ref sel) = es.selector {
            if sel.starts_with("out:") && p.eq != format!("{}.{}", &sel[4..], es.var) {
                continue;
            }
        }
        if p.is_cons {
            eta += theta[pi];
            continue;
        }
        let term = es.rhs_terms.iter().find(|t| {
            p.col == t.label
                || p.col.ends_with(&format!("#c.{}", t.label))
                || p.col.ends_with(&format!("#{}", t.label))
        });
        if let Some(t) = term {
            if t.is_latent {
                continue;
            }
            let x = eval_design_term_obs(t, var_data, i)?;
            eta += theta[pi] * x;
        }
    }
    Some(eta)
}

/// Marginal log-likelihood for latent class / latent profile / FMM models (compiled fast path).
fn eval_gsem_lclass_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
) -> f64 {
    let obs = eval_gsem_lclass_obs_ll_inner(comp, endog, theta, true);
    if obs.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut total = 0.0;
    for i in 0..comp.n_obs {
        total += comp.obs_weights[i] * obs[i];
    }
    total
}

fn eval_gsem_lclass_obs_ll(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
) -> Vec<f64> {
    let obs = eval_gsem_lclass_obs_ll_inner(comp, endog, theta, false);
    if obs.is_empty() {
        vec![f64::NAN; comp.n_obs]
    } else {
        obs
    }
}

fn eval_gsem_lclass_obs_ll_inner(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
    abort_on_bad: bool,
) -> Vec<f64> {
    let n_classes = comp.n_classes;
    let n_eq = endog.len();

    // Precompute per-group, per-class aux / cutpoints / LPA Cholesky once per objective call!
    let mut eq_aux: Vec<Vec<Vec<(f64, Vec<f64>)>>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_classes);
        for c in 0..n_classes {
            let mut caux = Vec::with_capacity(n_eq);
            for (ei, es) in endog.iter().enumerate() {
                let gc = &comp.eqs[ei].gc[g][c];
                let aux1 = gc
                    .aux_param
                    .map(|p| theta[p])
                    .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
                if matches!(es.family, GsemFamily::Gaussian) && aux1 <= 1e-8 {
                    return Vec::new();
                }
                let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
                if matches!(es.family, GsemFamily::Ordinal) {
                    for k in 1..cuts.len() {
                        if cuts[k] <= cuts[k - 1] + 1e-10 {
                            return Vec::new();
                        }
                    }
                }
                caux.push((aux1, cuts));
            }
            gaux.push(caux);
        }
        eq_aux.push(gaux);
    }

    let lpa_chol: Vec<(Vec<Vec<f64>>, f64)> = if comp.lpa_unstructured {
        let d = comp.lpa_gauss_eqs.len();
        let mut out = Vec::with_capacity(n_classes);
        for c in 0..n_classes {
            let mut sig = vec![vec![0.0; d]; d];
            for a in 0..d {
                sig[a][a] = eq_aux[0][c][comp.lpa_gauss_eqs[a]].0;
                for b in (a + 1)..d {
                    if let Some(ci) = comp.lpa_cov_idx[c][a][b] {
                        sig[a][b] = theta[ci];
                        sig[b][a] = theta[ci];
                    }
                }
            }
            let Some(res) = spd_inv_logdet(&sig) else {
                return Vec::new();
            };
            out.push(res);
        }
        out
    } else {
        Vec::new()
    };

    let d_gauss = comp.lpa_gauss_eqs.len();
    let mut logits = vec![0.0; n_classes];
    let mut log_comp = vec![0.0; n_classes];
    let mut diff = vec![0.0; d_gauss];
    let mut obs_ll = vec![0.0; comp.n_obs];

    for i in 0..comp.n_obs {
        let g = comp.obs_group[i];
        logits[0] = 0.0;
        for c in 1..n_classes {
            let mut l = comp.class_cons[c - 1].map(|p| theta[p]).unwrap_or(0.0);
            for &(pi, ref xv) in &comp.class_terms[c - 1] {
                l += theta[pi] * xv[i];
            }
            logits[c] = l;
        }
        let lse_p = log_sum_exp(&logits);
        for c in 0..n_classes {
            let mut lc_val = logits[c] - lse_p;
            if comp.lpa_unstructured {
                let (ref sinv, ld) = lpa_chol[c];
                for a in 0..d_gauss {
                    let ei = comp.lpa_gauss_eqs[a];
                    let y = comp.eqs[ei].y[i].unwrap_or(0.0);
                    let mu = eval_eq_eta(&comp.eqs[ei].gc[g][c], theta, i);
                    diff[a] = y - mu;
                }
                let mut q = 0.0;
                for a in 0..d_gauss {
                    let da = diff[a];
                    for b in 0..d_gauss {
                        q += da * sinv[a][b] * diff[b];
                    }
                }
                lc_val += -0.5 * (d_gauss as f64 * LN_2PI + ld + q);
            } else {
                for ei in 0..n_eq {
                    let ed = &comp.eqs[ei];
                    let Some(y) = ed.y[i] else { continue };
                    let gc = &ed.gc[g][c];
                    if !gc.rhs_ok[i] {
                        continue;
                    }
                    let eta = eval_eq_eta(gc, theta, i);
                    let (aux1, ref cuts) = eq_aux[g][c][ei];
                    lc_val += obs_log_dens_trials(
                        &endog[ei],
                        Some(y),
                        eta,
                        aux1,
                        cuts,
                        (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                        ed.tr[i],
                    );
                }
            }
            log_comp[c] = lc_val;
        }
        let ll_i = log_sum_exp(&log_comp);
        if abort_on_bad && !ll_i.is_finite() {
            return Vec::new();
        }
        obs_ll[i] = ll_i;
    }
    obs_ll
}

#[allow(clippy::too_many_arguments)]
fn apply_lclass_init(
    endog: &[GsemEndogSpec],
    params: &[GsemParamMeta],
    init_theta: &mut [f64],
    n_classes: usize,
    var_data: &HashMap<String, Vec<Option<f64>>>,
    n_obs: usize,
    user_classid: &Option<Vec<usize>>,
) {
    for es in endog {
        if let Some(ref ids) = user_classid {
            for c in 0..n_classes {
                let mut s = 0.0;
                let mut cnt = 0.0;
                if let Some(vd) = var_data.get(&es.var) {
                    for i in 0..n_obs {
                        if ids[i] == c {
                            if let Some(v) = vd[i] {
                                s += v;
                                cnt += 1.0;
                            }
                        }
                    }
                }
                if cnt > 0.0 {
                    let m = s / cnt;
                    for (pi, p) in params.iter().enumerate() {
                        if p.target_var == es.var && p.class_idx == Some(c) && p.is_cons {
                            init_theta[pi] = match es.family {
                                GsemFamily::Gaussian => m,
                                GsemFamily::Bernoulli => {
                                    let pr = m.clamp(0.05, 0.95);
                                    (pr / (1.0 - pr)).ln()
                                }
                                GsemFamily::Poisson => m.max(0.1).ln(),
                                _ => 0.0,
                            };
                        }
                    }
                }
            }
        } else {
            // Spread class intercepts symmetrically around sample mean to break label symmetry
            let mut vals: Vec<f64> = var_data
                .get(&es.var)
                .map(|vd| vd.iter().filter_map(|&v| v).collect())
                .unwrap_or_default();
            vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            if vals.is_empty() {
                continue;
            }
            for c in 0..n_classes {
                let q = (c as f64 + 0.5) / n_classes as f64;
                let idx = ((q * vals.len() as f64) as usize).min(vals.len() - 1);
                let val = vals[idx];
                for (pi, p) in params.iter().enumerate() {
                    if p.target_var == es.var && p.class_idx == Some(c) && p.is_cons {
                        init_theta[pi] = match es.family {
                            GsemFamily::Gaussian => val,
                            GsemFamily::Bernoulli => -0.8 + 1.6 * (c as f64 / (n_classes - 1).max(1) as f64),
                            GsemFamily::Poisson => (val.max(0.2)).ln(),
                            _ => 0.0,
                        };
                    }
                }
            }
        }
    }
}

fn compute_lclass_posteriors(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    theta: &[f64],
) -> (Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n_obs = comp.n_obs;
    let n_classes = comp.n_classes;
    let n_eq = endog.len();
    let mut priors = vec![vec![0.0; n_classes]; n_obs];
    let mut posts = vec![vec![0.0; n_classes]; n_obs];
    let mut mean_pr = vec![0.0; n_classes];

    let mut eq_aux: Vec<Vec<Vec<(f64, Vec<f64>)>>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_classes);
        for c in 0..n_classes {
            let mut caux = Vec::with_capacity(n_eq);
            for (ei, es) in endog.iter().enumerate() {
                let gc = &comp.eqs[ei].gc[g][c];
                let aux1 = gc
                    .aux_param
                    .map(|p| theta[p])
                    .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
                let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
                caux.push((aux1, cuts));
            }
            gaux.push(caux);
        }
        eq_aux.push(gaux);
    }

    let lpa_chol: Vec<Option<(Vec<Vec<f64>>, f64)>> = if comp.lpa_unstructured {
        let d = comp.lpa_gauss_eqs.len();
        (0..n_classes)
            .map(|c| {
                let mut sig = vec![vec![0.0; d]; d];
                for a in 0..d {
                    sig[a][a] = eq_aux[0][c][comp.lpa_gauss_eqs[a]].0.max(1e-8);
                    for b in (a + 1)..d {
                        if let Some(ci) = comp.lpa_cov_idx[c][a][b] {
                            sig[a][b] = theta[ci];
                            sig[b][a] = theta[ci];
                        }
                    }
                }
                spd_inv_logdet(&sig)
            })
            .collect()
    } else {
        Vec::new()
    };

    let d_gauss = comp.lpa_gauss_eqs.len();
    let mut logits = vec![0.0; n_classes];
    let mut lcomp = vec![0.0; n_classes];
    let mut diff = vec![0.0; d_gauss];

    let mut wsum = 0.0;
    for i in 0..n_obs {
        let wi = comp.obs_weights.get(i).copied().unwrap_or(1.0);
        wsum += wi;
        let g = comp.obs_group[i];
        logits[0] = 0.0;
        for c in 1..n_classes {
            let mut l = comp.class_cons[c - 1].map(|p| theta[p]).unwrap_or(0.0);
            for &(pi, ref xv) in &comp.class_terms[c - 1] {
                l += theta[pi] * xv[i];
            }
            logits[c] = l;
        }
        let lse_p = log_sum_exp(&logits);
        for c in 0..n_classes {
            let pr = (logits[c] - lse_p).exp();
            priors[i][c] = pr;
            mean_pr[c] += wi * pr;
            let mut lc_val = logits[c] - lse_p;
            if comp.lpa_unstructured {
                if let Some(Some((ref sinv, ld))) = lpa_chol.get(c) {
                    for a in 0..d_gauss {
                        let ei = comp.lpa_gauss_eqs[a];
                        let y = comp.eqs[ei].y[i].unwrap_or(0.0);
                        let mu = eval_eq_eta(&comp.eqs[ei].gc[g][c], theta, i);
                        diff[a] = y - mu;
                    }
                    let mut q = 0.0;
                    for a in 0..d_gauss {
                        let da = diff[a];
                        for b in 0..d_gauss {
                            q += da * sinv[a][b] * diff[b];
                        }
                    }
                    lc_val += -0.5 * (d_gauss as f64 * LN_2PI + ld + q);
                }
            } else {
                for ei in 0..n_eq {
                    let ed = &comp.eqs[ei];
                    let Some(y) = ed.y[i] else { continue };
                    let gc = &ed.gc[g][c];
                    if !gc.rhs_ok[i] {
                        continue;
                    }
                    let eta = eval_eq_eta(gc, theta, i);
                    let (aux1, ref cuts) = eq_aux[g][c][ei];
                    lc_val += obs_log_dens_trials(
                        &endog[ei],
                        Some(y),
                        eta,
                        aux1,
                        cuts,
                        (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                        ed.tr[i],
                    );
                }
            }
            lcomp[c] = lc_val;
        }
        let lse_c = log_sum_exp(&lcomp);
        for c in 0..n_classes {
            posts[i][c] = (lcomp[c] - lse_c).exp();
        }
    }
    let denom_w = if wsum > 0.0 { wsum } else { n_obs.max(1) as f64 };
    for v in &mut mean_pr {
        *v /= denom_w;
    }
    (mean_pr, priors, posts)
}

fn compute_eb_scores(
    comp: &CompiledGsem,
    endog: &[GsemEndogSpec],
    latents: &[GsemLatentSpec],
    theta: &[f64],
    gh_nodes: &[f64],
    gh_weights: &[f64],
    all_gauss_uncensored: bool,
) -> (HashMap<String, HashMap<String, f64>>, HashMap<String, HashMap<String, f64>>) {
    let mut means: HashMap<String, HashMap<String, f64>> = HashMap::new();
    let mut modes: HashMap<String, HashMap<String, f64>> = HashMap::new();
    let n_eq = endog.len();
    let mut eq_aux: Vec<Vec<(f64, Vec<f64>)>> = Vec::with_capacity(comp.n_groups);
    for g in 0..comp.n_groups {
        let mut gaux = Vec::with_capacity(n_eq);
        for (ei, es) in endog.iter().enumerate() {
            let gc = &comp.eqs[ei].gc[g][0];
            let aux1 = gc
                .aux_param
                .map(|p| theta[p])
                .unwrap_or(if matches!(es.family, GsemFamily::Gaussian) { 1.0 } else { 0.0 });
            let cuts: Vec<f64> = gc.cut_params.iter().map(|&p| theta[p]).collect();
            gaux.push((aux1, cuts));
        }
        eq_aux.push(gaux);
    }
    let gh_logw: Vec<f64> = gh_weights.iter().map(|w| w.ln()).collect();

    if latents.len() >= 2 {
        let q = latents.len();
        let Some((phi, _, _, _)) = build_latent_phi(comp, theta) else {
            return (means, modes);
        };
        // Reduced-form structural latent mapping: u = B * u + shift + e  =>  u = H * (shift + e)
        let mut i_minus_b = vec![vec![0.0; q]; q];
        for r in 0..q {
            i_minus_b[r][r] = 1.0;
            for &(src_li, pi) in &comp.lat_lat_terms[r] {
                if src_li < q {
                    i_minus_b[r][src_li] -= theta[pi];
                }
            }
        }
        let h_rf = invert_matrix(&i_minus_b).unwrap_or_else(|_| {
            (0..q)
                .map(|r| (0..q).map(|c| if r == c { 1.0 } else { 0.0 }).collect())
                .collect()
        });
        let mut h_phi = vec![vec![0.0; q]; q];
        for r in 0..q {
            for c in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += h_rf[r][k] * phi[k][c];
                }
                h_phi[r][c] = s;
            }
        }
        let mut sigma_u = vec![vec![0.0; q]; q];
        for r in 0..q {
            for c in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += h_phi[r][k] * h_rf[c][k];
                }
                sigma_u[r][c] = s;
            }
        }
        let Some((sigma_u_inv, _)) = spd_inv_logdet(&sigma_u) else {
            return (means, modes);
        };
        let (gh_eb_n, gh_eb_w) = gauss_hermite_standard_normal(3);
        let gh_eb_logw: Vec<f64> = gh_eb_w.iter().map(|w| w.ln()).collect();
        let mut per_lat_means: Vec<HashMap<String, f64>> = (0..q).map(|_| HashMap::new()).collect();
        let mut per_lat_modes: Vec<HashMap<String, f64>> = (0..q).map(|_| HashMap::new()).collect();
        for (cid, rows) in &comp.clusters {
            let r0 = rows[0];
            let mut lat_shift = vec![0.0; q];
            for li in 0..q {
                for &(pi, ref xv) in &comp.lat_struct_terms[li] {
                    lat_shift[li] += theta[pi] * xv[r0];
                }
            }
            let mut u_mean = vec![0.0; q];
            for r in 0..q {
                let mut s = 0.0;
                for k in 0..q {
                    s += h_rf[r][k] * lat_shift[k];
                }
                u_mean[r] = s;
            }
            if all_gauss_uncensored {
                let mut prec = sigma_u_inv.clone();
                let mut rhs = vec![0.0; q];
                for r in 0..q {
                    for c in 0..q {
                        rhs[r] += sigma_u_inv[r][c] * u_mean[c];
                    }
                }
                let mut lam_vec = vec![0.0; q];
                for &i in rows {
                    let g = comp.obs_group[i];
                    for ei in 0..n_eq {
                        let ed = &comp.eqs[ei];
                        let Some(y) = ed.y[i] else { continue };
                        let gc = &ed.gc[g][0];
                        if !gc.rhs_ok[i] {
                            continue;
                        }
                        let eta = eval_eq_eta(gc, theta, i);
                        lam_vec.fill(0.0);
                        for lt in &gc.latent_terms {
                            lam_vec[lt.lat_idx] +=
                                theta[lt.param_idx] * lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                        }
                        let ri = 1.0 / eq_aux[g][ei].0.max(1e-10);
                        let resid = y - eta;
                        for r in 0..q {
                            if lam_vec[r] == 0.0 {
                                continue;
                            }
                            rhs[r] += lam_vec[r] * resid * ri;
                            for c in 0..q {
                                prec[r][c] += lam_vec[r] * lam_vec[c] * ri;
                            }
                        }
                    }
                }
                if let Ok(pinv) = invert_matrix(&prec) {
                    for li in 0..q {
                        let mut u_li = 0.0;
                        for c in 0..q {
                            u_li += pinv[li][c] * rhs[c];
                        }
                        if u_li.is_finite() {
                            per_lat_means[li].insert(cid.clone(), u_li);
                            per_lat_modes[li].insert(cid.clone(), u_li);
                        }
                    }
                }
            } else {
                let eval_post = |u: &[f64]| -> f64 {
                    let mut s = 0.0;
                    for r in 0..q {
                        let dr = u[r] - u_mean[r];
                        for c in 0..q {
                            s -= 0.5 * dr * sigma_u_inv[r][c] * (u[c] - u_mean[c]);
                        }
                    }
                    for &i in rows {
                        let g = comp.obs_group[i];
                        for ei in 0..n_eq {
                            let ed = &comp.eqs[ei];
                            if ed.y[i].is_none() && ed.ud[i].is_none() {
                                continue;
                            }
                            let gc = &ed.gc[g][0];
                            if !gc.rhs_ok[i] {
                                continue;
                            }
                            let mut eta = eval_eq_eta(gc, theta, i);
                            for lt in &gc.latent_terms {
                                eta += theta[lt.param_idx]
                                    * lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0)
                                    * u[lt.lat_idx];
                            }
                            s += obs_log_dens_trials(
                                &endog[ei],
                                ed.y[i],
                                eta,
                                eq_aux[g][ei].0,
                                &eq_aux[g][ei].1,
                                (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                                ed.tr[i],
                            );
                        }
                    }
                    s
                };
                let mut u_hat = u_mean.clone();
                let mut last_neg_h = sigma_u_inv.clone();
                let h = 1e-4;
                for _ in 0..12 {
                    let f0 = eval_post(&u_hat);
                    let mut grad = vec![0.0; q];
                    let mut neg_h = vec![vec![0.0; q]; q];
                    let mut up = u_hat.clone();
                    for a in 0..q {
                        up[a] = u_hat[a] + h;
                        let fp = eval_post(&up);
                        up[a] = u_hat[a] - h;
                        let fm = eval_post(&up);
                        up[a] = u_hat[a];
                        grad[a] = (fp - fm) / (2.0 * h);
                        neg_h[a][a] = (-(fp - 2.0 * f0 + fm) / (h * h)).max(1e-4);
                        for b in (a + 1)..q {
                            up[a] = u_hat[a] + h;
                            up[b] = u_hat[b] + h;
                            let fpp = eval_post(&up);
                            up[b] = u_hat[b] - h;
                            let fpm = eval_post(&up);
                            up[a] = u_hat[a] - h;
                            let fmm = eval_post(&up);
                            up[b] = u_hat[b] + h;
                            let fmp = eval_post(&up);
                            up[a] = u_hat[a];
                            up[b] = u_hat[b];
                            let hij = -(fpp - fpm - fmp + fmm) / (4.0 * h * h);
                            neg_h[a][b] = hij;
                            neg_h[b][a] = hij;
                        }
                    }
                    last_neg_h = neg_h.clone();
                    let Ok(hinv) = invert_matrix(&neg_h) else { break };
                    let mut step = vec![0.0; q];
                    let mut max_s = 0.0f64;
                    for a in 0..q {
                        let mut sa = 0.0;
                        for b in 0..q {
                            sa += hinv[a][b] * grad[b];
                        }
                        step[a] = sa.clamp(-5.0, 5.0);
                        max_s = max_s.max(step[a].abs());
                    }
                    if max_s < 1e-6 {
                        break;
                    }
                    for a in 0..q {
                        u_hat[a] += step[a];
                    }
                }
                let mut u_ebmean = u_hat.clone();
                if q == 2 {
                    if let Some((hinv, _)) = spd_inv_logdet(&last_neg_h) {
                        if let Some(l_post) = cholesky_spd(&hinv) {
                            let k = gh_eb_n.len();
                            let mut log_ws = Vec::with_capacity(k * k);
                            let mut pts: Vec<[f64; 2]> = Vec::with_capacity(k * k);
                            for k1 in 0..k {
                                let t1 = gh_eb_n[k1];
                                for k2 in 0..k {
                                    let t2 = gh_eb_n[k2];
                                    let u0 = u_hat[0] + l_post[0][0] * t1;
                                    let u1 = u_hat[1] + l_post[1][0] * t1 + l_post[1][1] * t2;
                                    let lw = gh_eb_logw[k1]
                                        + gh_eb_logw[k2]
                                        + 0.5 * (t1 * t1 + t2 * t2)
                                        + eval_post(&[u0, u1]);
                                    log_ws.push(lw);
                                    pts.push([u0, u1]);
                                }
                            }
                            let lse = log_sum_exp(&log_ws);
                            if lse.is_finite() {
                                let mut m0 = 0.0;
                                let mut m1 = 0.0;
                                for (idx, &lw) in log_ws.iter().enumerate() {
                                    let w = (lw - lse).exp();
                                    m0 += w * pts[idx][0];
                                    m1 += w * pts[idx][1];
                                }
                                if m0.is_finite() && m1.is_finite() {
                                    u_ebmean[0] = m0;
                                    u_ebmean[1] = m1;
                                }
                            }
                        }
                    }
                }
                for li in 0..q {
                    if u_hat[li].is_finite() {
                        per_lat_modes[li].insert(cid.clone(), u_hat[li]);
                    }
                    if u_ebmean[li].is_finite() {
                        per_lat_means[li].insert(cid.clone(), u_ebmean[li]);
                    }
                }
            }
        }
        for li in 0..q {
            means.insert(latents[li].full_name.clone(), per_lat_means[li].clone());
            modes.insert(latents[li].full_name.clone(), per_lat_modes[li].clone());
        }
        return (means, modes);
    }

    let ls = &latents[0];
    let sd = theta[comp.lat_var_idx[0]].max(1e-8).sqrt();
    let mut m_map = HashMap::new();
    let mut md_map = HashMap::new();
    for (cid, rows) in &comp.clusters {
        if all_gauss_uncensored {
            let mut prec = 1.0 / (sd * sd);
            let mut rhs = 0.0;
            for &i in rows {
                let g = comp.obs_group[i];
                for ei in 0..n_eq {
                    let ed = &comp.eqs[ei];
                    let Some(y) = ed.y[i] else { continue };
                    let gc = &ed.gc[g][0];
                    if !gc.rhs_ok[i] {
                        continue;
                    }
                    let eta = eval_eq_eta(gc, theta, i);
                    let mut lam = 0.0;
                    for lt in &gc.latent_terms {
                        lam += theta[lt.param_idx] * lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0);
                    }
                    let ri = 1.0 / eq_aux[g][ei].0.max(1e-10);
                    prec += lam * lam * ri;
                    rhs += lam * (y - eta) * ri;
                }
            }
            let ebm = rhs / prec;
            m_map.insert(cid.clone(), ebm);
            md_map.insert(cid.clone(), ebm);
            continue;
        }
        let eval_cond = |u: f64| -> f64 {
            let mut s = 0.0;
            for &i in rows {
                let g = comp.obs_group[i];
                for ei in 0..n_eq {
                    let ed = &comp.eqs[ei];
                    if ed.y[i].is_none() && ed.ud[i].is_none() {
                        continue;
                    }
                    let gc = &ed.gc[g][0];
                    if !gc.rhs_ok[i] {
                        continue;
                    }
                    let mut eta = eval_eq_eta(gc, theta, i);
                    for lt in &gc.latent_terms {
                        eta += theta[lt.param_idx] * lt.mult.as_ref().map(|m| m[i]).unwrap_or(1.0) * u;
                    }
                    s += obs_log_dens_trials(
                        &endog[ei],
                        ed.y[i],
                        eta,
                        eq_aux[g][ei].0,
                        &eq_aux[g][ei].1,
                        (ed.exp[i], ed.off[i], ed.lc[i], ed.rc[i], ed.ud[i], ed.fl[i], ed.lt[i]),
                        ed.tr[i],
                    );
                }
            }
            s
        };
        // Find 1D posterior mode in z-space
        let mut z_hat = 0.0f64;
        let h = 1e-4;
        let mut neg_h = 1.0f64;
        for _ in 0..10 {
            let f0 = -0.5 * z_hat * z_hat + eval_cond(sd * z_hat);
            let fp = -0.5 * (z_hat + h) * (z_hat + h) + eval_cond(sd * (z_hat + h));
            let fm = -0.5 * (z_hat - h) * (z_hat - h) + eval_cond(sd * (z_hat - h));
            let grad = (fp - fm) / (2.0 * h);
            let nh = (-(fp - 2.0 * f0 + fm) / (h * h)).max(1e-4);
            neg_h = nh;
            let step = (grad / nh).clamp(-5.0, 5.0);
            if step.abs() < 1e-6 {
                break;
            }
            z_hat += step;
        }
        let sigma_hat = (1.0 / neg_h.max(1e-4)).sqrt();
        let mut lterms = Vec::with_capacity(gh_nodes.len());
        let mut uvals = Vec::with_capacity(gh_nodes.len());
        for k in 0..gh_nodes.len() {
            let t = gh_nodes[k];
            let zk = z_hat + sigma_hat * t;
            lterms.push(gh_logw[k] + 0.5 * (t * t - zk * zk) + eval_cond(sd * zk));
            uvals.push(sd * zk);
        }
        let lse = log_sum_exp(&lterms);
        let mut ebm = 0.0;
        for (k, &lt) in lterms.iter().enumerate() {
            ebm += (lt - lse).exp() * uvals[k];
        }
        m_map.insert(cid.clone(), ebm);
        md_map.insert(cid.clone(), sd * z_hat);
    }
    means.insert(ls.full_name.clone(), m_map);
    modes.insert(ls.full_name.clone(), md_map);
    (means, modes)
}

pub fn build_gsem_r_table(fit: &GsemFitResult, opts: &SemModelSpec) -> StataMatrix {
    let m = fit.params.len();
    let svy_df = fit.svy_info.and_then(|(_, _, _, df)| if df > 0 { Some(df as f64) } else { None });
    let crit = if let Some(df) = svy_df {
        crate::regression::t_inv_two_sided(1.0 - opts.level / 100.0, df)
    } else {
        normal_inv_cdf(0.5 + opts.level / 200.0)
    };
    let mut flat = vec![f64::NAN; 9 * m];
    for i in 0..m {
        let b = fit.theta[i];
        let se = fit.vce_mat[i][i].max(0.0).sqrt();
        let eform = opts.eform && !fit.params[i].is_cons && !fit.params[i].is_aux;
        flat[i] = if eform { b.exp() } else { b };
        flat[m + i] = if se > 0.0 {
            if eform { b.exp() * se } else { se }
        } else {
            f64::NAN
        };
        if se > 0.0 {
            let z = b / se;
            flat[2 * m + i] = z;
            flat[3 * m + i] = if let Some(df) = svy_df {
                crate::regression::t_two_sided_p(z.abs(), df)
            } else {
                2.0 * (1.0 - normal_cdf(z.abs()))
            };
            let lo = b - crit * se;
            let hi = b + crit * se;
            flat[4 * m + i] = if eform { lo.exp() } else { lo };
            flat[5 * m + i] = if eform { hi.exp() } else { hi };
        }
        flat[6 * m + i] = svy_df.unwrap_or(f64::NAN);
        flat[7 * m + i] = crit;
        flat[8 * m + i] = if eform { 1.0 } else { 0.0 };
    }
    StataMatrix {
        rows: 9,
        cols: m,
        data: flat,
        row_names: vec!["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
            .into_iter()
            .map(|s| s.to_string())
            .collect(),
        row_eqs: vec![String::new(); 9],
        col_names: fit.params.iter().map(|p| p.col.clone()).collect(),
        col_eqs: fit.params.iter().map(|p| p.eq.clone()).collect(),
    }
}

fn strip_gsem_group_class_tags(
    col: &str,
    group_var: Option<&str>,
    lclass_name: Option<&str>,
    is_cons: bool,
) -> String {
    let is_gc_tag = |s: &str| -> bool {
        if let Some((num_part, vname)) = s.split_once('.') {
            let clean = num_part
                .trim_end_matches("bn")
                .trim_end_matches('b')
                .trim_end_matches('n');
            if clean.is_empty() || !clean.chars().all(|c| c.is_ascii_digit()) {
                return false;
            }
            group_var == Some(vname) || lclass_name == Some(vname)
        } else {
            false
        }
    };
    let mut s = col;
    // Iteratively strip leading `<num>[bn|b|n].<gc_var>#` segments (class + group prefixes).
    while let Some((head, tail)) = s.split_once('#') {
        if is_gc_tag(head) {
            s = tail;
        } else {
            break;
        }
    }
    // Strip leading `<num>[bn|b|n].<gc_var>:` colon prefix (e.g. `1.grp:cov(e.y1,e.y2)`).
    if let Some((head, tail)) = s.split_once(':') {
        if is_gc_tag(head) {
            s = tail;
        }
    }
    // Strip trailing `#<num>[bn|b|n].<gc_var>` suffix (e.g. `studytime:ln_p#1bn.drug`).
    while let Some((head, tail)) = s.rsplit_once('#') {
        if is_gc_tag(tail) {
            s = head;
        } else {
            break;
        }
    }
    if is_cons && !s.contains('#') && is_gc_tag(s) {
        "_cons".to_string()
    } else {
        s.to_string()
    }
}

pub fn print_gsem_result(fit: &GsemFitResult, opts: &SemModelSpec) {
    let level = opts.level;
    let svy_df = fit.svy_info.and_then(|(_, _, _, df)| if df > 0 { Some(df as f64) } else { None });
    let zcrit = if let Some(df) = svy_df {
        crate::regression::t_inv_two_sided(1.0 - level / 100.0, df)
    } else {
        normal_inv_cdf(0.5 + level / 200.0)
    };
    let n_reported = fit.effective_n_obs().round() as usize;
    if !opts.noheader {
        println!();
        println!(
            "{:<48} Number of obs = {:>10}",
            "Generalized structural equation model", n_reported
        );
        println!("Log likelihood = {:>12.5}", fit.ll);
    }
    if opts.notable {
        return;
    }
    let vce_lbl = if fit.svy_info.is_some() {
        "Linearized"
    } else {
        match &fit.spec.vce {
            SemVce::Robust | SemVce::Cluster(_) => "Robust",
            SemVce::Opg => "OPG",
            _ => "OIM",
        }
    };
    let (stat_hdr, p_hdr) = if svy_df.is_some() { ("t", "P>|t|") } else { ("z", "P>|z|") };
    println!("------------------------------------------------------------------------------");
    println!(
        "{:<18} | {:>11} {:>10} {:>7} {:>6} {:>11} {:>11}",
        "",
        if opts.eform { "exp(b)" } else { "Coefficient" },
        format!("{vce_lbl} std. err."),
        stat_hdr,
        p_hdr,
        format!("[{level:.0}% conf."),
        "interval]"
    );
    println!("-------------------+----------------------------------------------------------");
    let mut cur_eq = String::new();
    let order: Vec<usize> = if opts.byparm && (fit.n_groups > 1 || fit.n_classes > 1) {
        let mut eq_rank: HashMap<&str, usize> = HashMap::new();
        for (idx, es) in fit.endog.iter().enumerate() {
            eq_rank.entry(es.var.as_str()).or_insert(idx);
        }
        let mut idxs: Vec<usize> = (0..fit.params.len()).collect();
        idxs.sort_by(|&a, &b| {
            let pa = &fit.params[a];
            let pb = &fit.params[b];
            let ra = eq_rank.get(pa.eq.as_str()).copied().unwrap_or(usize::MAX);
            let rb = eq_rank.get(pb.eq.as_str()).copied().unwrap_or(usize::MAX);
            let ba = strip_gsem_group_class_tags(
                &pa.col,
                fit.group_var.as_deref(),
                fit.lclass_name.as_deref(),
                pa.is_cons,
            );
            let bb = strip_gsem_group_class_tags(
                &pb.col,
                fit.group_var.as_deref(),
                fit.lclass_name.as_deref(),
                pb.is_cons,
            );
            pa.is_aux
                .cmp(&pb.is_aux)
                .then_with(|| ra.cmp(&rb))
                .then_with(|| pa.eq.cmp(&pb.eq))
                .then_with(|| pa.is_cons.cmp(&pb.is_cons))
                .then_with(|| ba.cmp(&bb))
                .then_with(|| pa.group_idx.unwrap_or(0).cmp(&pb.group_idx.unwrap_or(0)))
                .then_with(|| pa.class_idx.unwrap_or(0).cmp(&pb.class_idx.unwrap_or(0)))
                .then_with(|| a.cmp(&b))
        });
        idxs
    } else {
        (0..fit.params.len()).collect()
    };
    for i in order {
        let pm = &fit.params[i];
        if !pm.is_aux && pm.eq != cur_eq {
            cur_eq = pm.eq.clone();
            println!("{:<18} |", cur_eq);
        }
        let b = fit.theta[i];
        let se = fit.vce_mat[i][i].max(0.0).sqrt();
        let disp_b = if opts.eform && !pm.is_cons && !pm.is_aux { b.exp() } else { b };
        let disp_se = if opts.eform && !pm.is_cons && !pm.is_aux { b.exp() * se } else { se };
        let tail = if pm.is_fixed || se <= 0.0 {
            "(constrained)".to_string()
        } else {
            let z = b / se;
            let pv = if let Some(df) = svy_df {
                crate::regression::t_two_sided_p(z.abs(), df)
            } else {
                2.0 * (1.0 - normal_cdf(z.abs()))
            };
            let lo = b - zcrit * se;
            let hi = b + zcrit * se;
            let (dlo, dhi) = if opts.eform && !pm.is_cons && !pm.is_aux { (lo.exp(), hi.exp()) } else { (lo, hi) };
            format!("{:>10.7} {:>7.2} {:>6.3} {:>11.7} {:>11.7}", disp_se, z, pv, dlo, dhi)
        };
        let row_lbl = &pm.col;
        if opts.coeflegend {
            println!("{:>18} | {:>11.7}  _b[{}]", row_lbl, disp_b, pm.name);
        } else {
            println!("{:>18} | {:>11.7} {}", row_lbl, disp_b, tail);
        }
    }
    println!("------------------------------------------------------------------------------");
}
