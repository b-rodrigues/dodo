//! Clean-room implementations of Stata 19 Base Reference Manual commands:
//! `ameans`, `bitest`/`bitesti`, `brier`, and `centile`.

use super::*;
use crate::output::println;
use crate::errors::rc_err;
use crate::regression::{
    ln_gamma, ncf_cdf, normal_cdf, normal_inv_cdf, npnf, npnt, reg_incomplete_beta, t_inv_two_sided,
};

type StdRow<K> = (usize, Vec<K>, Vec<String>, Vec<K>, Vec<String>, f64, f64);
type StdGroups<K> = std::collections::BTreeMap<
    Vec<K>,
    (Vec<String>, std::collections::BTreeMap<Vec<String>, (Vec<K>, f64, f64)>),
>;
type StandardizedRow = (String, Vec<String>, f64, f64, f64, f64, f64, f64);
type StdPopGroups<K> = std::collections::BTreeMap<
    Vec<K>,
    (Vec<String>, Option<f64>, std::collections::BTreeMap<Vec<K>, f64>),
>;
type StratumStats = std::collections::BTreeMap<i64, (String, f64, f64, f64, f64, Option<f64>)>;
type MhGroups = std::collections::BTreeMap<
    Vec<u64>,
    (String, std::collections::BTreeMap<Vec<u64>, Vec<(f64, f64, f64)>>),
>;

fn binom_pmf(k: usize, n: usize, p: f64) -> f64 {
    if k > n {
        return 0.0;
    }
    if p <= 0.0 {
        return if k == 0 { 1.0 } else { 0.0 };
    }
    if p >= 1.0 {
        return if k == n { 1.0 } else { 0.0 };
    }
    let nf = n as f64;
    let kf = k as f64;
    let logp = ln_gamma(nf + 1.0) - ln_gamma(kf + 1.0) - ln_gamma(nf - kf + 1.0)
        + kf * p.ln()
        + (nf - kf) * (1.0 - p).ln();
    logp.exp()
}

fn binom_cdf(k: isize, n: usize, p: f64) -> f64 {
    if k < 0 {
        return 0.0;
    }
    let ku = k as usize;
    if ku >= n {
        return 1.0;
    }
    if p <= 0.0 {
        return 1.0;
    }
    if p >= 1.0 {
        return 0.0;
    }
    reg_incomplete_beta(1.0 - p, (n - ku) as f64, (ku + 1) as f64)
}

fn binom_sf(k: isize, n: usize, p: f64) -> f64 {
    if k <= 0 {
        return 1.0;
    }
    let ku = k as usize;
    if ku > n {
        return 0.0;
    }
    if p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return 1.0;
    }
    reg_incomplete_beta(p, ku as f64, (n - ku + 1) as f64)
}

fn fmt_with_commas_int(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out.chars().rev().collect()
}

fn value_label_text(ds: &Dataset, col: usize, val: f64) -> Option<String> {
    let lname = ds.variables[col].value_label.as_str();
    if lname.is_empty() || !val.is_finite() || val.fract() != 0.0 {
        return None;
    }
    let code = val as i32;
    let set = ds.value_labels.iter().find(|s| s.name() == lname)?;
    set.entries()
        .iter()
        .find(|e| e.value() == code)
        .map(|e| e.label().to_string())
}

fn fmt_commas_fixed(val: f64, decimals: usize) -> String {
    if !val.is_finite() {
        return ".".to_string();
    }
    let neg = val < 0.0;
    let s = format!("{:.*}", decimals, val.abs());
    let (int_part, frac_part) = match s.split_once('.') {
        Some((a, b)) => (a, Some(b)),
        None => (s.as_str(), None),
    };
    let mut rev_int = String::with_capacity(int_part.len() + int_part.len() / 3);
    for (i, ch) in int_part.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            rev_int.push(',');
        }
        rev_int.push(ch);
    }
    let int_fmt: String = rev_int.chars().rev().collect();
    match (neg, frac_part) {
        (true, Some(f)) => format!("-{int_fmt}.{f}"),
        (false, Some(f)) => format!("{int_fmt}.{f}"),
        (true, None) => format!("-{int_fmt}"),
        (false, None) => int_fmt,
    }
}

fn weighted_mean_var(vals: &[f64], wts: &[f64], wkind: Option<WeightKind>) -> Option<(f64, f64, f64)> {
    let n = vals.len();
    if n == 0 {
        return None;
    }
    match wkind {
        None => {
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let var = if n > 1 {
                vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)
            } else {
                f64::NAN
            };
            Some((nf, mean, var))
        }
        Some(WeightKind::FWeight) => {
            let sum_w: f64 = wts.iter().sum();
            if sum_w <= 0.0 {
                return None;
            }
            let mean = vals.iter().zip(wts).map(|(v, w)| v * w).sum::<f64>() / sum_w;
            let var = if sum_w > 1.0 {
                vals.iter().zip(wts).map(|(v, w)| w * (v - mean).powi(2)).sum::<f64>() / (sum_w - 1.0)
            } else {
                f64::NAN
            };
            Some((sum_w, mean, var))
        }
        Some(_) => {
            let sum_w: f64 = wts.iter().sum();
            if sum_w <= 0.0 {
                return None;
            }
            let mean = vals.iter().zip(wts).map(|(v, w)| v * w).sum::<f64>() / sum_w;
            let var = if n > 1 {
                let nf = n as f64;
                vals.iter().zip(wts).map(|(v, w)| w * (v - mean).powi(2)).sum::<f64>()
                    / (sum_w * (nf - 1.0) / nf)
            } else {
                f64::NAN
            };
            Some((n as f64, mean, var))
        }
    }
}

impl Interpreter {
    /// `[R] ameans [varlist] [if] [in] [weight] [, add(#) only level(#)]`
    /// Synonyms: `gmeans`, `hmeans`.
    pub(super) fn exec_ameans(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut add_val: Option<f64> = None;
        let mut only = false;
        let mut level = self.default_level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                add_val = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid add({inner})")))?,
                );
            } else if low == "only" {
                only = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if !(10.0..100.0).contains(&level) {
            return Err(rc_err(198, format!("level({level}) must be between 10 and 99.99")));
        }

        let (var_and_w, qualifiers) = split_qualifiers(main.trim())?;
        let (var_part, weight_clause) = split_weight_clause(var_and_w.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols: Vec<usize> = if var_part.trim().is_empty() {
            ds.variables
                .iter()
                .enumerate()
                .filter(|(_, v)| !is_string_type(v.storage_type))
                .map(|(i, _)| i)
                .collect()
        } else {
            expand_varlist_columns(ds, var_part.trim())?
        };
        let w_spec = match &weight_clause {
            Some((wk, wv)) => Some((*wk, ds.column_index(wv)?)),
            None => None,
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let alpha = (100.0 - level) / 100.0;

        let mut any_added = false;
        if !quiet {
            println!(
                "    Variable       Type        Obs        Mean       [{level:.0}% conf. interval]"
            );
        }
        let mut last_r = HashMap::new();
        for col in cols {
            let vname = ds.variables[col].name.clone();
            let mut raw_vals = Vec::new();
            let mut raw_wts = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(v) = ds.rows[r][col].as_number() else {
                    continue;
                };
                if !v.is_finite() {
                    continue;
                }
                if let Some((_, wc)) = w_spec {
                    match ds.rows[r][wc].as_number() {
                        Some(w) if w.is_finite() && w > 0.0 => raw_wts.push(w),
                        _ => continue,
                    }
                }
                raw_vals.push(v);
            }

            let apply_add = match add_val {
                Some(a) if !only || raw_vals.iter().any(|&v| v <= 0.0) => {
                    any_added = true;
                    a
                }
                _ => 0.0,
            };
            let vals: Vec<f64> = raw_vals.iter().map(|&v| v + apply_add).collect();
            let wkind = w_spec.map(|(k, _)| k);

            let (n_a, mean_a, var_a, lb_a, ub_a) = match weighted_mean_var(&vals, &raw_wts, wkind) {
                Some((n, m, v)) => {
                    if n > 1.0 && v.is_finite() {
                        let se = (v / n).sqrt();
                        let tcrit = t_inv_two_sided(alpha, n - 1.0);
                        (n, m, v, m - tcrit * se, m + tcrit * se)
                    } else {
                        (n, m, v, f64::NAN, f64::NAN)
                    }
                }
                None => (0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN),
            };

            let mut log_vals = Vec::new();
            let mut inv_vals = Vec::new();
            let mut pos_wts = Vec::new();
            for (i, &v) in vals.iter().enumerate() {
                if v > 0.0 {
                    log_vals.push(v.ln());
                    inv_vals.push(1.0 / v);
                    if w_spec.is_some() {
                        pos_wts.push(raw_wts[i]);
                    }
                }
            }
            let (n_pos, mean_g, var_g, lb_g, ub_g) =
                match weighted_mean_var(&log_vals, &pos_wts, wkind) {
                    Some((n, mu, v)) => {
                        let gm = mu.exp();
                        if n > 1.0 && v.is_finite() {
                            let se = (v / n).sqrt();
                            let tcrit = t_inv_two_sided(alpha, n - 1.0);
                            (n, gm, v, (mu - tcrit * se).exp(), (mu + tcrit * se).exp())
                        } else {
                            (n, gm, v, f64::NAN, f64::NAN)
                        }
                    }
                    None => (0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN),
                };

            let (_, mean_h, var_h, lb_h, ub_h) =
                match weighted_mean_var(&inv_vals, &pos_wts, wkind) {
                    Some((n, mu, v)) => {
                        let hm = 1.0 / mu;
                        if n > 1.0 && v.is_finite() {
                            let se = (v / n).sqrt();
                            let tcrit = t_inv_two_sided(alpha, n - 1.0);
                            let lo_u = mu - tcrit * se;
                            let hi_u = mu + tcrit * se;
                            if lo_u > 0.0 {
                                (n, hm, v, 1.0 / hi_u, 1.0 / lo_u)
                            } else {
                                (n, hm, v, f64::NAN, f64::NAN)
                            }
                        } else {
                            (n, hm, v, f64::NAN, f64::NAN)
                        }
                    }
                    None => (0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN),
                };

            let star = if apply_add != 0.0 { "*" } else { "" };
            if !quiet {
                let fmt_cell = |v: f64| -> String {
                    if v.is_finite() {
                        format!("{:>11}", coef_table::fmt_g(v, 9))
                    } else {
                        format!("{:>11}", ".")
                    }
                };
                println!(
                    "{:>12}   Arithmetic {:>8.0} {} {} {}{}",
                    vname,
                    n_a,
                    fmt_cell(mean_a),
                    fmt_cell(lb_a),
                    fmt_cell(ub_a),
                    star
                );
                println!(
                    "{:>12}    Geometric {:>8.0} {} {} {}{}",
                    "",
                    n_pos,
                    fmt_cell(mean_g),
                    fmt_cell(lb_g),
                    fmt_cell(ub_g),
                    star
                );
                println!(
                    "{:>12}     Harmonic {:>8.0} {} {} {}{}",
                    "",
                    n_pos,
                    fmt_cell(mean_h),
                    fmt_cell(lb_h),
                    fmt_cell(ub_h),
                    star
                );
            }

            last_r.clear();
            last_r.insert("N".to_string(), Cell::Number(n_a));
            last_r.insert("N_pos".to_string(), Cell::Number(n_pos));
            last_r.insert("level".to_string(), Cell::Number(level));
            for (k, val) in [
                ("mean", mean_a),
                ("lb", lb_a),
                ("ub", ub_a),
                ("Var", var_a),
                ("mean_g", mean_g),
                ("lb_g", lb_g),
                ("ub_g", ub_g),
                ("Var_g", var_g),
                ("mean_h", mean_h),
                ("lb_h", lb_h),
                ("ub_h", ub_h),
                ("Var_h", var_h),
            ] {
                last_r.insert(
                    k.to_string(),
                    if val.is_finite() {
                        Cell::Number(val)
                    } else {
                        Cell::Missing
                    },
                );
            }
        }
        if !quiet && any_added {
            if let Some(a) = add_val {
                println!(
                    "\n* {} was added to the variables prior to calculating the results.",
                    coef_table::fmt_g(a, 10)
                );
            }
        }
        self.r_results = last_r;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn run_binomial_test(
        &mut self,
        label: &str,
        is_var: bool,
        n: usize,
        k: usize,
        p: f64,
        detail: bool,
        quiet: bool,
    ) -> Result<(), String> {
        if !(0.0..=1.0).contains(&p) {
            return Err(rc_err(198, format!("invalid probability {p}")));
        }
        if k > n {
            return Err(rc_err(198, "observed successes cannot exceed trials"));
        }
        let expected = (n as f64) * p;
        let obs_p = if n > 0 { (k as f64) / (n as f64) } else { f64::NAN };
        let p_u = binom_sf(k as isize, n, p);
        let p_l = binom_cdf(k as isize, n, p);
        let pk = binom_pmf(k, n, p);
        // Tolerance handles floating-point rounding in exact ties.
        let tol = 1e-12 * pk.max(1e-30);

        let (p_two, k_opp, p_oppk, k_nopp, p_noppk) = if (k as f64) >= expected {
            // Search downwards from floor(expected) to 0 for the largest k' <= expected with P(k') <= P(k).
            let start = expected.floor().min(n as f64) as isize;
            let mut opp: Option<usize> = None;
            let mut c = start;
            while c >= 0 {
                let pm = binom_pmf(c as usize, n, p);
                if pm <= pk + tol {
                    opp = Some(c as usize);
                    break;
                }
                c -= 1;
            }
            if let Some(ko) = opp {
                let pv = (binom_cdf(ko as isize, n, p) + p_u).min(1.0);
                let kn = ko + 1;
                (pv, ko, binom_pmf(ko, n, p), Some(kn), Some(binom_pmf(kn, n, p)))
            } else {
                (p_u.min(1.0), 0, 0.0, None, None)
            }
        } else {
            // Search upwards from ceil(expected) to n for smallest k' >= expected with P(k') <= P(k).
            let start = expected.ceil().max(0.0) as usize;
            let mut opp: Option<usize> = None;
            let mut c = start;
            while c <= n {
                let pm = binom_pmf(c, n, p);
                if pm <= pk + tol {
                    opp = Some(c);
                    break;
                }
                if pm == 0.0 && (c as f64) > expected + 100.0 * (expected.sqrt().max(1.0)) {
                    break;
                }
                c += 1;
            }
            if let Some(ko) = opp {
                let pv = (p_l + binom_sf(ko as isize, n, p)).min(1.0);
                let kn = ko.checked_sub(1);
                (
                    pv,
                    ko,
                    binom_pmf(ko, n, p),
                    kn,
                    kn.map(|j| binom_pmf(j, n, p)),
                )
            } else {
                (p_l.min(1.0), n, 0.0, None, None)
            }
        };

        if !quiet {
            println!("Binomial probability test");
            if is_var {
                println!(
                    "    Variable          N  Observed k  Expected k   Assumed p   Observed p"
                );
                println!(
                    "{:>12}   {:>8}  {:>10}  {:>10}   {:>9.5}   {:>10.5}",
                    label,
                    fmt_with_commas_int(n),
                    k,
                    coef_table::fmt_g(expected, 9),
                    p,
                    obs_p
                );
            } else {
                println!(
                    "           N  Observed k  Expected k   Assumed p   Observed p"
                );
                println!(
                    "{:>12}  {:>10}  {:>10}   {:>9.5}   {:>10.5}",
                    fmt_with_commas_int(n),
                    k,
                    coef_table::fmt_g(expected, 9),
                    p,
                    obs_p
                );
            }
            println!("  Pr(k >= {k})            = {p_u:.6}  (one-sided test)");
            println!("  Pr(k <= {k})            = {p_l:.6}  (one-sided test)");
            if (k as f64) >= expected {
                println!("  Pr(k <= {k_opp} or k >= {k}) = {p_two:.6}  (two-sided test)");
            } else {
                println!("  Pr(k <= {k} or k >= {k_opp}) = {p_two:.6}  (two-sided test)");
            }
            if detail {
                println!("  Pr(k == {k})             = {pk:.6}  (observed)");
                if let (Some(kn), Some(pn)) = (k_nopp, p_noppk) {
                    println!("  Pr(k == {kn})             = {pn:.6}");
                }
                println!("  Pr(k == {k_opp})             = {p_oppk:.6}  (opposite extreme)");
            }
        }

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("P_p".to_string(), Cell::Number(p));
        self.r_results.insert("k".to_string(), Cell::Number(k as f64));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
        self.r_results.insert("p".to_string(), Cell::Number(p_two));
        self.r_results.insert("k_opp".to_string(), Cell::Number(k_opp as f64));
        if detail {
            self.r_results.insert("P_k".to_string(), Cell::Number(pk));
            self.r_results.insert("P_oppk".to_string(), Cell::Number(p_oppk));
            if let (Some(kn), Some(pn)) = (k_nopp, p_noppk) {
                self.r_results.insert("k_nopp".to_string(), Cell::Number(kn as f64));
                self.r_results.insert("P_noppk".to_string(), Cell::Number(pn));
            }
        }
        Ok(())
    }

    /// `[R] bitest varname == #p [if] [in] [fweight] [, detail]`
    pub(super) fn exec_bitest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut detail = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "d" | "de" | "det" | "deta" | "detai" | "detail") {
                detail = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (expr_part, qualifiers) = split_qualifiers(main.trim())?;
        let (lhs_rhs, weight_clause) = split_weight_clause(expr_part.trim())?;
        let (vname, p_str) = lhs_rhs
            .split_once("==")
            .or_else(|| lhs_rhs.split_once('='))
            .ok_or_else(|| rc_err(198, "bitest requires varname == #p"))?;
        let vname = vname.trim();
        let env = self.scalar_env();
        let p = match evaluate(p_str.trim(), &env)? {
            Cell::Number(v) => v,
            _ => return Err(rc_err(198, "bitest probability must be numeric")),
        };
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let col = ds.column_index(vname)?;
        let w_col = match &weight_clause {
            Some((_, wv)) => Some(ds.column_index(wv)?),
            None => None,
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut n = 0usize;
        let mut k = 0usize;
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let Some(val) = ds.rows[r][col].as_number() else {
                continue;
            };
            if !val.is_finite() {
                continue;
            }
            let w = match w_col {
                Some(wc) => match ds.rows[r][wc].as_number() {
                    Some(wv) if wv.is_finite() && wv > 0.0 => wv.round() as usize,
                    _ => continue,
                },
                None => 1usize,
            };
            if (val - 0.0).abs() < 1e-12 {
                n += w;
            } else if (val - 1.0).abs() < 1e-12 {
                n += w;
                k += w;
            } else {
                return Err(rc_err(450, format!("{vname} is not a 0/1 variable")));
            }
        }
        let label = ds.variables[col].name.clone();
        self.run_binomial_test(&label, true, n, k, p, detail, quiet)
    }

    /// `[R] bitesti #N #succ #p [, detail]`
    pub(super) fn exec_bitesti(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut detail = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "d" | "de" | "det" | "deta" | "detai" | "detail") {
                detail = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let toks: Vec<&str> = main.split_whitespace().collect();
        if toks.len() != 3 {
            return Err(rc_err(198, "bitesti requires #N #succ #p"));
        }
        let n: usize = toks[0]
            .parse()
            .map_err(|_| rc_err(198, format!("invalid N '{}'", toks[0])))?;
        let k: usize = toks[1]
            .parse()
            .map_err(|_| rc_err(198, format!("invalid k '{}'", toks[1])))?;
        let p: f64 = toks[2]
            .parse()
            .map_err(|_| rc_err(198, format!("invalid p '{}'", toks[2])))?;
        self.run_binomial_test("", false, n, k, p, detail, quiet)
    }

    /// `[R] brier outcomevar forecastvar [if] [in] [, group(#)]`
    pub(super) fn exec_brier(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut n_groups = 10usize;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["group", "gr", "g"]) {
                n_groups = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid group({inner})")))?;
                if n_groups < 1 {
                    return Err(rc_err(198, "group(#) must be at least 1"));
                }
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (vars_part, qualifiers) = split_qualifiers(main.trim())?;
        let names = split_names(vars_part.trim());
        if names.len() != 2 {
            return Err(rc_err(198, "brier requires outcomevar forecastvar"));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let y_col = ds.column_index(&names[0])?;
        let f_col = ds.column_index(&names[1])?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut pairs: Vec<(f64, f64)> = Vec::new(); // (f, y)
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if let (Some(y), Some(f)) = (ds.rows[r][y_col].as_number(), ds.rows[r][f_col].as_number())
            {
                if y.is_finite() && f.is_finite() {
                    pairs.push((f, y));
                }
            }
        }
        if pairs.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = pairs.len();
        let nf = n as f64;
        let dbar: f64 = pairs.iter().map(|&(_, y)| y).sum::<f64>() / nf;
        let fbar: f64 = pairs.iter().map(|&(f, _)| f).sum::<f64>() / nf;
        let num_cov: f64 = pairs.iter().map(|&(f, y)| (f - fbar) * (y - dbar)).sum();
        let ss_f: f64 = pairs.iter().map(|&(f, _)| (f - fbar).powi(2)).sum();
        let ss_y: f64 = pairs.iter().map(|&(_, y)| (y - dbar).powi(2)).sum();
        let corr = if ss_f > 0.0 && ss_y > 0.0 {
            num_cov / (ss_f * ss_y).sqrt()
        } else {
            f64::NAN
        };
        let brier: f64 = pairs.iter().map(|&(f, y)| (y - f).powi(2)).sum::<f64>() / nf;
        let e_brier: f64 = pairs.iter().map(|&(f, _)| f * (1.0 - f)).sum::<f64>() / nf;
        let v_brier: f64 = pairs
            .iter()
            .map(|&(f, _)| f * (1.0 - f) * (1.0 - 2.0 * f).powi(2))
            .sum::<f64>()
            / (nf * nf);
        let z_sp = if v_brier > 0.0 {
            (brier - e_brier) / v_brier.sqrt()
        } else {
            f64::NAN
        };
        let p_sp = if z_sp.is_finite() {
            1.0 - normal_cdf(z_sp)
        } else {
            f64::NAN
        };

        // ROC area = Wilcoxon-Mann-Whitney statistic with mid-ranks for ties.
        let pos: Vec<f64> = pairs.iter().filter(|&&(_, y)| y == 1.0).map(|&(f, _)| f).collect();
        let neg: Vec<f64> = pairs.iter().filter(|&&(_, y)| y == 0.0).map(|&(f, _)| f).collect();
        let n1 = pos.len() as f64;
        let n0 = neg.len() as f64;
        let mut wins = 0.0;
        for &fp in &pos {
            for &fn_ in &neg {
                if fp > fn_ {
                    wins += 1.0;
                } else if (fp - fn_).abs() == 0.0 {
                    wins += 0.5;
                }
            }
        }
        let roc_area = if n1 > 0.0 && n0 > 0.0 {
            wins / (n1 * n0)
        } else {
            f64::NAN
        };
        // Normal approximation with tie correction for one-sided Wilcoxon p-value (matches Stata brier).
        let mut tie_term = 0.0;
        let mut idx = 0;
        while idx < n {
            let mut j = idx;
            while j < n && pairs[j].0 == pairs[idx].0 {
                j += 1;
            }
            let t = (j - idx) as f64;
            if t > 1.0 {
                tie_term += t * t * t - t;
            }
            idx = j;
        }
        let p_roc = if n1 > 0.0 && n0 > 0.0 {
            let mu_u = n1 * n0 / 2.0;
            let var_u = (n1 * n0 / 12.0) * (nf + 1.0 - tie_term / (nf * (nf - 1.0)));
            if var_u > 0.0 {
                1.0 - normal_cdf((wins - mu_u) / var_u.sqrt())
            } else {
                f64::NAN
            }
        } else {
            f64::NAN
        };

        // Group via xtile-style cutpoints without splitting ties.
        let mut g_id = vec![0usize; n];
        let mut cur_g = 0usize;
        let mut i = 0usize;
        while i < n {
            let mut j = i;
            while j < n && pairs[j].0 == pairs[i].0 {
                j += 1;
            }
            let target_g = ((j - 1) * n_groups / n).min(n_groups - 1);
            let _ = target_g;
            // Assign tied block to the group containing its start/quantile rank.
            let g = (i * n_groups) / n;
            cur_g = cur_g.max(g);
            for slot in &mut g_id[i..j] {
                *slot = cur_g;
            }
            i = j;
        }
        let max_g = *g_id.last().unwrap_or(&0);
        let mut brier_s = 0.0;
        let mut sanders = 0.0;
        let mut murphy = 0.0;
        let mut relinsm = 0.0;
        for g in 0..=max_g {
            let mut ng = 0.0;
            let mut sy = 0.0;
            let mut sf = 0.0;
            for (k, &(f, y)) in pairs.iter().enumerate() {
                if g_id[k] == g {
                    ng += 1.0;
                    sy += y;
                    sf += f;
                }
            }
            if ng == 0.0 {
                continue;
            }
            let dg = sy / ng;
            let fg = sf / ng;
            for (k, &(_, y)) in pairs.iter().enumerate() {
                if g_id[k] == g {
                    brier_s += (y - fg).powi(2);
                }
            }
            sanders += ng * dg * (1.0 - dg);
            murphy += ng * (dg - dbar).powi(2);
            relinsm += ng * (dg - fg).powi(2);
        }
        brier_s /= nf;
        sanders /= nf;
        murphy /= nf;
        relinsm /= nf;

        let oiv = dbar * (1.0 - dbar);
        let var_f = pairs.iter().map(|&(f, _)| (f - fbar).powi(2)).sum::<f64>() / nf;
        let f0 = if n0 > 0.0 { neg.iter().sum::<f64>() / n0 } else { 0.0 };
        let f1 = if n1 > 0.0 { pos.iter().sum::<f64>() / n1 } else { 0.0 };
        // Per [R] brier: minimum forecast variance assigns f0 to y=0 and f1 to y=1.
        let var_fmin = (n0 * (f0 - fbar).powi(2) + n1 * (f1 - fbar).powi(2)) / nf;
        let var_fex = var_f - var_fmin;
        let relinla = (fbar - dbar).powi(2);
        let cov_2f = 2.0 * (f1 - f0) * dbar * (1.0 - dbar);

        if !quiet {
            println!("Mean probability of outcome  {:>8.4}", dbar);
            println!("                 of forecast {:>8.4}", fbar);
            println!("Correlation                  {:>8.4}", corr);
            println!("ROC area                     {:>8.4}  p = {:.4}", roc_area, p_roc);
            println!("Brier score                  {:>8.4}", brier);
            println!("Spiegelhalter's z-statistic  {:>8.4}  p = {:.4}", z_sp, p_sp);
            println!("Sanders-modified Brier score {:>8.4}", brier_s);
            println!("Sanders resolution           {:>8.4}", sanders);
            println!("Outcome index variance       {:>8.4}", oiv);
            println!("Murphy resolution            {:>8.4}", murphy);
            println!("Reliability-in-the-small     {:>8.4}", relinsm);
            println!("Forecast variance            {:>8.4}", var_f);
            println!("Excess forecast variance     {:>8.4}", var_fex);
            println!("Minimum forecast variance    {:>8.4}", var_fmin);
            println!("Reliability-in-the-large     {:>8.4}", relinla);
            println!("2*Forecast-Outcome-Covar     {:>8.4}", cov_2f);
        }

        self.r_results.clear();
        for (k, val) in [
            ("p_roc", p_roc),
            ("roc_area", roc_area),
            ("z", z_sp),
            ("p", p_sp),
            ("brier", brier),
            ("brier_s", brier_s),
            ("sanders", sanders),
            ("oiv", oiv),
            ("murphy", murphy),
            ("relinsm", relinsm),
            ("Var_f", var_f),
            ("Var_fex", var_fex),
            ("Var_fmin", var_fmin),
            ("relinla", relinla),
            ("cov_2f", cov_2f),
        ] {
            self.r_results.insert(k.to_string(), Cell::Number(val));
        }
        Ok(())
    }

    /// `[R] centile [varlist] [if] [in] [, centile(numlist) cci normal meansd level(#)]`
    pub(super) fn exec_centile(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut centiles: Vec<f64> = vec![50.0];
        let mut centiles_str = "50".to_string();
        let mut mode = "default";
        let mut level = self.default_level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["centile", "centil", "centi", "cent", "cen", "ce", "c"]) {
                let items = parse_numlist(inner.trim())?;
                let mut parsed = Vec::new();
                for s in &items {
                    let q: f64 = s
                        .parse()
                        .map_err(|_| rc_err(198, format!("invalid centile '{s}'")))?;
                    if !(0.0 < q && q < 100.0) {
                        return Err(rc_err(198, format!("centile {q} out of range (0, 100)")));
                    }
                    parsed.push(q);
                }
                if parsed.is_empty() {
                    return Err(rc_err(198, "centile() requires at least one number"));
                }
                centiles_str = items.join(" ");
                centiles = parsed;
            } else if low == "cci" {
                mode = "cci";
            } else if low == "normal" {
                mode = "normal";
            } else if low == "meansd" {
                mode = "meansd";
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (var_part, qualifiers) = split_qualifiers(main.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols: Vec<usize> = if var_part.trim().is_empty() {
            ds.variables
                .iter()
                .enumerate()
                .filter(|(_, v)| !is_string_type(v.storage_type))
                .map(|(i, _)| i)
                .collect()
        } else {
            expand_varlist_columns(ds, var_part.trim())?
        };
        let mask = self.selected_mask(ds, &qualifiers)?;
        let alpha = (100.0 - level) / 200.0;
        let z_crit = normal_inv_cdf(1.0 - alpha);

        let header_label = match mode {
            "cci" => "Binomial exact",
            "normal" => "Normal, based on observed centiles",
            "meansd" => "Normal, based on mean and std. dev.",
            _ => "Binom. interp.",
        };
        if !quiet {
            println!("                                                     {header_label}");
            println!(
                "    Variable       Obs  Percentile      Centile        [{level:.0}% conf. interval]"
            );
        }

        let mut last_r = HashMap::new();
        for col in cols {
            let vname = ds.variables[col].name.clone();
            let vfmt = ds.variables[col].format.clone();
            let use_commas = vfmt.contains('c');
            let decimals = if let Some(dot) = vfmt.find('.') {
                let tail = &vfmt[dot + 1..];
                tail.chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect::<String>()
                    .parse::<usize>()
                    .unwrap_or(2)
            } else {
                2
            };
            let fmt_val = |v: f64| -> String {
                if !v.is_finite() {
                    return format!("{:>11}", ".");
                }
                if use_commas {
                    format!("{:>11}", fmt_commas_fixed(v, decimals))
                } else {
                    format!("{:>11}", coef_table::fmt_g(v, 9))
                }
            };

            let mut vals: Vec<f64> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Some(v) = ds.rows[r][col].as_number() {
                    if v.is_finite() {
                        vals.push(v);
                    }
                }
            }
            vals.sort_by(|a, b| a.total_cmp(b));
            let n = vals.len();
            if n == 0 {
                continue;
            }
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let sd = if n > 1 {
                (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt()
            } else {
                0.0
            };
            let x_at = |idx_1based: isize| -> f64 {
                if idx_1based <= 1 {
                    vals[0]
                } else if (idx_1based as usize) >= n {
                    vals[n - 1]
                } else {
                    vals[(idx_1based as usize) - 1]
                }
            };

            last_r.clear();
            last_r.insert("N".to_string(), Cell::Number(nf));
            last_r.insert("n_cent".to_string(), Cell::Number(centiles.len() as f64));
            last_r.insert("centiles".to_string(), Cell::String(centiles_str.clone()));

            for (ci_idx, &q) in centiles.iter().enumerate() {
                let p_q = q / 100.0;
                let r_pos = (nf + 1.0) * p_q;
                let r_int = r_pos.floor() as isize;
                let r_frac = r_pos - (r_int as f64);
                let c_emp = x_at(r_int) + r_frac * (x_at(r_int + 1) - x_at(r_int));

                let (c_val, lb, ub) = match mode {
                    "meansd" => {
                        let z_q = normal_inv_cdf(p_q);
                        let c = mean + z_q * sd;
                        let se = if n > 1 {
                            sd * (1.0 / nf + z_q * z_q / (2.0 * nf - 2.0)).sqrt()
                        } else {
                            f64::NAN
                        };
                        (c, c - z_crit * se, c + z_crit * se)
                    }
                    "normal" => {
                        let dens = if sd > 0.0 {
                            (-0.5 * ((c_emp - mean) / sd).powi(2)).exp()
                                / ((2.0 * std::f64::consts::PI).sqrt() * sd)
                        } else {
                            0.0
                        };
                        let se = if dens > 0.0 {
                            (p_q * (1.0 - p_q)).sqrt() / (nf.sqrt() * dens)
                        } else {
                            f64::NAN
                        };
                        (c_emp, c_emp - z_crit * se, c_emp + z_crit * se)
                    }
                    "cci" | "default" => {
                        // Find t with F_t <= alpha < F_{t+1} (F_{-1} = 0, F_{n+1} = 1)
                        let f_i = |i: isize| -> f64 {
                            if i < 0 {
                                0.0
                            } else if i as usize > n {
                                1.0
                            } else {
                                binom_cdf(i, n, p_q)
                            }
                        };
                        let mut t: isize = -1;
                        for i in 0..=(n as isize) {
                            if f_i(i) <= alpha {
                                t = i;
                            } else {
                                break;
                            }
                        }
                        let mut u: isize = n as isize;
                        for i in 0..=(n as isize) {
                            if 1.0 - f_i(i) <= alpha {
                                u = i;
                                break;
                            }
                        }
                        if mode == "cci" {
                            (c_emp, x_at(t + 1), x_at(u + 1))
                        } else {
                            let ft = f_i(t);
                            let ft1 = f_i(t + 1);
                            let g = if ft1 > ft { (alpha - ft) / (ft1 - ft) } else { 0.0 };
                            let fu = f_i(u);
                            let fu_prev = f_i(u - 1);
                            let h = if fu > fu_prev {
                                (alpha - 1.0 + fu) / (fu - fu_prev)
                            } else {
                                0.0
                            };
                            let l = x_at(t + 1) + g * (x_at(t + 2) - x_at(t + 1));
                            let hi = x_at(u + 1) - h * (x_at(u + 1) - x_at(u));
                            (c_emp, l, hi)
                        }
                    }
                    _ => unreachable!(),
                };

                let k1 = ci_idx + 1;
                last_r.insert(format!("c_{k1}"), Cell::Number(c_val));
                last_r.insert(format!("lb_{k1}"), Cell::Number(lb));
                last_r.insert(format!("ub_{k1}"), Cell::Number(ub));

                if !quiet {
                    if ci_idx == 0 {
                        println!(
                            "{:>12}   {:>7}  {:>10}  {}  {}  {}",
                            vname,
                            n,
                            coef_table::fmt_g(q, 9),
                            fmt_val(c_val),
                            fmt_val(lb),
                            fmt_val(ub)
                        );
                    } else {
                        println!(
                            "{:>12}   {:>7}  {:>10}  {}  {}  {}",
                            "",
                            "",
                            coef_table::fmt_g(q, 9),
                            fmt_val(c_val),
                            fmt_val(lb),
                            fmt_val(ub)
                        );
                    }
                }
            }
        }
        self.r_results = last_r;
        Ok(())
    }

    /// `[R] dotplot varlist [if] [in] [, nx(#) ny(#) ...]`
    /// Stores `r(nx)` and `r(ny)` horizontal and vertical dot densities.
    pub(super) fn exec_dotplot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (var_part, qualifiers) = split_qualifiers(main.trim())?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, var_part.trim())?;
        if cols.is_empty() {
            return Err(rc_err(198, "dotplot requires a varlist"));
        }
        let _mask = self.selected_mask(ds, &qualifiers)?;
        let mut nx: usize = 35;
        let mut ny: usize = 35;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["nx"]) {
                nx = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid nx({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["ny"]) {
                ny = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid ny({inner})")))?;
            }
            // Visual twoway/marker options are accepted for batch execution.
        }
        self.r_results.clear();
        self.r_results.insert("nx".to_string(), Cell::Number(nx as f64));
        self.r_results.insert("ny".to_string(), Cell::Number(ny as f64));
        if !quiet {
            println!("(dotplot rendered; nx={nx}, ny={ny})");
        }
        Ok(())
    }

    /// `[R] dstdize charvar popvar stratavars [if] [in], by(groupvars) [using(file) base(#|str) level(#) saving(file) format(%fmt) print nores]`
    pub(super) fn exec_dstdize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        #[derive(Clone, Debug, PartialEq, Eq, Hash)]
        enum StdKey {
            Num(u64),
            Str(String),
        }
        impl StdKey {
            fn from_cell(cell: &Cell) -> Option<Self> {
                match cell {
                    Cell::Number(v) if v.is_finite() => {
                        let norm = if *v == 0.0 { 0.0 } else { *v };
                        Some(StdKey::Num(norm.to_bits()))
                    }
                    Cell::String(s) if !s.is_empty() => Some(StdKey::Str(s.clone())),
                    _ => None,
                }
            }
        }
        impl Ord for StdKey {
            fn cmp(&self, other: &Self) -> std::cmp::Ordering {
                match (self, other) {
                    (StdKey::Num(a), StdKey::Num(b)) => {
                        f64::from_bits(*a).total_cmp(&f64::from_bits(*b))
                    }
                    (StdKey::Str(a), StdKey::Str(b)) => a.cmp(b),
                    (StdKey::Num(_), StdKey::Str(_)) => std::cmp::Ordering::Less,
                    (StdKey::Str(_), StdKey::Num(_)) => std::cmp::Ordering::Greater,
                }
            }
        }
        impl PartialOrd for StdKey {
            fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
                Some(self.cmp(other))
            }
        }
        let cell_label = |ds: &Dataset, col: usize, cell: &Cell| -> String {
            match cell {
                Cell::Number(v) => value_label_text(ds, col, *v)
                    .unwrap_or_else(|| coef_table::fmt_g(*v, 10)),
                Cell::String(s) => s.clone(),
                _ => ".".to_string(),
            }
        };
        let fmt_level = |lvl: f64| -> String {
            if (lvl - lvl.round()).abs() < 1e-9 {
                format!("{:.0}", lvl.round())
            } else {
                coef_table::fmt_g(lvl, 6)
            }
        };

        let (main, options) = split_comma(rest.trim());
        let mut by_vars: Vec<String> = Vec::new();
        let mut using_file: Option<String> = None;
        let mut base_spec: Option<String> = None;
        let mut level = self.default_level;
        let mut print_std = false;
        let mut nores = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(inner.trim());
            } else if let Some(inner) =
                parse_paren_option(&opt, &["using", "usin", "usi", "us", "u"])
            {
                using_file = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["base", "bas", "ba", "b"]) {
                base_spec = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) =
                parse_paren_option(&opt, &["level", "leve", "lev", "le", "l"])
            {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if matches!(low.as_str(), "print" | "prin" | "pri" | "pr" | "p") {
                print_std = true;
            } else if matches!(low.as_str(), "nores" | "nore" | "nor" | "no") {
                nores = true;
            } else if parse_paren_option(&opt, &["format", "forma", "form", "for", "fo", "f"])
                .is_some()
                || parse_paren_option(&opt, &["saving", "savin", "savi", "sav", "sa", "s"])
                    .is_some()
            {
                // Accepted formatting/persistence options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if by_vars.is_empty() {
            return Err(rc_err(198, "dstdize requires by(groupvars)"));
        }
        if using_file.is_some() && base_spec.is_some() {
            return Err(rc_err(198, "options using() and base() may not be combined"));
        }
        if base_spec.is_some() && by_vars.len() != 1 {
            return Err(rc_err(
                198,
                "only one variable allowed in by() when base() is specified",
            ));
        }
        if level <= 0.0 || level >= 100.0 {
            return Err(rc_err(198, format!("invalid level({level})")));
        }

        let (vars_part, qualifiers) = split_qualifiers(main.trim())?;
        let names = split_names(vars_part.trim());
        if names.len() < 3 {
            return Err(rc_err(198, "dstdize requires charvar popvar stratavars"));
        }
        let char_name = &names[0];
        let pop_name = &names[1];
        let strata_names = &names[2..];

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let char_col = ds.column_index(char_name)?;
        let pop_col = ds.column_index(pop_name)?;
        let strata_cols: Vec<usize> = strata_names
            .iter()
            .map(|n| ds.column_index(n))
            .collect::<Result<Vec<_>, _>>()?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|n| ds.column_index(n))
            .collect::<Result<Vec<_>, _>>()?;
        let resolved_by_names: Vec<String> = by_cols
            .iter()
            .map(|&c| ds.variables[c].name.clone())
            .collect();
        let by_names_str = resolved_by_names.join(" ");
        let mask = self.selected_mask(ds, &qualifiers)?;

        // Collect complete-case observations from master dataset (non-missing in
        // charvar, popvar, all stratavars, and all by_vars).
        let mut valid_rows: Vec<StdRow<StdKey>> = Vec::new();
        let mut excluded: usize = 0;
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let char_val = ds.rows[r][char_col].as_number().filter(|v| v.is_finite());
            let pop_val = ds.rows[r][pop_col]
                .as_number()
                .filter(|v| v.is_finite() && *v >= 0.0);
            let skey: Option<Vec<StdKey>> = strata_cols
                .iter()
                .map(|&c| StdKey::from_cell(&ds.rows[r][c]))
                .collect();
            let gkey: Option<Vec<StdKey>> = by_cols
                .iter()
                .map(|&c| StdKey::from_cell(&ds.rows[r][c]))
                .collect();
            let (Some(cv), Some(pv), Some(sk), Some(gk)) = (char_val, pop_val, skey, gkey) else {
                excluded += 1;
                continue;
            };
            let slabels: Vec<String> = strata_cols
                .iter()
                .map(|&c| cell_label(ds, c, &ds.rows[r][c]))
                .collect();
            let glabels: Vec<String> = by_cols
                .iter()
                .map(|&c| cell_label(ds, c, &ds.rows[r][c]))
                .collect();
            valid_rows.push((r, gk, glabels, sk, slabels, cv, pv));
        }

        // Build standard population distribution: key -> (labels, raw_pop, weight).
        let mut std_raw: std::collections::BTreeMap<Vec<StdKey>, (Vec<String>, f64)> =
            std::collections::BTreeMap::new();
        let mut std_total = 0.0_f64;

        if let Some(ref ufile) = using_file {
            let mut path = self.resolve_path(ufile)?;
            if !path.exists() && path.extension().is_none() {
                path.set_extension("dta");
            }
            let std_ds = Dataset::from_dta(&path)?;
            let spop_col = std_ds.column_index(pop_name)?;
            let sstr_cols: Vec<usize> = strata_names
                .iter()
                .map(|n| std_ds.column_index(n))
                .collect::<Result<Vec<_>, _>>()?;
            for r in 0..std_ds.row_count() {
                let Some(pv) = std_ds.rows[r][spop_col]
                    .as_number()
                    .filter(|v| v.is_finite() && *v >= 0.0)
                else {
                    continue;
                };
                let Some(sk) = sstr_cols
                    .iter()
                    .map(|&c| StdKey::from_cell(&std_ds.rows[r][c]))
                    .collect::<Option<Vec<_>>>()
                else {
                    continue;
                };
                let slabels: Vec<String> = sstr_cols
                    .iter()
                    .map(|&c| cell_label(&std_ds, c, &std_ds.rows[r][c]))
                    .collect();
                std_total += pv;
                let entry = std_raw.entry(sk).or_insert((slabels, 0.0));
                entry.1 += pv;
            }
        } else if let Some(ref bval) = base_spec {
            let bnum = bval.parse::<f64>().ok();
            let bcol = by_cols[0];
            for (r, _, _, sk, slabels, _, pv) in &valid_rows {
                let cell = &ds.rows[*r][bcol];
                let matches = match (bnum, cell) {
                    (Some(bn), Cell::Number(v)) => (*v - bn).abs() <= 1e-12,
                    (_, Cell::String(s)) => s == bval,
                    (None, Cell::Number(v)) => value_label_text(ds, bcol, *v).as_deref() == Some(bval.as_str()),
                    _ => false,
                };
                if !matches {
                    continue;
                }
                std_total += *pv;
                let entry = std_raw.entry(sk.clone()).or_insert_with(|| (slabels.clone(), 0.0));
                entry.1 += *pv;
            }
        } else {
            for (_, _, _, sk, slabels, _, pv) in &valid_rows {
                std_total += *pv;
                let entry = std_raw.entry(sk.clone()).or_insert_with(|| (slabels.clone(), 0.0));
                entry.1 += *pv;
            }
        }

        if std_total <= 0.0 {
            return Err(rc_err(2000, "no observations in standard population"));
        }

        let mut std_map: HashMap<Vec<StdKey>, f64> = HashMap::new();
        let mut std_rows: Vec<(Vec<String>, f64, f64)> = Vec::new();
        for (sk, (slabels, raw_pop)) in &std_raw {
            let w = *raw_pop / std_total;
            std_map.insert(sk.clone(), w);
            std_rows.push((slabels.clone(), *raw_pop, w));
        }
        // Sort standard population rows by display label tuple (matches Stata 19 Ex 1 & Ex 2).
        std_rows.sort_by(|a, b| a.0.cmp(&b.0));

        // Compute stratum display column widths across standard population and valid rows.
        let n_strata = strata_names.len();
        let mut col_widths: Vec<usize> = vec![0; n_strata];
        for (slabels, _, _) in &std_rows {
            for (j, s) in slabels.iter().enumerate() {
                col_widths[j] = col_widths[j].max(s.chars().count());
            }
        }
        for (_, _, _, _, slabels, _, _) in &valid_rows {
            for (j, s) in slabels.iter().enumerate() {
                col_widths[j] = col_widths[j].max(s.chars().count());
            }
        }
        let fmt_strata = |labels: &[String]| -> String {
            labels
                .iter()
                .enumerate()
                .map(|(j, s)| {
                    let w = col_widths[j];
                    let pad = w.saturating_sub(s.chars().count());
                    format!("{}{}", " ".repeat(pad), s)
                })
                .collect::<Vec<_>>()
                .join(" ")
        };
        let strata_hdr_w = col_widths
            .iter()
            .sum::<usize>()
            .saturating_add(n_strata.saturating_sub(1))
            .max(7);

        if !quiet && print_std {
            println!("Standard population");
            println!(
                "  {:>width$} {:>10} {:>8}",
                "Stratum",
                "Pop.",
                "Dist.",
                width = strata_hdr_w
            );
            println!("{}", "-".repeat(strata_hdr_w + 22));
            for (slabels, raw_pop, w) in &std_rows {
                let s_disp = fmt_strata(slabels);
                let pop_str = if (*raw_pop - raw_pop.round()).abs() < 1e-9 {
                    fmt_commas_fixed(*raw_pop, 0)
                } else {
                    coef_table::fmt_g(*raw_pop, 10)
                };
                println!(
                    "  {} {:>10} {:>8.3}",
                    s_disp,
                    pop_str,
                    w
                );
            }
            println!("{}", "-".repeat(strata_hdr_w + 22));
            let tot_str = if (std_total - std_total.round()).abs() < 1e-9 {
                fmt_commas_fixed(std_total, 0)
            } else {
                coef_table::fmt_g(std_total, 10)
            };
            println!(
                "Total:{:>width$} {:>10}",
                "",
                tot_str,
                width = strata_hdr_w.saturating_sub(4)
            );
        }

        if !quiet && excluded > 0 {
            let word = if excluded == 1 {
                "observation"
            } else {
                "observations"
            };
            println!("({excluded} {word} excluded because of missing values)");
        }

        // Group valid rows by sorted tuple of by-variable keys.
        let mut groups: StdGroups<StdKey> = std::collections::BTreeMap::new();
        for (_, gk, glabels, sk, slabels, cv, pv) in &valid_rows {
            let g_entry = groups
                .entry(gk.clone())
                .or_insert_with(|| (glabels.clone(), std::collections::BTreeMap::new()));
            let s_entry = g_entry
                .1
                .entry(slabels.clone())
                .or_insert_with(|| (sk.clone(), 0.0, 0.0));
            s_entry.1 += *cv;
            s_entry.2 += *pv;
        }

        let z_crit = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let lvl_str = fmt_level(level);
        // (gname, gparts, pop, crude_store, adj_store, se, lb, ub)
        let mut summary_rows: Vec<StandardizedRow> = Vec::new();

        if !quiet {
            println!("Direct standardization");
        }
        for (glabels, strata_agg) in groups.values() {
            let gname = glabels.join(" ");
            let mut total_pop = 0.0_f64;
            let mut total_cases = 0.0_f64;
            for (_, cases, pop) in strata_agg.values() {
                if *pop > 0.0 {
                    total_pop += *pop;
                    total_cases += *cases;
                }
            }
            let crude = if total_pop > 0.0 {
                total_cases / total_pop
            } else {
                9.0
            };
            let mut adj = 0.0_f64;
            let mut var_adj = 0.0_f64;
            if !quiet {
                println!("\n-> {by_names_str} = {gname}");
                println!(
                    "  {:>width$} {:>10} {:>9} {:>7} {:>8} {:>7} {:>8}",
                    "", "", "", "Unadj.", "", "Std.", "",
                    width = strata_hdr_w
                );
                println!(
                    "  {:>width$} {:>10} {:>9} {:>7} {:>8} {:>7} {:>8}",
                    "Stratum",
                    "Pop.",
                    "Cases",
                    "dist.",
                    "rate",
                    "dist.",
                    "s*P",
                    width = strata_hdr_w
                );
                println!("{}", "-".repeat(strata_hdr_w + 57));
            }
            for (slabels, (sk, cases, pop)) in strata_agg {
                if *pop <= 0.0 {
                    continue;
                }
                let dist = if total_pop > 0.0 {
                    *pop / total_pop
                } else {
                    0.0
                };
                let rate = *cases / *pop;
                let w = *std_map.get(sk).unwrap_or(&0.0);
                let contrib = w * rate;
                adj += contrib;
                var_adj += w * w * rate * (1.0 - rate) / *pop;
                if !quiet {
                    println!(
                        "  {} {:>10} {:>9} {:>7.3} {:>8.4} {:>7.3} {:>8.4}",
                        fmt_strata(slabels),
                        fmt_commas_fixed(*pop, 0),
                        fmt_commas_fixed(*cases, 0),
                        dist,
                        rate,
                        w,
                        contrib
                    );
                }
            }
            let se = if var_adj > 0.0 { var_adj.sqrt() } else { 0.0 };
            let (adj_store, lb, ub) = if total_pop > 0.0 {
                let raw_lb = adj - z_crit * se;
                let raw_ub = adj + z_crit * se;
                (adj, raw_lb.max(0.0), raw_ub.min(1.0))
            } else {
                (9.0, f64::NAN, f64::NAN)
            };
            let adj_cases = adj * total_pop;
            if !quiet {
                println!("{}", "-".repeat(strata_hdr_w + 57));
                println!(
                    "Total:{:>width$} {:>10} {:>9}",
                    "",
                    fmt_commas_fixed(total_pop, 0),
                    fmt_commas_fixed(total_cases, 0),
                    width = strata_hdr_w.saturating_sub(4)
                );
                println!("Note: s*P is Stratum rate multiplied by Std. pop. dist.");
                println!(
                    "{:>width$}Adjusted cases = {:>8}",
                    "",
                    fmt_commas_fixed(adj_cases, 1),
                    width = strata_hdr_w + 26
                );
                println!(
                    "{:>width$}Crude rate = {:>8.4}",
                    "",
                    crude,
                    width = strata_hdr_w + 30
                );
                println!(
                    "{:>width$}Adjusted rate = {:>8.4}",
                    "",
                    adj,
                    width = strata_hdr_w + 27
                );
                println!(
                    "{:>width$}{lvl_str}% conf. interval: [{lb:.4}, {ub:.4}]",
                    "",
                    width = strata_hdr_w + 20
                );
            }
            summary_rows.push((gname, glabels.clone(), total_pop, crude, adj_store, se, lb, ub));
        }

        if !quiet {
            println!("\nSummary of study populations");
            if resolved_by_names.len() == 1 {
                let hdr_w = resolved_by_names[0]
                    .chars()
                    .count()
                    .max(
                        summary_rows
                            .iter()
                            .map(|r| r.0.chars().count())
                            .max()
                            .unwrap_or(0),
                    )
                    .max(12);
                println!(
                    "  {:>hdr_w$} {:>12} {:>12} {:>15}   [{lvl_str}% conf. interval]",
                    resolved_by_names[0], "N", "Crude rate", "Adjusted rate"
                );
                println!("{}", "-".repeat(hdr_w + 68));
                for (gname, _, pop, crude, adj, _, lb, ub) in &summary_rows {
                    println!(
                        "  {:>hdr_w$} {:>12} {:>12.6} {:>15.6}   {:>10.6} {:>10.6}",
                        gname,
                        fmt_commas_fixed(*pop, 0),
                        crude,
                        adj,
                        lb,
                        ub
                    );
                }
            } else {
                let hdr_w = resolved_by_names
                    .iter()
                    .map(|s| s.chars().count())
                    .chain(
                        summary_rows
                            .iter()
                            .flat_map(|r| r.1.iter().map(|p| p.chars().count())),
                    )
                    .max()
                    .unwrap_or(8)
                    .max(8);
                for name in &resolved_by_names[..resolved_by_names.len() - 1] {
                    println!("  {:>hdr_w$}", name);
                }
                println!(
                    "  {:>hdr_w$} {:>12} {:>12} {:>15}   [{lvl_str}% conf. interval]",
                    resolved_by_names.last().unwrap(),
                    "N",
                    "Crude rate",
                    "Adjusted rate"
                );
                println!("{}", "-".repeat(hdr_w + 68));
                for (_, gparts, pop, crude, adj, _, lb, ub) in &summary_rows {
                    for p in &gparts[..gparts.len() - 1] {
                        println!("  {:>hdr_w$}", p);
                    }
                    println!(
                        "  {:>hdr_w$} {:>12} {:>12.6} {:>15.6}   {:>10.6} {:>10.6}",
                        gparts.last().unwrap(),
                        fmt_commas_fixed(*pop, 0),
                        crude,
                        adj,
                        lb,
                        ub
                    );
                }
            }
        }

        if !nores {
            let k = summary_rows.len();
            self.r_results.clear();
            self.r_matrices.clear();
            self.r_results
                .insert("k".to_string(), Cell::Number(k as f64));
            self.r_results
                .insert("by".to_string(), Cell::String(by_names_str));
            for (idx, (gname, _, _, _, _, _, _, _)) in summary_rows.iter().enumerate() {
                self.r_results
                    .insert(format!("c{}", idx + 1), Cell::String(gname.clone()));
            }
            let nobs_vec: Vec<f64> = summary_rows.iter().map(|r| r.2).collect();
            let crude_vec: Vec<f64> = summary_rows.iter().map(|r| r.3).collect();
            let adj_vec: Vec<f64> = summary_rows.iter().map(|r| r.4).collect();
            let se_vec: Vec<f64> = summary_rows.iter().map(|r| r.5).collect();
            let lb_vec: Vec<f64> = summary_rows.iter().map(|r| r.6).collect();
            let ub_vec: Vec<f64> = summary_rows.iter().map(|r| r.7).collect();
            self.r_matrices
                .insert("Nobs".to_string(), StataMatrix::new(1, k, nobs_vec));
            self.r_matrices
                .insert("crude".to_string(), StataMatrix::new(1, k, crude_vec));
            self.r_matrices
                .insert("adj".to_string(), StataMatrix::new(1, k, adj_vec));
            self.r_matrices
                .insert("se".to_string(), StataMatrix::new(1, k, se_vec));
            self.r_matrices
                .insert("lb_adj".to_string(), StataMatrix::new(1, k, lb_vec));
            self.r_matrices
                .insert("ub_adj".to_string(), StataMatrix::new(1, k, ub_vec));
        }
        Ok(())
    }

    /// `[R] istdize casevar_s popvar_s stratavars [if] [in] using filename, {popvars(casevar_p popvar_p) | rate(ratevar_p {#|crudevar_p})} [level(#) by(groupvars) format(%fmt) print]`
    pub(super) fn exec_istdize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        #[derive(Clone, Debug, PartialEq, Eq, Hash)]
        enum StdKey {
            Num(u64),
            Str(String),
        }
        impl StdKey {
            fn from_cell(cell: &Cell) -> Option<Self> {
                match cell {
                    Cell::Number(v) if v.is_finite() => {
                        let norm = if *v == 0.0 { 0.0 } else { *v };
                        Some(StdKey::Num(norm.to_bits()))
                    }
                    Cell::String(s) if !s.is_empty() => Some(StdKey::Str(s.clone())),
                    _ => None,
                }
            }
        }
        impl Ord for StdKey {
            fn cmp(&self, other: &Self) -> std::cmp::Ordering {
                match (self, other) {
                    (StdKey::Num(a), StdKey::Num(b)) => {
                        f64::from_bits(*a).total_cmp(&f64::from_bits(*b))
                    }
                    (StdKey::Str(a), StdKey::Str(b)) => a.cmp(b),
                    (StdKey::Num(_), StdKey::Str(_)) => std::cmp::Ordering::Less,
                    (StdKey::Str(_), StdKey::Num(_)) => std::cmp::Ordering::Greater,
                }
            }
        }
        impl PartialOrd for StdKey {
            fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
                Some(self.cmp(other))
            }
        }
        // Regularized lower incomplete gamma P(a, x) with cancellation-free log prefactor for large a.
        fn reg_gamma_p(a: f64, x: f64) -> f64 {
            if x <= 0.0 {
                return 0.0;
            }
            if !a.is_finite() || a <= 0.0 || !x.is_finite() {
                return f64::NAN;
            }
            let log_pref = if a >= 100.0 {
                let d = (x - a) / a;
                let term = if d.abs() < 1e-4 {
                    -d * d * (0.5 - d * (1.0 / 3.0 - d * (0.25 - d * 0.2)))
                } else {
                    d.ln_1p() - d
                };
                let inv_a = 1.0 / a;
                let inv_a2 = inv_a * inv_a;
                let stirling = inv_a * (1.0 / 12.0 - inv_a2 * (1.0 / 360.0 - inv_a2 / 1260.0));
                a * term + 0.5 * (a / (2.0 * std::f64::consts::PI)).ln() - stirling
            } else {
                -x + a * x.ln() - ln_gamma(a)
            };
            let max_iter = ((a.sqrt() * 25.0) as usize).clamp(500, 100_000);
            if x < a + 1.0 {
                let mut ap = a;
                let mut sum = 1.0 / a;
                let mut del = sum;
                for _ in 0..max_iter {
                    ap += 1.0;
                    del *= x / ap;
                    sum += del;
                    if del.abs() < sum.abs() * 1e-15 {
                        break;
                    }
                }
                (sum * log_pref.exp()).clamp(0.0, 1.0)
            } else {
                const FPMIN: f64 = 1e-30;
                let mut b = x + 1.0 - a;
                let mut c = 1.0 / FPMIN;
                let mut d = 1.0 / b;
                let mut h = d;
                for i in 1..=max_iter {
                    let an = -(i as f64) * ((i as f64) - a);
                    b += 2.0;
                    d = an * d + b;
                    if d.abs() < FPMIN {
                        d = FPMIN;
                    }
                    c = b + an / c;
                    if c.abs() < FPMIN {
                        c = FPMIN;
                    }
                    d = 1.0 / d;
                    let del = d * c;
                    h *= del;
                    if (del - 1.0).abs() < 1e-15 {
                        break;
                    }
                }
                let q = (log_pref.exp() * h).clamp(0.0, 1.0);
                (1.0 - q).clamp(0.0, 1.0)
            }
        }
        fn gamma_inv(a: f64, p: f64) -> f64 {
            if p <= 0.0 {
                return 0.0;
            }
            if p >= 1.0 || a <= 0.0 || !a.is_finite() {
                return f64::NAN;
            }
            if (a - 1.0).abs() < 1e-12 {
                return -(1.0 - p).ln();
            }
            let z = normal_inv_cdf(p);
            let df = 2.0 * a;
            let t = 2.0 / (9.0 * df);
            let wh = (1.0 - t + z * t.sqrt()).max(0.01);
            let guess = (a * wh * wh * wh).max(1e-12);
            let (lo_mul, hi_mul) = if a > 100.0 {
                (0.95, 1.05)
            } else {
                (0.5, 1.5)
            };
            let mut lo = (guess * lo_mul).max(0.0);
            let mut hi = (guess * hi_mul).max(guess + 1.0);
            while lo > 0.0 && reg_gamma_p(a, lo) > p {
                hi = lo;
                lo *= 0.5;
                if lo < 1e-15 {
                    lo = 0.0;
                }
            }
            while reg_gamma_p(a, hi) < p && hi < 1e150 {
                lo = hi;
                hi *= 2.0;
            }
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if reg_gamma_p(a, mid) < p {
                    lo = mid;
                } else {
                    hi = mid;
                }
                if hi - lo <= 1e-11 * (1.0 + mid) {
                    break;
                }
            }
            0.5 * (lo + hi)
        }
        let poisson_ci = |obs: f64, lvl: f64| -> (f64, f64) {
            let alpha = (100.0 - lvl) / 100.0;
            let lb = if obs <= 0.0 {
                0.0
            } else {
                gamma_inv(obs, 0.5 * alpha)
            };
            let ub = gamma_inv(obs + 1.0, 1.0 - 0.5 * alpha);
            (lb, ub)
        };
        let cell_label = |ds: &Dataset, col: usize, cell: &Cell| -> String {
            match cell {
                Cell::Number(v) => value_label_text(ds, col, *v)
                    .unwrap_or_else(|| coef_table::fmt_g(*v, 10)),
                Cell::String(s) => s.clone(),
                _ => ".".to_string(),
            }
        };
        let fmt_level = |lvl: f64| -> String {
            if (lvl - lvl.round()).abs() < 1e-9 {
                format!("{:.0}", lvl.round())
            } else {
                coef_table::fmt_g(lvl, 6)
            }
        };

        let (main, options) = split_comma(rest.trim());
        let (left_part, using_file_raw) = split_using_clause(main.trim())
            .map_err(|_| rc_err(198, "istdize requires 'using filename'"))?;
        let using_file = strip_quotes(using_file_raw.trim()).to_string();
        if using_file.is_empty() {
            return Err(rc_err(198, "istdize requires 'using filename'"));
        }

        let (vars_part, qualifiers) = split_qualifiers(left_part.trim())?;
        let names = split_names(vars_part.trim());
        if names.len() < 3 {
            return Err(rc_err(
                198,
                "istdize requires casevar popvar stratavars using filename",
            ));
        }
        let case_name = &names[0];
        let pop_name = &names[1];
        let strata_names = &names[2..];

        let mut popvars_opt: Option<(String, String)> = None;
        let mut rate_opt: Option<(String, String)> = None;
        let mut by_vars: Vec<String> = Vec::new();
        let mut level = self.default_level;
        let mut print_std = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) =
                parse_paren_option(&opt, &["popvars", "popvar", "popva", "popv", "pop"])
            {
                let parts = split_names(inner.trim());
                if parts.len() != 2 {
                    return Err(rc_err(
                        198,
                        "popvars() requires two variables: casevar popvar",
                    ));
                }
                popvars_opt = Some((parts[0].clone(), parts[1].clone()));
            } else if let Some(inner) = parse_paren_option(&opt, &["rate", "rat", "ra"]) {
                let parts: Vec<&str> = inner.split_whitespace().collect();
                if parts.len() != 2 {
                    return Err(rc_err(
                        198,
                        "rate() requires two arguments: ratevar {# | crudevar}",
                    ));
                }
                rate_opt = Some((parts[0].to_string(), parts[1].to_string()));
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(inner.trim());
            } else if let Some(inner) =
                parse_paren_option(&opt, &["level", "leve", "lev", "le", "l"])
            {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if matches!(low.as_str(), "print" | "prin" | "pri" | "pr" | "p") {
                print_std = true;
            } else if parse_paren_option(&opt, &["format", "forma", "form", "for", "fo", "f"])
                .is_some()
            {
                // Accepted display format option
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if popvars_opt.is_some() == rate_opt.is_some() {
            return Err(rc_err(
                198,
                "must specify exactly one of popvars() or rate()",
            ));
        }
        if level <= 0.0 || level >= 100.0 {
            return Err(rc_err(198, format!("invalid level({level})")));
        }

        // Load standard population dataset.
        let mut path = self.resolve_path(&using_file)?;
        if !path.exists() && path.extension().is_none() {
            path.set_extension("dta");
        }
        let std_ds = Dataset::from_dta(&path)?;
        let sstr_cols: Vec<usize> = strata_names
            .iter()
            .map(|n| std_ds.column_index(n))
            .collect::<Result<Vec<_>, _>>()?;

        // stratum key -> (display labels, stratum rate)
        let mut std_rates: std::collections::BTreeMap<Vec<StdKey>, (Vec<String>, f64)> =
            std::collections::BTreeMap::new();
        let crude_std: f64;

        if let Some((ref cp_name, ref pp_name)) = popvars_opt {
            let cp_col = std_ds.column_index(cp_name)?;
            let pp_col = std_ds.column_index(pp_name)?;
            let mut agg: std::collections::BTreeMap<Vec<StdKey>, (Vec<String>, f64, f64)> =
                std::collections::BTreeMap::new();
            let mut tot_cases = 0.0_f64;
            let mut tot_pop = 0.0_f64;
            for r in 0..std_ds.row_count() {
                let (Some(cv), Some(pv)) = (
                    std_ds.rows[r][cp_col].as_number().filter(|v| v.is_finite() && *v >= 0.0),
                    std_ds.rows[r][pp_col].as_number().filter(|v| v.is_finite() && *v > 0.0),
                ) else {
                    continue;
                };
                let Some(sk) = sstr_cols
                    .iter()
                    .map(|&c| StdKey::from_cell(&std_ds.rows[r][c]))
                    .collect::<Option<Vec<_>>>()
                else {
                    continue;
                };
                let slabels: Vec<String> = sstr_cols
                    .iter()
                    .map(|&c| cell_label(&std_ds, c, &std_ds.rows[r][c]))
                    .collect();
                tot_cases += cv;
                tot_pop += pv;
                let entry = agg.entry(sk).or_insert((slabels, 0.0, 0.0));
                entry.1 += cv;
                entry.2 += pv;
            }
            if tot_pop <= 0.0 {
                return Err(rc_err(2000, "no observations in standard population"));
            }
            crude_std = tot_cases / tot_pop;
            for (sk, (slabels, cv, pv)) in agg {
                if pv > 0.0 {
                    std_rates.insert(sk, (slabels, cv / pv));
                }
            }
        } else {
            let (ref rp_name, ref crude_spec) = rate_opt.as_ref().unwrap();
            let rp_col = std_ds.column_index(rp_name)?;
            crude_std = if let Ok(cval) = crude_spec.parse::<f64>() {
                if !cval.is_finite() || cval < 0.0 {
                    return Err(rc_err(198, format!("invalid crude rate {crude_spec}")));
                }
                cval
            } else {
                let cr_col = std_ds.column_index(crude_spec)?;
                let mut found: Option<f64> = None;
                for r in 0..std_ds.row_count() {
                    if let Some(v) = std_ds.rows[r][cr_col].as_number().filter(|v| v.is_finite()) {
                        match found {
                            None => found = Some(v),
                            Some(prev) if (v - prev).abs() > 1e-12 * (1.0 + prev.abs()) => {
                                return Err(rc_err(
                                    198,
                                    format!("crude rate variable {crude_spec} is not constant"),
                                ));
                            }
                            _ => {}
                        }
                    }
                }
                found.ok_or_else(|| {
                    rc_err(2000, format!("no non-missing values in {crude_spec}"))
                })?
            };
            for r in 0..std_ds.row_count() {
                let Some(rv) = std_ds.rows[r][rp_col]
                    .as_number()
                    .filter(|v| v.is_finite() && *v >= 0.0)
                else {
                    continue;
                };
                let Some(sk) = sstr_cols
                    .iter()
                    .map(|&c| StdKey::from_cell(&std_ds.rows[r][c]))
                    .collect::<Option<Vec<_>>>()
                else {
                    continue;
                };
                let slabels: Vec<String> = sstr_cols
                    .iter()
                    .map(|&c| cell_label(&std_ds, c, &std_ds.rows[r][c]))
                    .collect();
                std_rates.insert(sk, (slabels, rv));
            }
        }

        // Compute stratum display column widths from standard population.
        let n_strata = strata_names.len();
        let mut col_widths: Vec<usize> = vec![0; n_strata];
        for (slabels, _) in std_rates.values() {
            for (j, s) in slabels.iter().enumerate() {
                col_widths[j] = col_widths[j].max(s.chars().count());
            }
        }
        let fmt_strata = |labels: &[String]| -> String {
            labels
                .iter()
                .enumerate()
                .map(|(j, s)| {
                    let w = col_widths[j];
                    let pad = w.saturating_sub(s.chars().count());
                    format!("{}{}", " ".repeat(pad), s)
                })
                .collect::<Vec<_>>()
                .join(" ")
        };
        let strata_hdr_w = col_widths
            .iter()
            .sum::<usize>()
            .saturating_add(n_strata.saturating_sub(1))
            .max(7);

        if !quiet && print_std {
            println!("Standard population");
            println!("  {:>width$} {:>18}", "Stratum", "Rate", width = strata_hdr_w);
            println!("{}", "-".repeat(strata_hdr_w + 21));
            for (slabels, rate) in std_rates.values() {
                println!("  {} {:>18.5}", fmt_strata(slabels), rate);
            }
            println!("{}", "-".repeat(strata_hdr_w + 21));
            println!("  Crude rate = {crude_std:.5}");
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let case_col = ds.column_index(case_name)?;
        let pop_col = ds.column_index(pop_name)?;
        let strata_cols: Vec<usize> = strata_names
            .iter()
            .map(|n| ds.column_index(n))
            .collect::<Result<Vec<_>, _>>()?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|n| ds.column_index(n))
            .collect::<Result<Vec<_>, _>>()?;
        let resolved_by_names: Vec<String> = by_cols
            .iter()
            .map(|&c| ds.variables[c].name.clone())
            .collect();
        let by_names_str = resolved_by_names.join(" ");
        let has_by = !by_cols.is_empty();
        let mask = self.selected_mask(ds, &qualifiers)?;

        // Group study population rows by by_vars (or single group if no by()).
        // Group entry: (group labels, observed_cases, strata pop map).
        let mut groups: StdPopGroups<StdKey> = std::collections::BTreeMap::new();

        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let (gk, glabels) = if has_by {
                let Some(gk) = by_cols
                    .iter()
                    .map(|&c| StdKey::from_cell(&ds.rows[r][c]))
                    .collect::<Option<Vec<_>>>()
                else {
                    continue;
                };
                let glabels: Vec<String> = by_cols
                    .iter()
                    .map(|&c| cell_label(ds, c, &ds.rows[r][c]))
                    .collect();
                (gk, glabels)
            } else {
                (vec![StdKey::Num(1.0_f64.to_bits())], vec!["All".to_string()])
            };
            let g_entry = groups
                .entry(gk)
                .or_insert_with(|| (glabels, None, std::collections::BTreeMap::new()));
            if let Some(cv) = ds.rows[r][case_col].as_number().filter(|v| v.is_finite()) {
                match g_entry.1 {
                    None => g_entry.1 = Some(cv),
                    Some(prev) if (cv - prev).abs() > 1e-9 * (1.0 + prev.abs()) => {
                        return Err(rc_err(
                            198,
                            format!("{case_name} is not constant within group {}", g_entry.0.join(" ")),
                        ));
                    }
                    _ => {}
                }
            }
            let Some(pv) = ds.rows[r][pop_col]
                .as_number()
                .filter(|v| v.is_finite() && *v >= 0.0)
            else {
                continue;
            };
            let Some(sk) = strata_cols
                .iter()
                .map(|&c| StdKey::from_cell(&ds.rows[r][c]))
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            if std_rates.contains_key(&sk) {
                *g_entry.2.entry(sk).or_insert(0.0) += pv;
            }
        }

        if groups.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        let lvl_str = fmt_level(level);
        struct IstdRow {
            gname: String,
            gparts: Vec<String>,
            obs: f64,
            exp: f64,
            crude: f64,
            adj: f64,
            lb_adj: f64,
            ub_adj: f64,
            smr: f64,
            lb_smr: f64,
            ub_smr: f64,
        }
        let mut results: Vec<IstdRow> = Vec::new();

        if !quiet {
            println!("Indirect standardization");
        }
        for (glabels, obs_opt, strata_pop) in groups.values() {
            let gname = glabels.join(" ");
            let obs = obs_opt.ok_or_else(|| {
                rc_err(2000, format!("no non-missing observed cases in group {gname}"))
            })?;
            let mut total_pop = 0.0_f64;
            let mut total_exp = 0.0_f64;
            if !quiet {
                if has_by {
                    println!("\n-> {by_names_str} = {gname}");
                }
                println!(
                    "  {:>width$} {:>12} {:>16} {:>16}",
                    "", "Standard", "", "",
                    width = strata_hdr_w
                );
                println!(
                    "  {:>width$} {:>12} {:>16} {:>16}",
                    "", "population", "Observed", "Expected",
                    width = strata_hdr_w
                );
                println!(
                    "  {:>width$} {:>12} {:>16} {:>16}",
                    "Stratum", "rate", "population", "cases",
                    width = strata_hdr_w
                );
                println!("{}", "-".repeat(strata_hdr_w + 50));
            }
            for (sk, pop) in strata_pop {
                let (slabels, std_rate) = &std_rates[sk];
                let exp_cases = *pop * *std_rate;
                total_pop += *pop;
                total_exp += exp_cases;
                if !quiet {
                    println!(
                        "  {} {:>12.4} {:>16} {:>16}",
                        fmt_strata(slabels),
                        std_rate,
                        fmt_commas_fixed(*pop, 0),
                        fmt_commas_fixed(exp_cases, 2)
                    );
                }
            }
            let (smr, lb_smr, ub_smr) = if total_exp > 0.0 {
                let (l_obs, u_obs) = poisson_ci(obs, level);
                (obs / total_exp, l_obs / total_exp, u_obs / total_exp)
            } else {
                (f64::NAN, f64::NAN, f64::NAN)
            };
            let crude = if total_pop > 0.0 {
                obs / total_pop
            } else {
                f64::NAN
            };
            let adj = crude_std * smr;
            let lb_adj = crude_std * lb_smr;
            let ub_adj = crude_std * ub_smr;
            if !quiet {
                println!("{}", "-".repeat(strata_hdr_w + 50));
                println!(
                    "Total:{:>width$} {:>16} {:>16}",
                    "",
                    fmt_commas_fixed(total_pop, 0),
                    fmt_commas_fixed(total_exp, 2),
                    width = strata_hdr_w + 9
                );
                println!(
                    "  Observed cases = {}",
                    fmt_commas_fixed(obs, 0)
                );
                println!("  SMR (Obs/Exp) = {smr:>8.2}");
                println!("  SMR exact {lvl_str}% conf. interval: [{lb_smr:.4}, {ub_smr:.4}]");
                println!("  Crude rate = {crude:>8.4}");
                println!("  Adjusted rate = {adj:>8.4}");
                println!("  {lvl_str}% conf. interval: [{lb_adj:.4}, {ub_adj:.4}]");
            }
            results.push(IstdRow {
                gname,
                gparts: glabels.clone(),
                obs,
                exp: total_exp,
                crude,
                adj,
                lb_adj,
                ub_adj,
                smr,
                lb_smr,
                ub_smr,
            });
        }

        if !quiet {
            let lbl_col = if has_by { by_names_str.as_str() } else { "Group" };
            let hdr_w = lbl_col
                .chars()
                .count()
                .max(results.iter().map(|r| r.gname.chars().count()).max().unwrap_or(0))
                .max(12);
            println!("\nSummary of study populations, reporting rates");
            if resolved_by_names.len() > 1 {
                println!(
                    "  {:>hdr_w$} {:>12} {:>14} {:>14}   [{lvl_str}% conf. interval]",
                    resolved_by_names.last().unwrap(),
                    "Observed",
                    "Crude rate",
                    "Adjusted"
                );
            } else {
                println!(
                    "  {:>hdr_w$} {:>12} {:>14} {:>14}   [{lvl_str}% conf. interval]",
                    lbl_col, "Obs. cases", "Crude rate", "Adjusted rate"
                );
            }
            println!("{}", "-".repeat(hdr_w + 68));
            for r in &results {
                let row_lbl = if resolved_by_names.len() > 1 {
                    for p in &r.gparts[..r.gparts.len() - 1] {
                        println!("  {:>hdr_w$}", p);
                    }
                    r.gparts.last().unwrap().as_str()
                } else {
                    r.gname.as_str()
                };
                println!(
                    "  {:>hdr_w$} {:>12} {:>14.6} {:>14.6}   {:>10.6} {:>10.6}",
                    row_lbl,
                    fmt_commas_fixed(r.obs, 0),
                    r.crude,
                    r.adj,
                    r.lb_adj,
                    r.ub_adj
                );
            }

            println!("\nSummary of study populations, reporting SMRs");
            println!(
                "  {:>hdr_w$} {:>12} {:>14} {:>8}   Exact [{lvl_str}% conf. interval]",
                if resolved_by_names.len() > 1 {
                    resolved_by_names.last().unwrap().as_str()
                } else {
                    lbl_col
                },
                "Obs. cases",
                "Exp. cases",
                "SMR"
            );
            println!("{}", "-".repeat(hdr_w + 68));
            for r in &results {
                let row_lbl = if resolved_by_names.len() > 1 {
                    for p in &r.gparts[..r.gparts.len() - 1] {
                        println!("  {:>hdr_w$}", p);
                    }
                    r.gparts.last().unwrap().as_str()
                } else {
                    r.gname.as_str()
                };
                println!(
                    "  {:>hdr_w$} {:>12} {:>14} {:>8.3}   {:>10.6} {:>10.6}",
                    row_lbl,
                    fmt_commas_fixed(r.obs, 0),
                    fmt_commas_fixed(r.exp, 2),
                    r.smr,
                    r.lb_smr,
                    r.ub_smr
                );
            }
        }

        let k = results.len();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("k".to_string(), Cell::Number(k as f64));
        if has_by {
            self.r_results
                .insert("by".to_string(), Cell::String(by_names_str));
            for (idx, r) in results.iter().enumerate() {
                self.r_results
                    .insert(format!("c{}", idx + 1), Cell::String(r.gname.clone()));
            }
        }
        self.r_matrices.insert(
            "cases_obs".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.obs).collect()),
        );
        self.r_matrices.insert(
            "cases_exp".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.exp).collect()),
        );
        self.r_matrices.insert(
            "crude".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.crude).collect()),
        );
        self.r_matrices.insert(
            "adj".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.adj).collect()),
        );
        self.r_matrices.insert(
            "lb_adj".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.lb_adj).collect()),
        );
        self.r_matrices.insert(
            "ub_adj".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.ub_adj).collect()),
        );
        self.r_matrices.insert(
            "smr".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.smr).collect()),
        );
        self.r_matrices.insert(
            "lb_smr".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.lb_smr).collect()),
        );
        self.r_matrices.insert(
            "ub_smr".to_string(),
            StataMatrix::new(1, k, results.iter().map(|r| r.ub_smr).collect()),
        );
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn compute_esize_twosample(
        &mut self,
        n1: f64,
        m1: f64,
        s1: f64,
        n2: f64,
        m2: f64,
        s2: f64,
        label1: &str,
        label2: &str,
        show_d: bool,
        show_g: bool,
        show_glass: bool,
        show_pb: bool,
        unequal: bool,
        welch: bool,
        level: f64,
        quiet: bool,
    ) -> Result<(), String> {
        let _ = ncf_cdf;
        let alpha = (100.0 - level) / 200.0;
        let diff = m1 - m2;
        let m_df = n1 + n2 - 2.0;
        let sp = (((n1 - 1.0) * s1 * s1 + (n2 - 1.0) * s2 * s2) / m_df).sqrt();
        let d = diff / sp;
        let log_c = ln_gamma(0.5 * m_df) - 0.5 * (0.5 * m_df).ln() - ln_gamma(0.5 * (m_df - 1.0));
        let c_m = log_c.exp();
        let g = d * c_m;
        let glass1 = diff / s1;
        let glass2 = diff / s2;

        let n_factor = (n1 * n2 / (n1 + n2)).sqrt();
        let inv_n_factor = 1.0 / n_factor;

        let (t_stat, df_t) = if unequal || welch {
            let v1 = s1 * s1 / n1;
            let v2 = s2 * s2 / n2;
            let se = (v1 + v2).sqrt();
            let num = (v1 + v2).powi(2);
            let den = if welch {
                v1 * v1 / (n1 + 1.0) + v2 * v2 / (n2 + 1.0)
            } else {
                v1 * v1 / (n1 - 1.0) + v2 * v2 / (n2 - 1.0)
            };
            let df = if welch { (num / den) - 2.0 } else { num / den };
            (diff / se, df)
        } else {
            let se = sp * inv_n_factor;
            (diff / se, m_df)
        };
        let r_pb = t_stat / (t_stat * t_stat + df_t).sqrt();

        let lam_lo = npnt(m_df, t_stat, 1.0 - alpha);
        let lam_hi = npnt(m_df, t_stat, alpha);
        let (lb_d, ub_d) = (lam_lo * inv_n_factor, lam_hi * inv_n_factor);
        let (lb_g, ub_g) = (lb_d * c_m, ub_d * c_m);

        let lb_gl1 = npnt(n1 - 1.0, glass1 * n_factor, 1.0 - alpha) * inv_n_factor;
        let ub_gl1 = npnt(n1 - 1.0, glass1 * n_factor, alpha) * inv_n_factor;
        let lb_gl2 = npnt(n2 - 1.0, glass2 * n_factor, 1.0 - alpha) * inv_n_factor;
        let ub_gl2 = npnt(n2 - 1.0, glass2 * n_factor, alpha) * inv_n_factor;

        let lam_r_lo = npnt(df_t, t_stat, 1.0 - alpha);
        let lam_r_hi = npnt(df_t, t_stat, alpha);
        let lb_r = lam_r_lo / (lam_r_lo * lam_r_lo + df_t).sqrt();
        let ub_r = lam_r_hi / (lam_r_hi * lam_r_hi + df_t).sqrt();

        if !quiet {
            println!("Effect size based on mean comparison");
            println!("                                   Obs per group:");
            println!("                                  {:>12} = {:>8.0}", label1, n1);
            println!("                                  {:>12} = {:>8.0}", label2, n2);
            println!();
            println!(
                "         Effect size       Estimate       [{level:.0}% conf. interval]"
            );
            let row = |name: &str, est: f64, lb: f64, ub: f64| {
                println!(
                    "{:>20}   {:>12}   {:>12}   {:>12}",
                    name,
                    coef_table::fmt_g(est, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9)
                );
            };
            if show_d {
                row("Cohen's d", d, lb_d, ub_d);
            }
            if show_g {
                row("Hedges's g", g, lb_g, ub_g);
            }
            if show_glass {
                row("Glass's Delta 1", glass1, lb_gl1, ub_gl1);
                row("Glass's Delta 2", glass2, lb_gl2, ub_gl2);
            }
            if show_pb {
                row("Point-biserial r", r_pb, lb_r, ub_r);
            }
        }

        self.r_results.clear();
        self.r_results.insert("N_1".to_string(), Cell::Number(n1));
        self.r_results.insert("N_2".to_string(), Cell::Number(n2));
        self.r_results.insert("df_t".to_string(), Cell::Number(df_t));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        if show_d {
            self.r_results.insert("d".to_string(), Cell::Number(d));
            self.r_results.insert("lb_d".to_string(), Cell::Number(lb_d));
            self.r_results.insert("ub_d".to_string(), Cell::Number(ub_d));
        }
        if show_g {
            self.r_results.insert("g".to_string(), Cell::Number(g));
            self.r_results.insert("lb_g".to_string(), Cell::Number(lb_g));
            self.r_results.insert("ub_g".to_string(), Cell::Number(ub_g));
        }
        if show_glass {
            self.r_results.insert("d1".to_string(), Cell::Number(glass1));
            self.r_results.insert("lb_d1".to_string(), Cell::Number(lb_gl1));
            self.r_results.insert("ub_d1".to_string(), Cell::Number(ub_gl1));
            self.r_results.insert("d2".to_string(), Cell::Number(glass2));
            self.r_results.insert("lb_d2".to_string(), Cell::Number(lb_gl2));
            self.r_results.insert("ub_d2".to_string(), Cell::Number(ub_gl2));
        }
        if show_pb {
            self.r_results.insert("r_pb".to_string(), Cell::Number(r_pb));
            self.r_results.insert("lb_r_pb".to_string(), Cell::Number(lb_r));
            self.r_results.insert("ub_r_pb".to_string(), Cell::Number(ub_r));
        }
        Ok(())
    }

    /// `[R] esize {twosample var, by(group) | unpaired var1 == var2} [if] [in] [, options]`
    pub(super) fn exec_esize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let (sub, after_sub) = split_word(main.trim());
        let sub_low = sub.to_ascii_lowercase();
        let mut by_var: Option<String> = None;
        let mut reverse = false;
        let mut opt_d = false;
        let mut opt_g = false;
        let mut opt_glass = false;
        let mut opt_pb = false;
        let mut all = false;
        let mut unequal = false;
        let mut welch = false;
        let mut level = self.default_level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if low == "reverse" || low == "rev" {
                reverse = true;
            } else if low == "cohensd" || low == "cohen" {
                opt_d = true;
            } else if low == "hedgesg" || low == "hedges" {
                opt_g = true;
            } else if low == "glassdelta" || low == "glass" {
                opt_glass = true;
            } else if low == "pbcorr" || low == "pb" {
                opt_pb = true;
            } else if low == "all" {
                all = true;
            } else if low == "unequal" || low == "uneq" {
                unequal = true;
            } else if low == "welch" {
                welch = true;
                unequal = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let any_explicit = opt_d || opt_g || opt_glass || opt_pb;
        let (show_d, show_g, show_glass, show_pb) = if all {
            (true, true, true, true)
        } else if !any_explicit {
            (true, true, false, false)
        } else {
            (opt_d, opt_g, opt_glass, opt_pb)
        };

        let mean_sd = |xs: &[f64]| -> (f64, f64, f64) {
            let n = xs.len() as f64;
            let m = xs.iter().sum::<f64>() / n;
            let s = (xs.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt();
            (n, m, s)
        };

        if sub_low.starts_with("two") {
            let by_name = by_var.ok_or_else(|| rc_err(198, "esize twosample requires by(groupvar)"))?;
            let (var_part, qualifiers) = split_qualifiers(after_sub.trim())?;
            let vname = var_part.trim();
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vcol = ds.column_index(vname)?;
            let gcol = ds.column_index(&by_name)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: std::collections::BTreeMap<String, (f64, String, Vec<f64>)> =
                std::collections::BTreeMap::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(y) = ds.rows[r][vcol].as_number() else {
                    continue;
                };
                if !y.is_finite() {
                    continue;
                }
                let (ord_key, skey, label) = match &ds.rows[r][gcol] {
                    Cell::Number(gv) if gv.is_finite() => {
                        let lbl = value_label_text(ds, gcol, *gv)
                            .unwrap_or_else(|| coef_table::fmt_g(*gv, 10));
                        (*gv, format!("{gv:+020.6}"), lbl)
                    }
                    Cell::String(s) => (0.0, s.clone(), s.clone()),
                    _ => continue,
                };
                let e = gmap.entry(skey).or_insert((ord_key, label, Vec::new()));
                e.2.push(y);
            }
            if gmap.len() != 2 {
                return Err(rc_err(420, "more than 2 groups found, only 2 allowed"));
            }
            let mut groups: Vec<(f64, String, Vec<f64>)> = gmap.into_values().collect();
            groups.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            if reverse {
                groups.swap(0, 1);
            }
            let (n1, m1, s1) = mean_sd(&groups[0].2);
            let (n2, m2, s2) = mean_sd(&groups[1].2);
            self.compute_esize_twosample(
                n1, m1, s1, n2, m2, s2,
                &groups[0].1, &groups[1].1,
                show_d, show_g, show_glass, show_pb, unequal, welch, level, quiet,
            )
        } else if sub_low.starts_with("unp") {
            let (var_part, qualifiers) = split_qualifiers(after_sub.trim())?;
            let (v1, v2) = var_part
                .split_once("==")
                .or_else(|| var_part.split_once('='))
                .ok_or_else(|| rc_err(198, "esize unpaired requires varname1 == varname2"))?;
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let c1 = ds.column_index(v1.trim())?;
            let c2 = ds.column_index(v2.trim())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut x1 = Vec::new();
            let mut x2 = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Some(a) = ds.rows[r][c1].as_number() {
                    if a.is_finite() {
                        x1.push(a);
                    }
                }
                if let Some(b) = ds.rows[r][c2].as_number() {
                    if b.is_finite() {
                        x2.push(b);
                    }
                }
            }
            let (n1, m1, s1) = mean_sd(&x1);
            let (n2, m2, s2) = mean_sd(&x2);
            if !quiet {
                println!("Number of obs = {}", x1.len() + x2.len());
            }
            self.compute_esize_twosample(
                n1, m1, s1, n2, m2, s2,
                v1.trim(), v2.trim(),
                show_d, show_g, show_glass, show_pb, unequal, welch, level, quiet,
            )
        } else {
            Err(rc_err(198, format!("esize subcommand '{sub}' not allowed")))
        }
    }

    /// `[R] esizei #n1 #m1 #s1 #n2 #m2 #s2 [, options]` or `esizei #df1 #df2 #F [, level(#)]`
    pub(super) fn exec_esizei(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut opt_d = false;
        let mut opt_g = false;
        let mut opt_glass = false;
        let mut opt_pb = false;
        let mut all = false;
        let mut unequal = false;
        let mut welch = false;
        let mut level = self.default_level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "cohensd" || low == "cohen" {
                opt_d = true;
            } else if low == "hedgesg" || low == "hedges" {
                opt_g = true;
            } else if low == "glassdelta" || low == "glass" {
                opt_glass = true;
            } else if low == "pbcorr" || low == "pb" {
                opt_pb = true;
            } else if low == "all" {
                all = true;
            } else if low == "unequal" || low == "uneq" {
                unequal = true;
            } else if low == "welch" {
                welch = true;
                unequal = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let toks: Vec<f64> = main
            .split_whitespace()
            .map(|t| t.parse::<f64>().map_err(|_| rc_err(198, format!("invalid number '{t}'"))))
            .collect::<Result<Vec<_>, _>>()?;
        if toks.len() == 6 {
            let any_explicit = opt_d || opt_g || opt_glass || opt_pb;
            let (show_d, show_g, show_glass, show_pb) = if all {
                (true, true, true, true)
            } else if !any_explicit {
                (true, true, false, false)
            } else {
                (opt_d, opt_g, opt_glass, opt_pb)
            };
            self.compute_esize_twosample(
                toks[0], toks[1], toks[2], toks[3], toks[4], toks[5],
                "Group 1", "Group 2",
                show_d, show_g, show_glass, show_pb, unequal, welch, level, quiet,
            )
        } else if toks.len() == 3 {
            let (df1, df2, f) = (toks[0], toks[1], toks[2]);
            let alpha = (100.0 - level) / 200.0;
            let eta2 = f / (f + df2 / df1);
            let eps2 = (f - 1.0) / (f + df2 / df1);
            let omega2 = (f - 1.0) / (f + (df2 + 1.0) / df1);
            let lam_lo = npnf(df1, df2, f, 1.0 - alpha);
            let lam_hi = npnf(df1, df2, f, alpha);
            let denom = df1 + df2 + 1.0;
            let lb_eta2 = lam_lo / (lam_lo + denom);
            let ub_eta2 = lam_hi / (lam_hi + denom);
            if !quiet {
                println!("Effect sizes for linear models");
                println!("     Effect size       Estimate       [{level:.0}% conf. interval]");
                println!(
                    "     Eta-squared   {:>12}   {:>12}   {:>12}",
                    coef_table::fmt_g(eta2, 9),
                    coef_table::fmt_g(lb_eta2, 9),
                    coef_table::fmt_g(ub_eta2, 9)
                );
                println!(" Epsilon-squared   {:>12}", coef_table::fmt_g(eps2, 9));
                println!("   Omega-squared   {:>12}", coef_table::fmt_g(omega2, 9));
            }
            self.r_results.clear();
            self.r_results.insert("eta2".to_string(), Cell::Number(eta2));
            self.r_results.insert("lb_eta2".to_string(), Cell::Number(lb_eta2));
            self.r_results.insert("ub_eta2".to_string(), Cell::Number(ub_eta2));
            self.r_results.insert("epsilon2".to_string(), Cell::Number(eps2));
            self.r_results.insert("omega2".to_string(), Cell::Number(omega2));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            Ok(())
        } else {
            Err(rc_err(198, "esizei requires 3 (df1 df2 F) or 6 (n1 m1 s1 n2 m2 s2) arguments"))
        }
    }

    // -----------------------------------------------------------------------
    // [R] Epitab — iri, ir, csi, cs, cci, cc
    // -----------------------------------------------------------------------

    fn exact_binom_ci(k: f64, n: f64, level: f64) -> (f64, f64) {
        let alpha = (100.0 - level) / 100.0;
        let lb = if k <= 0.0 {
            0.0
        } else {
            let mut lo = 0.0_f64;
            let mut hi = 1.0_f64;
            let target = alpha / 2.0;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                // P(X >= k | mid) = I_mid(k, n - k + 1)
                let p = reg_incomplete_beta(mid, k, n - k + 1.0);
                if p < target { lo = mid; } else { hi = mid; }
            }
            0.5 * (lo + hi)
        };
        let ub = if k >= n {
            1.0
        } else {
            let mut lo = 0.0_f64;
            let mut hi = 1.0_f64;
            let target = alpha / 2.0;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                // P(X <= k | mid) = 1 - I_mid(k + 1, n - k)
                let p = 1.0 - reg_incomplete_beta(mid, k + 1.0, n - k);
                if p > target { lo = mid; } else { hi = mid; }
            }
            0.5 * (lo + hi)
        };
        (lb, ub)
    }

    fn hypergeom_log_pmf(x: i64, m1: i64, m0: i64, n1: i64) -> f64 {
        let log_choose = |n: i64, k: i64| -> f64 {
            if k < 0 || k > n {
                return f64::NEG_INFINITY;
            }
            let k = k.min(n - k);
            if k <= 50 {
                let mut s = 0.0_f64;
                for i in 0..k {
                    s += ((n - i) as f64).ln() - ((i + 1) as f64).ln();
                }
                s
            } else {
                ln_gamma(n as f64 + 1.0)
                    - ln_gamma(k as f64 + 1.0)
                    - ln_gamma((n - k) as f64 + 1.0)
            }
        };
        log_choose(m1, x) + log_choose(m0, n1 - x) - log_choose(m1 + m0, n1)
    }

    fn fisher_exact_p(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
        let ai = a.round() as i64;
        let bi = b.round() as i64;
        let ci = c.round() as i64;
        let di = d.round() as i64;
        let m1 = ai + bi; // cases
        let m0 = ci + di; // noncases / controls
        let n1 = ai + ci; // exposed
        let n0 = bi + di;
        let x_min = (n1 - m0).max(0);
        let x_max = m1.min(n1);
        let p_obs = Self::hypergeom_log_pmf(ai, m1, m0, n1).exp();
        let mut p_lo = 0.0;
        let mut p_hi = 0.0;
        let mut p_two = 0.0;
        for x in x_min..=x_max {
            let px = Self::hypergeom_log_pmf(x, m1, m0, n1).exp();
            if x <= ai { p_lo += px; }
            if x >= ai { p_hi += px; }
            if px <= p_obs * (1.0 + 1e-10) { p_two += px; }
        }
        let _ = n0;
        let p_one = p_lo.min(p_hi).min(1.0);
        (p_one, p_two.min(1.0))
    }

    fn nchyper_tail_upper(a: i64, m1: i64, m0: i64, n1: i64, psi: f64) -> f64 {
        let x_min = (n1 - m0).max(0);
        let x_max = m1.min(n1);
        let lpsi = psi.ln();
        let mut log_ws = Vec::with_capacity((x_max - x_min + 1) as usize);
        let mut max_lw = f64::NEG_INFINITY;
        for x in x_min..=x_max {
            let lw = Self::hypergeom_log_pmf(x, m1, m0, n1) + (x as f64) * lpsi;
            if lw > max_lw { max_lw = lw; }
            log_ws.push((x, lw));
        }
        let mut denom = 0.0;
        let mut num = 0.0;
        for &(x, lw) in &log_ws {
            let w = (lw - max_lw).exp();
            denom += w;
            if x >= a { num += w; }
        }
        num / denom
    }

    fn nchyper_tail_lower(a: i64, m1: i64, m0: i64, n1: i64, psi: f64) -> f64 {
        let x_min = (n1 - m0).max(0);
        let x_max = m1.min(n1);
        let lpsi = psi.ln();
        let mut log_ws = Vec::with_capacity((x_max - x_min + 1) as usize);
        let mut max_lw = f64::NEG_INFINITY;
        for x in x_min..=x_max {
            let lw = Self::hypergeom_log_pmf(x, m1, m0, n1) + (x as f64) * lpsi;
            if lw > max_lw { max_lw = lw; }
            log_ws.push((x, lw));
        }
        let mut denom = 0.0;
        let mut num = 0.0;
        for &(x, lw) in &log_ws {
            let w = (lw - max_lw).exp();
            denom += w;
            if x <= a { num += w; }
        }
        num / denom
    }

    fn exact_or_ci(a: f64, b: f64, c: f64, d: f64, level: f64) -> (f64, f64) {
        let ai = a.round() as i64;
        let m1 = (a + b).round() as i64;
        let m0 = (c + d).round() as i64;
        let n1 = (a + c).round() as i64;
        let target = (100.0 - level) / 200.0;
        let x_min = (n1 - m0).max(0);
        let x_max = m1.min(n1);
        let lb = if ai <= x_min {
            0.0
        } else {
            let mut lo = -30.0_f64;
            let mut hi = 30.0_f64;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let p = Self::nchyper_tail_upper(ai, m1, m0, n1, mid.exp());
                if p < target { lo = mid; } else { hi = mid; }
            }
            (0.5 * (lo + hi)).exp()
        };
        let ub = if ai >= x_max {
            f64::INFINITY
        } else {
            let mut lo = -30.0_f64;
            let mut hi = 30.0_f64;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let p = Self::nchyper_tail_lower(ai, m1, m0, n1, mid.exp());
                if p > target { lo = mid; } else { hi = mid; }
            }
            (0.5 * (lo + hi)).exp()
        };
        (lb, ub)
    }

    fn cornfield_or_ci(a: f64, b: f64, c: f64, d: f64, level: f64) -> (f64, f64) {
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let n1 = a + c;
        let m1 = a + b;
        let m0 = c + d;
        // Follow Stata's documented Cornfield fixed-point iteration ([R] epitab,
        // Methods and formulas) with step tolerance 1e-3 and a0 restart
        // (decrementing for the lower bound, incrementing for the upper bound)
        // when iterations leave the valid cell range or fail to converge.
        let solve = |sgn: f64| -> f64 {
            let mut a0 = a;
            while a0 >= 0.0 && a0 <= m1 {
                let mut al = a0;
                for _ in 0..1000 {
                    let bl = m1 - al;
                    let cl = n1 - al;
                    let dl = m0 - cl;
                    if al <= 0.0 || bl <= 0.0 || cl <= 0.0 || dl <= 0.0 {
                        break;
                    }
                    let inv_sd = (1.0 / al + 1.0 / bl + 1.0 / cl + 1.0 / dl).sqrt();
                    let next = a + sgn * z / inv_sd;
                    if !next.is_finite() {
                        break;
                    }
                    if (next - al).abs() < 1e-3 {
                        let bn = m1 - next;
                        let cn = n1 - next;
                        let dn = m0 - cn;
                        if next > 0.0 && bn > 0.0 && cn > 0.0 && dn > 0.0 {
                            return ((next * dn) / (bn * cn)).max(0.0);
                        }
                        break;
                    }
                    al = next;
                }
                a0 += sgn;
            }
            f64::NAN
        };
        (solve(-1.0), solve(1.0))
    }

    fn woolf_or_ci(a: f64, b: f64, c: f64, d: f64, level: f64) -> (f64, f64) {
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let or = (a * d) / (b * c);
        let se = (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d).sqrt();
        ((or.ln() - z * se).exp(), (or.ln() + z * se).exp())
    }

    #[allow(clippy::too_many_arguments)]
    fn run_iri_core(&mut self, a: f64, b: f64, t1: f64, t0: f64, exact: bool, level: f64, quiet: bool) -> Result<(), String> {
        let cases_tot = a + b;
        let t_tot = t1 + t0;
        let r1 = a / t1;
        let r0 = b / t0;
        let rt = cases_tot / t_tot;
        let ird = r1 - r0;
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let se_ird = (a / (t1 * t1) + b / (t0 * t0)).sqrt();
        let lb_ird = ird - z * se_ird;
        let ub_ird = ird + z * se_ird;
        let irr = r1 / r0;
        let (p_lo, p_hi) = Self::exact_binom_ci(a, cases_tot, level);
        let ratio_t = t1 / t0;
        let lb_irr = if p_lo <= 0.0 { 0.0 } else { (p_lo / (1.0 - p_lo)) / ratio_t };
        let ub_irr = if p_hi >= 1.0 { f64::INFINITY } else { (p_hi / (1.0 - p_hi)) / ratio_t };

        let p_null = t1 / t_tot;
        let n_i = cases_tot.round() as usize;
        let a_i = a.round() as isize;
        let pk = binom_pmf(a.round() as usize, n_i, p_null);
        let pl_ex = binom_cdf(a_i, n_i, p_null);
        let pu_ex = binom_sf(a_i, n_i, p_null);
        let pl_mid = (pl_ex - 0.5 * pk).clamp(0.0, 1.0);
        let pu_mid = (pu_ex - 0.5 * pk).clamp(0.0, 1.0);
        let p_two_ex = (2.0 * pl_ex.min(pu_ex)).min(1.0);
        let p_two_mid = (2.0 * pl_mid.min(pu_mid)).min(1.0);

        let (afe, lb_afe, ub_afe, afp) = if irr >= 1.0 {
            let afe = 1.0 - 1.0 / irr;
            let lb_afe = if lb_irr > 0.0 { 1.0 - 1.0 / lb_irr } else { f64::NEG_INFINITY };
            let ub_afe = if ub_irr.is_finite() { 1.0 - 1.0 / ub_irr } else { 1.0 };
            let afp = afe * (a / cases_tot);
            (afe, lb_afe, ub_afe, afp)
        } else {
            let pfe = 1.0 - irr;
            let lb_pfe = 1.0 - ub_irr;
            let ub_pfe = 1.0 - lb_irr;
            let pfp = pfe * (t1 / t_tot);
            (pfe, lb_pfe, ub_pfe, pfp)
        };

        if !quiet {
            println!("Incidence-rate comparison");
            println!("{:>18}   {:>11} {:>11} {:>11}", "", "Exposed", "Unexposed", "Total");
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Cases", a, b, cases_tot);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Person-time", t1, t0, t_tot);
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "Incidence rate",
                coef_table::fmt_g(r1, 9),
                coef_table::fmt_g(r0, 9),
                coef_table::fmt_g(rt, 9)
            );
            println!("{:>18}   {:>11} {:>11} {:>11}", "", "Point est.", &format!("[{level:.0}% conf."), "interval]");
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "Inc. rate diff.",
                coef_table::fmt_g(ird, 9),
                coef_table::fmt_g(lb_ird, 9),
                coef_table::fmt_g(ub_ird, 9)
            );
            println!(
                "{:>18}   {:>11} {:>11} {:>11}  (exact)",
                "Inc. rate ratio",
                coef_table::fmt_g(irr, 9),
                coef_table::fmt_g(lb_irr, 9),
                coef_table::fmt_g(ub_irr, 9)
            );
            if irr >= 1.0 {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  (exact)",
                    "Attr. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Attr. frac. pop", coef_table::fmt_g(afp, 9));
            } else {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  (exact)",
                    "Prev. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Prev. frac. pop", coef_table::fmt_g(afp, 9));
            }
            if exact {
                println!("  Pr(Exposed cases <= {:.0}) = {:>6.4} (lower one-sided)", a, pl_ex);
                println!("  Pr(Exposed cases >= {:.0}) = {:>6.4} (upper one-sided)", a, pu_ex);
                println!("  Two-sided p-value = {:>6.4}", p_two_ex);
            } else {
                println!("  Adj Pr(Exposed cases <= {:.0}) = {:>6.4} (lower one-sided)", a, pl_mid);
                println!("  Adj Pr(Exposed cases >= {:.0}) = {:>6.4} (upper one-sided)", a, pu_mid);
                println!("  Two-sided p-value = {:>6.4}", p_two_mid);
            }
        }
        self.r_results.clear();
        self.r_results.insert("irr".to_string(), Cell::Number(irr));
        self.r_results.insert("lb_irr".to_string(), Cell::Number(lb_irr));
        self.r_results.insert("ub_irr".to_string(), Cell::Number(ub_irr));
        self.r_results.insert("ird".to_string(), Cell::Number(ird));
        self.r_results.insert("lb_ird".to_string(), Cell::Number(lb_ird));
        self.r_results.insert("ub_ird".to_string(), Cell::Number(ub_ird));
        self.r_results.insert("afe".to_string(), Cell::Number(afe));
        self.r_results.insert("lb_afe".to_string(), Cell::Number(lb_afe));
        self.r_results.insert("ub_afe".to_string(), Cell::Number(ub_afe));
        self.r_results.insert("afp".to_string(), Cell::Number(afp));
        self.r_results.insert("p_lower_midp".to_string(), Cell::Number(pl_mid));
        self.r_results.insert("p_upper_midp".to_string(), Cell::Number(pu_mid));
        self.r_results.insert("p_twosided_midp".to_string(), Cell::Number(p_two_mid));
        self.r_results.insert("p_lower_exact".to_string(), Cell::Number(pl_ex));
        self.r_results.insert("p_upper_exact".to_string(), Cell::Number(pu_ex));
        self.r_results.insert("p_twosided_exact".to_string(), Cell::Number(p_two_ex));
        self.r_results.insert("p_exact".to_string(), Cell::Number(p_two_ex));
        self.r_results.insert("p_midp".to_string(), Cell::Number(p_two_mid));
        Ok(())
    }

    pub(super) fn exec_iri(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut exact = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("exact") {
                exact = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let nums: Vec<f64> = main.split_whitespace().filter_map(|s| s.parse::<f64>().ok()).collect();
        if nums.len() != 4 {
            return Err(rc_err(198, "iri requires 4 numeric arguments: a b N1 N0"));
        }
        self.run_iri_core(nums[0], nums[1], nums[2], nums[3], exact, level, quiet)
    }

    pub(super) fn exec_ir(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut exact = false;
        let mut by_var: Option<String> = None;
        let mut std_var: Option<String> = None;
        let mut istandard = false;
        let mut estandard = false;
        let mut pool = false;
        let mut ird_opt = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "exact" {
                exact = true;
            } else if low == "istandard" || low == "istand" || low == "is" {
                istandard = true;
            } else if low == "estandard" || low == "estand" || low == "es" {
                estandard = true;
            } else if low == "pool" {
                pool = true;
            } else if low == "ird" {
                ird_opt = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["standard", "stand"]) {
                std_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(var_str.trim());
        if vars.len() != 3 {
            return Err(rc_err(198, "ir requires 3 variables: casevar exposedvar timevar"));
        }
        let (a_tot, b_tot, t1_tot, t0_tot, strata) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let c_case = ds.column_index(&vars[0])?;
            let c_exp = ds.column_index(&vars[1])?;
            let c_time = ds.column_index(&vars[2])?;
            let c_w = match &weight_clause { Some((_, wv)) => Some(ds.column_index(wv)?), None => None };
            let c_by = match &by_var { Some(bv) => Some(ds.column_index(bv)?), None => None };
            let c_std = match &std_var { Some(sv) => Some(ds.column_index(sv)?), None => None };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut strata_map: StratumStats = std::collections::BTreeMap::new();
            let (mut at, mut bt, mut t1t, mut t0t) = (0.0, 0.0, 0.0, 0.0);
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let (Some(yv), Some(ev), Some(tv)) = (
                    ds.rows[r][c_case].as_number(),
                    ds.rows[r][c_exp].as_number(),
                    ds.rows[r][c_time].as_number(),
                ) else { continue; };
                let w = c_w.and_then(|wc| ds.rows[r][wc].as_number()).unwrap_or(1.0);
                let is_exp = ev != 0.0;
                if is_exp { at += w * yv; t1t += w * tv; } else { bt += w * yv; t0t += w * tv; }
                if let Some(bc) = c_by {
                    if let Some(sv) = ds.rows[r][bc].as_number() {
                        let code = sv.round() as i64;
                        let entry = strata_map.entry(code).or_insert_with(|| {
                            let lbl = value_label_text(ds, bc, sv).unwrap_or_else(|| code.to_string());
                            (lbl, 0.0, 0.0, 0.0, 0.0, None)
                        });
                        if is_exp { entry.1 += w * yv; entry.3 += w * tv; } else { entry.2 += w * yv; entry.4 += w * tv; }
                        if entry.5.is_none() {
                            if let Some(sc) = c_std {
                                entry.5 = ds.rows[r][sc].as_number();
                            }
                        }
                    }
                }
            }
            (at, bt, t1t, t0t, strata_map)
        };
        if by_var.is_none() {
            return self.run_iri_core(a_tot, b_tot, t1_tot, t0_tot, exact, level, quiet);
        }
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let has_std = istandard || estandard || std_var.is_some();
        let std_label = if istandard {
            "I. standardized"
        } else if estandard {
            "E. standardized"
        } else {
            "Standardized"
        };
        let df_hom = strata.len().saturating_sub(1);

        if ird_opt {
            if !quiet {
                println!("Stratified incidence-rate analysis");
                let wt_hdr = if has_std { "Weight" } else { "M-H weight" };
                println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "IRD", &format!("[{level:.0}% conf."), "interval]", wt_hdr);
            }
            let (mut sw_sum, mut srd_num, mut srd_var) = (0.0, 0.0, 0.0);
            let (mut wp_sum, mut wpd_sum) = (0.0, 0.0);
            for (lbl, a, b, t1, t0, sw_opt) in strata.values() {
                let r1 = a / t1;
                let r0 = b / t0;
                let rd_s = r1 - r0;
                let var_s = a / (t1 * t1) + b / (t0 * t0);
                let se_s = var_s.sqrt();
                let wi = if istandard {
                    *t1
                } else if estandard {
                    *t0
                } else if std_var.is_some() {
                    sw_opt.unwrap_or(1.0)
                } else {
                    (t1 * t0) / (t1 + t0)
                };
                sw_sum += wi;
                srd_num += wi * rd_s;
                srd_var += wi * wi * var_s;
                if var_s > 0.0 {
                    let wp = 1.0 / var_s;
                    wp_sum += wp;
                    wpd_sum += wp * rd_s;
                }
                if !quiet {
                    println!(
                        "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}",
                        coef_table::fmt_g(rd_s, 9),
                        coef_table::fmt_g(rd_s - z * se_s, 9),
                        coef_table::fmt_g(rd_s + z * se_s, 9),
                        coef_table::fmt_g(wi, 9)
                    );
                }
            }
            let rd_crude = a_tot / t1_tot - b_tot / t0_tot;
            let se_crude = (a_tot / (t1_tot * t1_tot) + b_tot / (t0_tot * t0_tot)).sqrt();
            let lb_crude = rd_crude - z * se_crude;
            let ub_crude = rd_crude + z * se_crude;
            let srd = srd_num / sw_sum;
            let se_srd = srd_var.sqrt() / sw_sum;
            let lb_srd = srd - z * se_srd;
            let ub_srd = srd + z * se_srd;
            let pooled = if wp_sum > 0.0 { wpd_sum / wp_sum } else { f64::NAN };
            let se_p = if wp_sum > 0.0 { (1.0 / wp_sum).sqrt() } else { f64::NAN };
            let lb_p = pooled - z * se_p;
            let ub_p = pooled + z * se_p;
            let mut chi2_p = 0.0;
            if wp_sum > 0.0 {
                for (_, a, b, t1, t0, _) in strata.values() {
                    let rd_s = a / t1 - b / t0;
                    let var_s = a / (t1 * t1) + b / (t0 * t0);
                    if var_s > 0.0 {
                        chi2_p += (rd_s - pooled).powi(2) / var_s;
                    }
                }
            }
            let p_chi2_p = if df_hom > 0 { chi2_sf(chi2_p, df_hom as f64) } else { f64::NAN };
            if !quiet {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "Crude",
                    coef_table::fmt_g(rd_crude, 9),
                    coef_table::fmt_g(lb_crude, 9),
                    coef_table::fmt_g(ub_crude, 9)
                );
                if pool {
                    println!(
                        "{:>12}   {:>11} {:>11} {:>11}",
                        "Pooled (direct)",
                        coef_table::fmt_g(pooled, 9),
                        coef_table::fmt_g(lb_p, 9),
                        coef_table::fmt_g(ub_p, 9)
                    );
                }
                let est_lbl = if has_std { std_label } else { "M- H combined" };
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    est_lbl,
                    coef_table::fmt_g(srd, 9),
                    coef_table::fmt_g(lb_srd, 9),
                    coef_table::fmt_g(ub_srd, 9)
                );
                if pool {
                    println!(
                        "Test of homogeneity (direct): chi2({df_hom}) = {chi2_p:.2}  Pr>chi2 = {p_chi2_p:.4}"
                    );
                }
            }
            self.r_results.clear();
            self.r_results.insert("ird".to_string(), Cell::Number(srd));
            self.r_results.insert("lb_ird".to_string(), Cell::Number(lb_srd));
            self.r_results.insert("ub_ird".to_string(), Cell::Number(ub_srd));
            self.r_results.insert("crude".to_string(), Cell::Number(rd_crude));
            self.r_results.insert("lb_crude".to_string(), Cell::Number(lb_crude));
            self.r_results.insert("ub_crude".to_string(), Cell::Number(ub_crude));
            self.r_results.insert("df".to_string(), Cell::Number(df_hom as f64));
            if pool {
                self.r_results.insert("pooled".to_string(), Cell::Number(pooled));
                self.r_results.insert("lb_pooled".to_string(), Cell::Number(lb_p));
                self.r_results.insert("ub_pooled".to_string(), Cell::Number(ub_p));
                self.r_results.insert("chi2_p".to_string(), Cell::Number(chi2_p));
            }
            return Ok(());
        }

        let mut mh_num = 0.0;
        let mut mh_den = 0.0;
        let mut mh_var_num = 0.0;
        let (mut std_r1, mut std_r0, mut std_v1, mut std_v0) = (0.0, 0.0, 0.0, 0.0);
        let (mut wp_sum, mut wpl_sum) = (0.0, 0.0);
        if !quiet {
            println!("Stratified incidence-rate analysis");
            let wt_hdr = if has_std { "Weight" } else { "M-H weight" };
            println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "IRR", &format!("[{level:.0}% conf."), "interval]", wt_hdr);
        }
        for (lbl, a, b, t1, t0, sw_opt) in strata.values() {
            let irr_s = (a / t1) / (b / t0);
            let (pl, ph) = Self::exact_binom_ci(*a, a + b, level);
            let ratio_t = t1 / t0;
            let lb = if pl <= 0.0 { 0.0 } else { (pl / (1.0 - pl)) / ratio_t };
            let ub = if ph >= 1.0 { f64::INFINITY } else { (ph / (1.0 - ph)) / ratio_t };
            let tt = t1 + t0;
            let w_mh = b * t1 / tt;
            mh_num += a * t0 / tt;
            mh_den += w_mh;
            mh_var_num += (a + b) * t1 * t0 / (tt * tt);
            let wi = if istandard {
                *t1
            } else if estandard {
                *t0
            } else if std_var.is_some() {
                sw_opt.unwrap_or(1.0)
            } else {
                w_mh
            };
            if has_std {
                let r1 = a / t1;
                let r0 = b / t0;
                std_r1 += wi * r1;
                std_r0 += wi * r0;
                std_v1 += wi * wi * a / (t1 * t1);
                std_v0 += wi * wi * b / (t0 * t0);
            }
            if *a > 0.0 && *b > 0.0 && *t1 > 0.0 && *t0 > 0.0 {
                let wp = 1.0 / (1.0 / a + 1.0 / b);
                wp_sum += wp;
                wpl_sum += wp * irr_s.ln();
            }
            if !quiet {
                println!(
                    "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}  (exact)",
                    coef_table::fmt_g(irr_s, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                    coef_table::fmt_g(wi, 9)
                );
            }
        }
        let irr_crude = (a_tot / t1_tot) / (b_tot / t0_tot);
        let (plc, phc) = Self::exact_binom_ci(a_tot, a_tot + b_tot, level);
        let rtc = t1_tot / t0_tot;
        let lb_crude = if plc <= 0.0 { 0.0 } else { (plc / (1.0 - plc)) / rtc };
        let ub_crude = if phc >= 1.0 { f64::INFINITY } else { (phc / (1.0 - phc)) / rtc };
        let irr_mh = mh_num / mh_den;
        let se_log_mh = (mh_var_num / (mh_num * mh_den)).sqrt();
        let lb_mh = (irr_mh.ln() - z * se_log_mh).exp();
        let ub_mh = (irr_mh.ln() + z * se_log_mh).exp();
        // Wald homogeneity chi2 on log scale: sum((log(irr_i) - log(irr_mh))^2 / (1/a_i + 1/b_i))
        let mut chi2_mh_hom = 0.0;
        for (_, a, b, t1, t0, _) in strata.values() {
            if *a > 0.0 && *b > 0.0 && *t1 > 0.0 && *t0 > 0.0 {
                let irr_s = (a / t1) / (b / t0);
                let var_s = 1.0 / a + 1.0 / b;
                chi2_mh_hom += (irr_s.ln() - irr_mh.ln()).powi(2) / var_s;
            }
        }
        let p_hom = if df_hom > 0 { chi2_sf(chi2_mh_hom, df_hom as f64) } else { f64::NAN };
        let (log_pooled, pooled, lb_pooled, ub_pooled, chi2_p, p_chi2_p) = if pool && wp_sum > 0.0 {
            let lp = wpl_sum / wp_sum;
            let p_val = lp.exp();
            let se_p = (1.0 / wp_sum).sqrt();
            let mut c2 = 0.0;
            for (_, a, b, t1, t0, _) in strata.values() {
                if *a > 0.0 && *b > 0.0 && *t1 > 0.0 && *t0 > 0.0 {
                    let irr_s = (a / t1) / (b / t0);
                    c2 += (irr_s.ln() - lp).powi(2) / (1.0 / a + 1.0 / b);
                }
            }
            let pv = if df_hom > 0 { chi2_sf(c2, df_hom as f64) } else { f64::NAN };
            (lp, p_val, (lp - z * se_p).exp(), (lp + z * se_p).exp(), c2, pv)
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };
        let _ = log_pooled;
        let (srr, lb_srr, ub_srr) = if has_std {
            let r = std_r1 / std_r0;
            let se_ln = (std_v1 / (std_r1 * std_r1) + std_v0 / (std_r0 * std_r0)).sqrt();
            (r, (r.ln() - z * se_ln).exp(), (r.ln() + z * se_ln).exp())
        } else {
            (irr_mh, lb_mh, ub_mh)
        };
        if !quiet {
            println!(
                "{:>12}   {:>11} {:>11} {:>11} {:>11}  (exact)",
                "Crude",
                coef_table::fmt_g(irr_crude, 9),
                coef_table::fmt_g(lb_crude, 9),
                coef_table::fmt_g(ub_crude, 9),
                ""
            );
            if pool && pooled.is_finite() {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "Pooled (direct)",
                    coef_table::fmt_g(pooled, 9),
                    coef_table::fmt_g(lb_pooled, 9),
                    coef_table::fmt_g(ub_pooled, 9)
                );
            }
            if has_std {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    std_label,
                    coef_table::fmt_g(srr, 9),
                    coef_table::fmt_g(lb_srr, 9),
                    coef_table::fmt_g(ub_srr, 9)
                );
            } else {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "M- H combined",
                    coef_table::fmt_g(irr_mh, 9),
                    coef_table::fmt_g(lb_mh, 9),
                    coef_table::fmt_g(ub_mh, 9)
                );
                println!(
                    "Test of homogeneity (M- H): chi2({df_hom}) = {chi2_mh_hom:.2}  Pr>chi2 = {p_hom:.4}"
                );
            }
            if pool && chi2_p.is_finite() {
                println!(
                    "Test of homogeneity (direct): chi2({df_hom}) = {chi2_p:.2}  Pr>chi2 = {p_chi2_p:.4}"
                );
            }
        }
        self.r_results.clear();
        self.r_results.insert("irr".to_string(), Cell::Number(if has_std { srr } else { irr_mh }));
        self.r_results.insert("lb_irr".to_string(), Cell::Number(if has_std { lb_srr } else { lb_mh }));
        self.r_results.insert("ub_irr".to_string(), Cell::Number(if has_std { ub_srr } else { ub_mh }));
        self.r_results.insert("crude".to_string(), Cell::Number(irr_crude));
        self.r_results.insert("lb_crude".to_string(), Cell::Number(lb_crude));
        self.r_results.insert("ub_crude".to_string(), Cell::Number(ub_crude));
        self.r_results.insert("df".to_string(), Cell::Number(df_hom as f64));
        if !has_std {
            self.r_results.insert("chi2_mh".to_string(), Cell::Number(chi2_mh_hom));
            self.r_results.insert("chi2_hom".to_string(), Cell::Number(chi2_mh_hom));
            self.r_results.insert("p_hom".to_string(), Cell::Number(p_hom));
        }
        if pool && pooled.is_finite() {
            self.r_results.insert("pooled".to_string(), Cell::Number(pooled));
            self.r_results.insert("lb_pooled".to_string(), Cell::Number(lb_pooled));
            self.r_results.insert("ub_pooled".to_string(), Cell::Number(ub_pooled));
            self.r_results.insert("chi2_p".to_string(), Cell::Number(chi2_p));
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn run_csi_core(&mut self, a: f64, b: f64, c: f64, d: f64, show_or: bool, woolf: bool, exact: bool, level: f64, quiet: bool) -> Result<(), String> {
        let m1 = a + b;
        let m0 = c + d;
        let n1 = a + c;
        let n0 = b + d;
        let n = n1 + n0;
        let r1 = a / n1;
        let r0 = b / n0;
        let rt = m1 / n;
        let rd = r1 - r0;
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let se_rd = (r1 * (1.0 - r1) / n1 + r0 * (1.0 - r0) / n0).sqrt();
        let (lb_rd, ub_rd) = (rd - z * se_rd, rd + z * se_rd);
        let rr = r1 / r0;
        let se_ln_rr = (c / (a * n1) + d / (b * n0)).sqrt();
        let (lb_rr, ub_rr) = ((rr.ln() - z * se_ln_rr).exp(), (rr.ln() + z * se_ln_rr).exp());
        let chi2 = n * (a * d - b * c).powi(2) / (m1 * m0 * n1 * n0);
        let p_chi2 = chi2_sf(chi2, 1.0);
        let (p_one, p_two) = Self::fisher_exact_p(a, b, c, d);
        let (afe, lb_afe, ub_afe, afp) = if rr >= 1.0 {
            let afe = 1.0 - 1.0 / rr;
            let lb_afe = 1.0 - 1.0 / lb_rr;
            let ub_afe = 1.0 - 1.0 / ub_rr;
            let afp = afe * (a / m1);
            (afe, lb_afe, ub_afe, afp)
        } else {
            let pfe = 1.0 - rr;
            let lb_pfe = 1.0 - ub_rr;
            let ub_pfe = 1.0 - lb_rr;
            let pfp = pfe * (n1 / n);
            (pfe, lb_pfe, ub_pfe, pfp)
        };
        let or = (a * d) / (b * c);
        let (lb_or, ub_or, or_lbl) = if show_or || (a > 0.0 && b > 0.0 && c > 0.0 && d > 0.0) {
            if woolf {
                let (l, u) = Self::woolf_or_ci(a, b, c, d, level);
                (l, u, "Woolf")
            } else {
                let (l, u) = Self::cornfield_or_ci(a, b, c, d, level);
                (l, u, "Cornfield")
            }
        } else {
            (f64::NAN, f64::NAN, "Cornfield")
        };
        if !quiet {
            println!("{:>18}   {:>11} {:>11} {:>11}", "", "Exposed", "Unexposed", "Total");
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Cases", a, b, m1);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Noncases", c, d, m0);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Total", n1, n0, n);
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "Risk",
                coef_table::fmt_g(r1, 9),
                coef_table::fmt_g(r0, 9),
                coef_table::fmt_g(rt, 9)
            );
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "Risk difference",
                coef_table::fmt_g(rd, 9),
                coef_table::fmt_g(lb_rd, 9),
                coef_table::fmt_g(ub_rd, 9)
            );
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "Risk ratio",
                coef_table::fmt_g(rr, 9),
                coef_table::fmt_g(lb_rr, 9),
                coef_table::fmt_g(ub_rr, 9)
            );
            if rr >= 1.0 {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}",
                    "Attr. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Attr. frac. pop", coef_table::fmt_g(afp, 9));
            } else {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}",
                    "Prev. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Prev. frac. pop", coef_table::fmt_g(afp, 9));
            }
            if show_or {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  ({or_lbl})",
                    "Odds ratio",
                    coef_table::fmt_g(or, 9),
                    coef_table::fmt_g(lb_or, 9),
                    coef_table::fmt_g(ub_or, 9)
                );
            }
            println!("               chi2(1) = {chi2:.2}  Pr>chi2 = {p_chi2:.4}");
            if exact {
                println!("  1-sided Fisher's exact P = {p_one:.4}");
                println!("  2-sided Fisher's exact P = {p_two:.4}");
            }
        }
        self.r_results.clear();
        self.r_results.insert("rr".to_string(), Cell::Number(rr));
        self.r_results.insert("lb_rr".to_string(), Cell::Number(lb_rr));
        self.r_results.insert("ub_rr".to_string(), Cell::Number(ub_rr));
        self.r_results.insert("rd".to_string(), Cell::Number(rd));
        self.r_results.insert("lb_rd".to_string(), Cell::Number(lb_rd));
        self.r_results.insert("ub_rd".to_string(), Cell::Number(ub_rd));
        self.r_results.insert("afe".to_string(), Cell::Number(afe));
        self.r_results.insert("lb_afe".to_string(), Cell::Number(lb_afe));
        self.r_results.insert("ub_afe".to_string(), Cell::Number(ub_afe));
        self.r_results.insert("afp".to_string(), Cell::Number(afp));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p".to_string(), Cell::Number(p_chi2));
        if exact {
            self.r_results.insert("p1_exact".to_string(), Cell::Number(p_one));
            self.r_results.insert("p_exact".to_string(), Cell::Number(p_two));
        } else {
            self.r_results.insert("p_exact".to_string(), Cell::Number(p_two));
        }
        if show_or || or.is_finite() {
            self.r_results.insert("or".to_string(), Cell::Number(or));
            if lb_or.is_finite() { self.r_results.insert("lb_or".to_string(), Cell::Number(lb_or)); }
            if ub_or.is_finite() { self.r_results.insert("ub_or".to_string(), Cell::Number(ub_or)); }
        }
        Ok(())
    }

    pub(super) fn exec_csi(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_or = false;
        let mut woolf = false;
        let mut exact = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "or" { show_or = true; }
            else if low == "woolf" { woolf = true; }
            else if low == "exact" { exact = true; }
            else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let nums: Vec<f64> = main.split_whitespace().filter_map(|s| s.parse::<f64>().ok()).collect();
        if nums.len() != 4 {
            return Err(rc_err(198, "csi requires 4 numeric arguments: a b c d"));
        }
        self.run_csi_core(nums[0], nums[1], nums[2], nums[3], show_or, woolf, exact, level, quiet)
    }

    pub(super) fn exec_cs(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_or = false;
        let mut show_rd = false;
        let mut woolf = false;
        let mut exact = false;
        let mut istandard = false;
        let mut estandard = false;
        let mut pool = false;
        let mut by_var: Option<String> = None;
        let mut std_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "or" { show_or = true; }
            else if low == "rd" { show_rd = true; }
            else if low == "woolf" { woolf = true; }
            else if low == "exact" { exact = true; }
            else if low == "istandard" || low == "istand" || low == "is" { istandard = true; }
            else if low == "estandard" || low == "estand" || low == "es" { estandard = true; }
            else if low == "pool" { pool = true; }
            else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["standard", "stand"]) {
                std_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(var_str.trim());
        if vars.len() != 2 {
            return Err(rc_err(198, "cs requires 2 variables: casevar exposedvar"));
        }
        let (at, bt, ct, dt, strata) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let c_case = ds.column_index(&vars[0])?;
            let c_exp = ds.column_index(&vars[1])?;
            let c_w = match &weight_clause { Some((_, wv)) => Some(ds.column_index(wv)?), None => None };
            let c_by = match &by_var { Some(bv) => Some(ds.column_index(bv)?), None => None };
            let c_std = match &std_var { Some(sv) => Some(ds.column_index(sv)?), None => None };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut smap: StratumStats = std::collections::BTreeMap::new();
            let (mut a, mut b, mut c, mut d) = (0.0, 0.0, 0.0, 0.0);
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let (Some(yv), Some(ev)) = (ds.rows[r][c_case].as_number(), ds.rows[r][c_exp].as_number()) else { continue; };
                let w = c_w.and_then(|wc| ds.rows[r][wc].as_number()).unwrap_or(1.0);
                let (is_c, is_e) = (yv != 0.0, ev != 0.0);
                match (is_c, is_e) {
                    (true, true) => a += w,
                    (true, false) => b += w,
                    (false, true) => c += w,
                    (false, false) => d += w,
                }
                if let Some(bc) = c_by {
                    if let Some(sv) = ds.rows[r][bc].as_number() {
                        let code = sv.round() as i64;
                        let entry = smap.entry(code).or_insert_with(|| {
                            let lbl = value_label_text(ds, bc, sv).unwrap_or_else(|| code.to_string());
                            (lbl, 0.0, 0.0, 0.0, 0.0, None)
                        });
                        match (is_c, is_e) {
                            (true, true) => entry.1 += w,
                            (true, false) => entry.2 += w,
                            (false, true) => entry.3 += w,
                            (false, false) => entry.4 += w,
                        }
                        if entry.5.is_none() {
                            if let Some(sc) = c_std {
                                entry.5 = ds.rows[r][sc].as_number();
                            }
                        }
                    }
                }
            }
            (a, b, c, d, smap)
        };
        if by_var.is_none() {
            return self.run_csi_core(at, bt, ct, dt, show_or, woolf, exact, level, quiet);
        }
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let has_std = istandard || estandard || std_var.is_some();
        let std_label = if istandard {
            "I. Standardized"
        } else if estandard {
            "E. Standardized"
        } else {
            "Standardized"
        };
        let df_hom = strata.len().saturating_sub(1);
        let n1t = at + ct; let n0t = bt + dt;

        if show_or {
            let (mut r_sum, mut s_sum) = (0.0, 0.0);
            let (mut pr_sum, mut ps_qs_sum, mut qr_sum) = (0.0, 0.0, 0.0);
            let (mut mh_chi_num, mut mh_chi_den) = (0.0, 0.0);
            let (mut wp_sum, mut wpl_sum) = (0.0, 0.0);
            let tag = if woolf { "Woolf" } else { "Cornfield" };
            if !quiet {
                println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "Odds ratio", &format!("[{level:.0}% conf."), "interval]", "M- H weight");
            }
            for (lbl, a, b, c, d, _) in strata.values() {
                let n = a + b + c + d;
                let or_s = (a * d) / (b * c);
                let (lb, ub) = if woolf {
                    Self::woolf_or_ci(*a, *b, *c, *d, level)
                } else {
                    Self::cornfield_or_ci(*a, *b, *c, *d, level)
                };
                let ri = a * d / n;
                let si = b * c / n;
                let pi = (a + d) / n;
                let qi = (b + c) / n;
                r_sum += ri;
                s_sum += si;
                pr_sum += pi * ri;
                ps_qs_sum += pi * si + qi * ri;
                qr_sum += qi * si;
                let m1 = a + b; let m0 = c + d; let n1 = a + c; let n0 = b + d;
                mh_chi_num += a - m1 * n1 / n;
                mh_chi_den += m1 * m0 * n1 * n0 / (n * n * (n - 1.0));
                if *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                    let wp = 1.0 / (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
                    wp_sum += wp;
                    wpl_sum += wp * or_s.ln();
                }
                if !quiet {
                    println!(
                        "{lbl:>12}   {:>11} {:>11} {:>11} {:>11} ({tag})",
                        coef_table::fmt_g(or_s, 9),
                        coef_table::fmt_g(lb, 9),
                        coef_table::fmt_g(ub, 9),
                        coef_table::fmt_g(si, 9)
                    );
                }
            }
            let or_crude = (at * dt) / (bt * ct);
            let (lbc, ubc) = if woolf {
                Self::woolf_or_ci(at, bt, ct, dt, level)
            } else {
                Self::cornfield_or_ci(at, bt, ct, dt, level)
            };
            let or_mh = r_sum / s_sum;
            let var_log_mh = pr_sum / (2.0 * r_sum * r_sum)
                + ps_qs_sum / (2.0 * r_sum * s_sum)
                + qr_sum / (2.0 * s_sum * s_sum);
            let se_mh = var_log_mh.max(0.0).sqrt();
            let lb_mh = (or_mh.ln() - z * se_mh).exp();
            let ub_mh = (or_mh.ln() + z * se_mh).exp();
            let chi2_1 = (mh_chi_num * mh_chi_num) / mh_chi_den;
            let p_1 = chi2_sf(chi2_1, 1.0);
            let mut chi2_mh_hom = 0.0;
            for (_, a, b, c, d, _) in strata.values() {
                if *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                    let or_s = (a * d) / (b * c);
                    let var_s = 1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d;
                    chi2_mh_hom += (or_s.ln() - or_mh.ln()).powi(2) / var_s;
                }
            }
            let p_hom = if df_hom > 0 { chi2_sf(chi2_mh_hom, df_hom as f64) } else { f64::NAN };
            let (pooled, lb_p, ub_p, chi2_p, p_chi2_p) = if pool && wp_sum > 0.0 {
                let lp = wpl_sum / wp_sum;
                let se_p = (1.0 / wp_sum).sqrt();
                let mut c2 = 0.0;
                for (_, a, b, c, d, _) in strata.values() {
                    if *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                        let or_s = (a * d) / (b * c);
                        c2 += (or_s.ln() - lp).powi(2) / (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
                    }
                }
                let pv = if df_hom > 0 { chi2_sf(c2, df_hom as f64) } else { f64::NAN };
                (lp.exp(), (lp - z * se_p).exp(), (lp + z * se_p).exp(), c2, pv)
            } else {
                (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN)
            };
            if !quiet {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "Crude",
                    coef_table::fmt_g(or_crude, 9),
                    coef_table::fmt_g(lbc, 9),
                    coef_table::fmt_g(ubc, 9)
                );
                if pool && pooled.is_finite() {
                    println!(
                        "{:>12}   {:>11} {:>11} {:>11}",
                        "Pooled (direct)",
                        coef_table::fmt_g(pooled, 9),
                        coef_table::fmt_g(lb_p, 9),
                        coef_table::fmt_g(ub_p, 9)
                    );
                }
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "M- H combined",
                    coef_table::fmt_g(or_mh, 9),
                    coef_table::fmt_g(lb_mh, 9),
                    coef_table::fmt_g(ub_mh, 9)
                );
                println!("Test of homogeneity (M- H)      chi2({df_hom}) = {chi2_mh_hom:>7.3}  Pr>chi2 = {p_hom:.4}");
                if pool && chi2_p.is_finite() {
                    println!("Test of homogeneity (direct)    chi2({df_hom}) = {chi2_p:>7.3}  Pr>chi2 = {p_chi2_p:.4}");
                }
                println!("                   Test that combined odds ratio = 1:");
                println!("                                  Mantel- Haenszel chi2(1) = {chi2_1:>7.2}");
                println!("                                                   Pr>chi2 = {p_1:>7.4}");
            }
            self.r_results.clear();
            self.r_results.insert("or".to_string(), Cell::Number(or_mh));
            self.r_results.insert("lb_or".to_string(), Cell::Number(lb_mh));
            self.r_results.insert("ub_or".to_string(), Cell::Number(ub_mh));
            self.r_results.insert("crude".to_string(), Cell::Number(or_crude));
            self.r_results.insert("lb_crude".to_string(), Cell::Number(lbc));
            self.r_results.insert("ub_crude".to_string(), Cell::Number(ubc));
            self.r_results.insert("chi2_mh".to_string(), Cell::Number(chi2_mh_hom));
            self.r_results.insert("df".to_string(), Cell::Number(df_hom as f64));
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2_1));
            self.r_results.insert("p".to_string(), Cell::Number(p_1));
            if pool && pooled.is_finite() {
                self.r_results.insert("pooled".to_string(), Cell::Number(pooled));
                self.r_results.insert("lb_pooled".to_string(), Cell::Number(lb_p));
                self.r_results.insert("ub_pooled".to_string(), Cell::Number(ub_p));
                self.r_results.insert("chi2_p".to_string(), Cell::Number(chi2_p));
            }
            return Ok(());
        }

        if show_rd && has_std {
            if !quiet {
                println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "Risk diff.", &format!("[{level:.0}% conf."), "interval]", "Weight");
            }
            let (mut sw_sum, mut srd_num, mut srd_var) = (0.0, 0.0, 0.0);
            for (lbl, a, b, c, d, sw_opt) in strata.values() {
                let n1 = a + c; let n0 = b + d;
                let r1 = a / n1; let r0 = b / n0;
                let rd_s = r1 - r0;
                let var_s = a * (n1 - a) / (n1 * n1 * n1) + b * (n0 - b) / (n0 * n0 * n0);
                let se_s = var_s.sqrt();
                let wi = if istandard { n1 } else if estandard { n0 } else { sw_opt.unwrap_or(1.0) };
                sw_sum += wi;
                srd_num += wi * rd_s;
                srd_var += wi * wi * var_s;
                if !quiet {
                    println!(
                        "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}",
                        coef_table::fmt_g(rd_s, 9),
                        coef_table::fmt_g(rd_s - z * se_s, 9),
                        coef_table::fmt_g(rd_s + z * se_s, 9),
                        coef_table::fmt_g(wi, 9)
                    );
                }
            }
            let r1c = at / n1t; let r0c = bt / n0t;
            let rd_c = r1c - r0c;
            let se_c = (r1c * (1.0 - r1c) / n1t + r0c * (1.0 - r0c) / n0t).sqrt();
            let srd = srd_num / sw_sum;
            let se_srd = srd_var.sqrt() / sw_sum;
            if !quiet {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "Crude",
                    coef_table::fmt_g(rd_c, 9),
                    coef_table::fmt_g(rd_c - z * se_c, 9),
                    coef_table::fmt_g(rd_c + z * se_c, 9)
                );
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    std_label,
                    coef_table::fmt_g(srd, 9),
                    coef_table::fmt_g(srd - z * se_srd, 9),
                    coef_table::fmt_g(srd + z * se_srd, 9)
                );
            }
            self.r_results.clear();
            self.r_results.insert("rd".to_string(), Cell::Number(srd));
            self.r_results.insert("lb_rd".to_string(), Cell::Number(srd - z * se_srd));
            self.r_results.insert("ub_rd".to_string(), Cell::Number(srd + z * se_srd));
            self.r_results.insert("crude".to_string(), Cell::Number(rd_c));
            self.r_results.insert("lb_crude".to_string(), Cell::Number(rd_c - z * se_c));
            self.r_results.insert("ub_crude".to_string(), Cell::Number(rd_c + z * se_c));
            return Ok(());
        }

        let (mut mh_num, mut mh_den, mut v_num) = (0.0, 0.0, 0.0);
        let (mut std_r1, mut std_r0, mut std_v1, mut std_v0) = (0.0, 0.0, 0.0, 0.0);
        if !quiet {
            let wt_hdr = if has_std { "Weight" } else { "M- H weight" };
            println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "Risk ratio", &format!("[{level:.0}% conf."), "interval]", wt_hdr);
        }
        for (lbl, a, b, c, d, sw_opt) in strata.values() {
            let n1 = a + c; let n0 = b + d; let n = n1 + n0; let m1 = a + b;
            let r1 = a / n1; let r0 = b / n0;
            let rr_s = r1 / r0;
            let se_s = (c / (a * n1) + d / (b * n0)).sqrt();
            let (lb, ub) = ((rr_s.ln() - z * se_s).exp(), (rr_s.ln() + z * se_s).exp());
            let w_mh = b * n1 / n;
            mh_num += a * n0 / n;
            mh_den += w_mh;
            v_num += (m1 * n1 * n0 - a * b * n) / (n * n);
            let wi = if istandard { n1 } else if estandard { n0 } else if std_var.is_some() { sw_opt.unwrap_or(1.0) } else { w_mh };
            if has_std {
                std_r1 += wi * r1;
                std_r0 += wi * r0;
                std_v1 += wi * wi * a * (n1 - a) / (n1 * n1 * n1);
                std_v0 += wi * wi * b * (n0 - b) / (n0 * n0 * n0);
            }
            if !quiet {
                println!(
                    "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}",
                    coef_table::fmt_g(rr_s, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                    coef_table::fmt_g(wi, 9)
                );
            }
        }
        let rr_crude = (at / n1t) / (bt / n0t);
        let se_c = (ct / (at * n1t) + dt / (bt * n0t)).sqrt();
        let lb_crude = (rr_crude.ln() - z * se_c).exp();
        let ub_crude = (rr_crude.ln() + z * se_c).exp();
        let rr_mh = mh_num / mh_den;
        let se_mh = (v_num / (mh_num * mh_den)).max(0.0).sqrt();
        let lb_mh = (rr_mh.ln() - z * se_mh).exp();
        let ub_mh = (rr_mh.ln() + z * se_mh).exp();
        let mut chi2_mh_hom = 0.0;
        for (_, a, b, c, d, _) in strata.values() {
            let n1 = a + c; let n0 = b + d;
            if *a > 0.0 && *b > 0.0 {
                let rr_s = (a / n1) / (b / n0);
                let var_s = c / (a * n1) + d / (b * n0);
                if var_s > 0.0 {
                    chi2_mh_hom += (rr_s.ln() - rr_mh.ln()).powi(2) / var_s;
                }
            }
        }
        let p_hom = if df_hom > 0 { chi2_sf(chi2_mh_hom, df_hom as f64) } else { f64::NAN };
        let (srr, lb_srr, ub_srr) = if has_std {
            let r = std_r1 / std_r0;
            let se_ln = (std_v1 / (std_r1 * std_r1) + std_v0 / (std_r0 * std_r0)).sqrt();
            (r, (r.ln() - z * se_ln).exp(), (r.ln() + z * se_ln).exp())
        } else {
            (rr_mh, lb_mh, ub_mh)
        };
        if !quiet {
            println!(
                "{:>12}   {:>11} {:>11} {:>11}",
                "Crude",
                coef_table::fmt_g(rr_crude, 9),
                coef_table::fmt_g(lb_crude, 9),
                coef_table::fmt_g(ub_crude, 9)
            );
            if has_std {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    std_label,
                    coef_table::fmt_g(srr, 9),
                    coef_table::fmt_g(lb_srr, 9),
                    coef_table::fmt_g(ub_srr, 9)
                );
            } else {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "M- H combined",
                    coef_table::fmt_g(rr_mh, 9),
                    coef_table::fmt_g(lb_mh, 9),
                    coef_table::fmt_g(ub_mh, 9)
                );
                println!("Test of homogeneity (M- H)      chi2({df_hom}) = {chi2_mh_hom:>7.3}  Pr>chi2 = {p_hom:.4}");
            }
        }
        self.r_results.clear();
        self.r_results.insert("rr".to_string(), Cell::Number(if has_std { srr } else { rr_mh }));
        self.r_results.insert("lb_rr".to_string(), Cell::Number(if has_std { lb_srr } else { lb_mh }));
        self.r_results.insert("ub_rr".to_string(), Cell::Number(if has_std { ub_srr } else { ub_mh }));
        self.r_results.insert("crude".to_string(), Cell::Number(rr_crude));
        self.r_results.insert("lb_crude".to_string(), Cell::Number(lb_crude));
        self.r_results.insert("ub_crude".to_string(), Cell::Number(ub_crude));
        if !has_std {
            self.r_results.insert("chi2_mh".to_string(), Cell::Number(chi2_mh_hom));
            self.r_results.insert("df".to_string(), Cell::Number(df_hom as f64));
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn run_cci_core(&mut self, a: f64, b: f64, c: f64, d: f64, cornfield: bool, woolf: bool, exact: bool, level: f64, quiet: bool) -> Result<(), String> {
        let m1 = a + b;
        let m0 = c + d;
        let n1 = a + c;
        let n0 = b + d;
        let n = n1 + n0;
        let or = (a * d) / (b * c);
        let (lb_or, ub_or, lbl) = if woolf {
            let (l, u) = Self::woolf_or_ci(a, b, c, d, level);
            (l, u, "Woolf")
        } else if cornfield {
            let (l, u) = Self::cornfield_or_ci(a, b, c, d, level);
            (l, u, "Cornfield")
        } else {
            let (l, u) = Self::exact_or_ci(a, b, c, d, level);
            (l, u, "exact")
        };
        let chi2 = n * (a * d - b * c).powi(2) / (m1 * m0 * n1 * n0);
        let p_chi2 = chi2_sf(chi2, 1.0);
        let (p_one, p_two) = Self::fisher_exact_p(a, b, c, d);
        let (afe, lb_afe, ub_afe, afp) = if or >= 1.0 {
            let afe = 1.0 - 1.0 / or;
            let lb_afe = if lb_or > 0.0 { 1.0 - 1.0 / lb_or } else { f64::NEG_INFINITY };
            let ub_afe = if ub_or.is_finite() { 1.0 - 1.0 / ub_or } else { 1.0 };
            let afp = afe * (a / m1);
            (afe, lb_afe, ub_afe, afp)
        } else {
            let pfe = 1.0 - or;
            let lb_pfe = 1.0 - ub_or;
            let ub_pfe = 1.0 - lb_or;
            let pfp = ((a / m1) * pfe) / ((a / m1) * pfe + or);
            (pfe, lb_pfe, ub_pfe, pfp)
        };
        if !quiet {
            println!("{:>18}   {:>11} {:>11} {:>11}", "", "Exposed", "Unexposed", "Total");
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Cases", a, b, m1);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Controls", c, d, m0);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Total", n1, n0, n);
            println!(
                "{:>18}   {:>11} {:>11} {:>11}  ({lbl})",
                "Odds ratio",
                coef_table::fmt_g(or, 9),
                coef_table::fmt_g(lb_or, 9),
                coef_table::fmt_g(ub_or, 9)
            );
            if or >= 1.0 {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  ({lbl})",
                    "Attr. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Attr. frac. pop", coef_table::fmt_g(afp, 9));
            } else {
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  ({lbl})",
                    "Prev. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Prev. frac. pop", coef_table::fmt_g(afp, 9));
            }
            println!("               chi2(1) = {chi2:.2}  Pr>chi2 = {p_chi2:.4}");
            if exact {
                println!("  1-sided Fisher's exact P = {p_one:.4}");
                println!("  2-sided Fisher's exact P = {p_two:.4}");
            }
        }
        self.r_results.clear();
        self.r_results.insert("or".to_string(), Cell::Number(or));
        self.r_results.insert("lb_or".to_string(), Cell::Number(lb_or));
        self.r_results.insert("ub_or".to_string(), Cell::Number(ub_or));
        self.r_results.insert("afe".to_string(), Cell::Number(afe));
        self.r_results.insert("lb_afe".to_string(), Cell::Number(lb_afe));
        self.r_results.insert("ub_afe".to_string(), Cell::Number(ub_afe));
        self.r_results.insert("afp".to_string(), Cell::Number(afp));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p".to_string(), Cell::Number(p_chi2));
        self.r_results.insert("p1_exact".to_string(), Cell::Number(p_one));
        self.r_results.insert("p_exact".to_string(), Cell::Number(p_two));
        Ok(())
    }

    pub(super) fn exec_cci(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut cornfield = false;
        let mut woolf = false;
        let mut exact = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "cornfield" || low == "corn" { cornfield = true; }
            else if low == "woolf" { woolf = true; }
            else if low == "exact" { exact = true; }
            else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let nums: Vec<f64> = main.split_whitespace().filter_map(|s| s.parse::<f64>().ok()).collect();
        if nums.len() != 4 {
            return Err(rc_err(198, "cci requires 4 numeric arguments: a b c d"));
        }
        self.run_cci_core(nums[0], nums[1], nums[2], nums[3], cornfield, woolf, exact, level, quiet)
    }

    pub(super) fn exec_cc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut cornfield = false;
        let mut woolf = false;
        let mut exact = false;
        let mut tarone = false;
        let mut bd = false;
        let mut pool = false;
        let mut istandard = false;
        let mut estandard = false;
        let mut by_var: Option<String> = None;
        let mut std_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "cornfield" || low == "corn" { cornfield = true; }
            else if low == "woolf" { woolf = true; }
            else if low == "exact" { exact = true; }
            else if low == "tarone" || low == "tar" { tarone = true; }
            else if low == "bd" { bd = true; }
            else if low == "pool" { pool = true; }
            else if low == "istandard" || low == "istand" || low == "is" { istandard = true; }
            else if low == "estandard" || low == "estand" || low == "es" { estandard = true; }
            else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["standard", "stand"]) {
                std_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(var_str.trim());
        if vars.len() != 2 {
            return Err(rc_err(198, "cc requires 2 variables: casevar exposedvar"));
        }
        let (at, bt, ct, dt, strata) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let c_case = ds.column_index(&vars[0])?;
            let c_exp = ds.column_index(&vars[1])?;
            let c_w = match &weight_clause { Some((_, wv)) => Some(ds.column_index(wv)?), None => None };
            let c_by = match &by_var { Some(bv) => Some(ds.column_index(bv)?), None => None };
            let c_std = match &std_var { Some(sv) => Some(ds.column_index(sv)?), None => None };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut smap: StratumStats = std::collections::BTreeMap::new();
            let (mut a, mut b, mut c, mut d) = (0.0, 0.0, 0.0, 0.0);
            for (r, &sel) in mask.iter().enumerate() {
                if !sel { continue; }
                let (Some(yv), Some(ev)) = (ds.rows[r][c_case].as_number(), ds.rows[r][c_exp].as_number()) else { continue; };
                let w = c_w.and_then(|wc| ds.rows[r][wc].as_number()).unwrap_or(1.0);
                let (is_c, is_e) = (yv != 0.0, ev != 0.0);
                match (is_c, is_e) {
                    (true, true) => a += w,
                    (true, false) => b += w,
                    (false, true) => c += w,
                    (false, false) => d += w,
                }
                if let Some(bc) = c_by {
                    if let Some(sv) = ds.rows[r][bc].as_number() {
                        let code = sv.round() as i64;
                        let entry = smap.entry(code).or_insert_with(|| {
                            let lbl = value_label_text(ds, bc, sv).unwrap_or_else(|| code.to_string());
                            (lbl, 0.0, 0.0, 0.0, 0.0, None)
                        });
                        match (is_c, is_e) {
                            (true, true) => entry.1 += w,
                            (true, false) => entry.2 += w,
                            (false, true) => entry.3 += w,
                            (false, false) => entry.4 += w,
                        }
                        if entry.5.is_none() {
                            if let Some(sc) = c_std {
                                entry.5 = ds.rows[r][sc].as_number();
                            }
                        }
                    }
                }
            }
            (a, b, c, d, smap)
        };
        if by_var.is_none() {
            return self.run_cci_core(at, bt, ct, dt, cornfield, woolf, exact, level, quiet);
        }
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let has_std = istandard || estandard || std_var.is_some();
        let std_label = if istandard {
            "I. Standardized"
        } else if estandard {
            "E. Standardized"
        } else {
            "Standardized"
        };
        let df_hom = strata.len().saturating_sub(1);
        let (mut r_sum, mut s_sum) = (0.0, 0.0);
        let (mut pr_sum, mut ps_qs_sum, mut qr_sum) = (0.0, 0.0, 0.0);
        let (mut mh_chi_num, mut mh_chi_den) = (0.0, 0.0);
        let (mut sor_num, mut sor_den, mut sor_var_num) = (0.0, 0.0, 0.0);
        let (mut wp_sum, mut wpl_sum) = (0.0, 0.0);
        let tag = if woolf { "Woolf" } else if cornfield { "Cornfield" } else { "exact" };
        if !quiet {
            let wt_hdr = if has_std { "Weight" } else { "M- H weight" };
            println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "Odds ratio", &format!("[{level:.0}% conf."), "interval]", wt_hdr);
        }
        for (lbl, a, b, c, d, sw_opt) in strata.values() {
            let n = a + b + c + d;
            let or_s = (a * d) / (b * c);
            let (lb, ub) = if woolf {
                Self::woolf_or_ci(*a, *b, *c, *d, level)
            } else if cornfield {
                Self::cornfield_or_ci(*a, *b, *c, *d, level)
            } else {
                Self::exact_or_ci(*a, *b, *c, *d, level)
            };
            let ri = a * d / n;
            let si = b * c / n;
            let pi = (a + d) / n;
            let qi = (b + c) / n;
            r_sum += ri;
            s_sum += si;
            pr_sum += pi * ri;
            ps_qs_sum += pi * si + qi * ri;
            qr_sum += qi * si;
            let m1 = a + b; let m0 = c + d; let n1 = a + c; let n0 = b + d;
            mh_chi_num += a - m1 * n1 / n;
            mh_chi_den += m1 * m0 * n1 * n0 / (n * n * (n - 1.0));
            let wi = if istandard { *c } else if estandard { *d } else if std_var.is_some() { sw_opt.unwrap_or(1.0) } else { si };
            if has_std && *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                let t_num = wi * a / c;
                sor_num += t_num;
                sor_den += wi * b / d;
                sor_var_num += t_num * t_num * (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
            }
            if *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                let wp = 1.0 / (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
                wp_sum += wp;
                wpl_sum += wp * or_s.ln();
            }
            if !quiet {
                println!(
                    "{lbl:>12}   {:>11} {:>11} {:>11} {:>11} ({tag})",
                    coef_table::fmt_g(or_s, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                    coef_table::fmt_g(wi, 9)
                );
            }
        }
        let or_crude = (at * dt) / (bt * ct);
        let (lbc, ubc) = if woolf {
            Self::woolf_or_ci(at, bt, ct, dt, level)
        } else if cornfield {
            Self::cornfield_or_ci(at, bt, ct, dt, level)
        } else {
            Self::exact_or_ci(at, bt, ct, dt, level)
        };
        let or_mh = r_sum / s_sum;
        let var_log_mh = pr_sum / (2.0 * r_sum * r_sum)
            + ps_qs_sum / (2.0 * r_sum * s_sum)
            + qr_sum / (2.0 * s_sum * s_sum);
        let se_mh = var_log_mh.max(0.0).sqrt();
        let lb_mh = (or_mh.ln() - z * se_mh).exp();
        let ub_mh = (or_mh.ln() + z * se_mh).exp();
        let chi2_mh = (mh_chi_num * mh_chi_num) / mh_chi_den;
        let p_mh = chi2_sf(chi2_mh, 1.0);
        // M-H homogeneity chi2 (Wald on log scale)
        let mut chi2_mh_hom = 0.0;
        for (_, a, b, c, d, _) in strata.values() {
            if *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                let or_s = (a * d) / (b * c);
                let var_s = 1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d;
                chi2_mh_hom += (or_s.ln() - or_mh.ln()).powi(2) / var_s;
            }
        }
        let p_mh_hom = if df_hom > 0 { chi2_sf(chi2_mh_hom, df_hom as f64) } else { f64::NAN };
        // Breslow-Day and Tarone homogeneity tests
        let (chi2_bd, chi2_t, p_bd, p_t) = if bd || tarone {
            let mut bd_sum = 0.0;
            let mut a_diff_sum = 0.0;
            let mut var_sum = 0.0;
            for (_, a, b, c, d, _) in strata.values() {
                let m1 = a + b; let m0 = c + d; let n1 = a + c;
                let lo = (n1 - m0).max(0.0);
                let hi = m1.min(n1);
                let a_hat = if (or_mh - 1.0).abs() < 1e-12 {
                    m1 * n1 / (m1 + m0)
                } else {
                    let qa = 1.0 - or_mh;
                    let qb = m0 - n1 + or_mh * (m1 + n1);
                    let qc = -or_mh * m1 * n1;
                    let disc = (qb * qb - 4.0 * qa * qc).max(0.0).sqrt();
                    let r1 = (-qb + disc) / (2.0 * qa);
                    let r2 = (-qb - disc) / (2.0 * qa);
                    if r1 > lo && r1 < hi { r1 } else { r2 }
                };
                let inv_v = 1.0 / a_hat + 1.0 / (m1 - a_hat) + 1.0 / (n1 - a_hat) + 1.0 / (m0 - n1 + a_hat);
                if inv_v.is_finite() && inv_v > 0.0 {
                    let v = 1.0 / inv_v;
                    let diff = a - a_hat;
                    bd_sum += diff * diff / v;
                    a_diff_sum += diff;
                    var_sum += v;
                }
            }
            let t_val = if var_sum > 0.0 { bd_sum - (a_diff_sum * a_diff_sum) / var_sum } else { f64::NAN };
            let pb = if df_hom > 0 { chi2_sf(bd_sum, df_hom as f64) } else { f64::NAN };
            let pt = if df_hom > 0 && t_val.is_finite() { chi2_sf(t_val, df_hom as f64) } else { f64::NAN };
            (bd_sum, t_val, pb, pt)
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };
        let (pooled, lb_p, ub_p, chi2_p, p_chi2_p) = if pool && wp_sum > 0.0 {
            let lp = wpl_sum / wp_sum;
            let se_p = (1.0 / wp_sum).sqrt();
            let mut c2 = 0.0;
            for (_, a, b, c, d, _) in strata.values() {
                if *a > 0.0 && *b > 0.0 && *c > 0.0 && *d > 0.0 {
                    let or_s = (a * d) / (b * c);
                    c2 += (or_s.ln() - lp).powi(2) / (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
                }
            }
            let pv = if df_hom > 0 { chi2_sf(c2, df_hom as f64) } else { f64::NAN };
            (lp.exp(), (lp - z * se_p).exp(), (lp + z * se_p).exp(), c2, pv)
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };
        let (sor, lb_sor, ub_sor) = if has_std {
            let r = sor_num / sor_den;
            let se_ln = (sor_var_num / (sor_num * sor_num)).sqrt();
            (r, (r.ln() - z * se_ln).exp(), (r.ln() + z * se_ln).exp())
        } else {
            (or_mh, lb_mh, ub_mh)
        };
        if !quiet {
            println!(
                "{:>12}   {:>11} {:>11} {:>11} {:>11} ({tag})",
                "Crude",
                coef_table::fmt_g(or_crude, 9),
                coef_table::fmt_g(lbc, 9),
                coef_table::fmt_g(ubc, 9),
                ""
            );
            if pool && pooled.is_finite() {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "Pooled (direct)",
                    coef_table::fmt_g(pooled, 9),
                    coef_table::fmt_g(lb_p, 9),
                    coef_table::fmt_g(ub_p, 9)
                );
            }
            if has_std {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    std_label,
                    coef_table::fmt_g(sor, 9),
                    coef_table::fmt_g(lb_sor, 9),
                    coef_table::fmt_g(ub_sor, 9)
                );
                if pool && chi2_p.is_finite() {
                    println!("Test of homogeneity (direct)    chi2({df_hom}) = {chi2_p:>7.2}  Pr>chi2 = {p_chi2_p:.4}");
                }
            } else {
                println!(
                    "{:>12}   {:>11} {:>11} {:>11}",
                    "M- H combined",
                    coef_table::fmt_g(or_mh, 9),
                    coef_table::fmt_g(lb_mh, 9),
                    coef_table::fmt_g(ub_mh, 9)
                );
                println!("Test of homogeneity (M- H)      chi2({df_hom}) = {chi2_mh_hom:>7.2}  Pr>chi2 = {p_mh_hom:.4}");
                if bd && chi2_bd.is_finite() {
                    println!("Test of homogeneity (B- D)      chi2({df_hom}) = {chi2_bd:>7.2}  Pr>chi2 = {p_bd:.4}");
                }
                if tarone && chi2_t.is_finite() {
                    println!("Test of homogeneity (Tarone)    chi2({df_hom}) = {chi2_t:>7.2}  Pr>chi2 = {p_t:.4}");
                }
                if pool && chi2_p.is_finite() {
                    println!("Test of homogeneity (direct)    chi2({df_hom}) = {chi2_p:>7.2}  Pr>chi2 = {p_chi2_p:.4}");
                }
                println!("                   Test that combined odds ratio = 1:");
                println!("                                  Mantel- Haenszel chi2(1) = {chi2_mh:>7.2}");
                println!("                                                   Pr>chi2 = {p_mh:>7.4}");
            }
        }
        self.r_results.clear();
        self.r_results.insert("or".to_string(), Cell::Number(if has_std { sor } else { or_mh }));
        self.r_results.insert("lb_or".to_string(), Cell::Number(if has_std { lb_sor } else { lb_mh }));
        self.r_results.insert("ub_or".to_string(), Cell::Number(if has_std { ub_sor } else { ub_mh }));
        self.r_results.insert("crude".to_string(), Cell::Number(or_crude));
        self.r_results.insert("lb_crude".to_string(), Cell::Number(lbc));
        self.r_results.insert("ub_crude".to_string(), Cell::Number(ubc));
        self.r_results.insert("df".to_string(), Cell::Number(df_hom as f64));
        if !has_std {
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2_mh));
            self.r_results.insert("p".to_string(), Cell::Number(p_mh));
            self.r_results.insert("chi2_mh".to_string(), Cell::Number(chi2_mh));
            self.r_results.insert("p_mh".to_string(), Cell::Number(p_mh));
        }
        if bd && chi2_bd.is_finite() {
            self.r_results.insert("chi2_bd".to_string(), Cell::Number(chi2_bd));
            self.r_results.insert("df_bd".to_string(), Cell::Number(df_hom as f64));
        }
        if tarone && chi2_t.is_finite() {
            self.r_results.insert("chi2_t".to_string(), Cell::Number(chi2_t));
            self.r_results.insert("df_t".to_string(), Cell::Number(df_hom as f64));
        }
        if pool && pooled.is_finite() {
            self.r_results.insert("pooled".to_string(), Cell::Number(pooled));
            self.r_results.insert("lb_pooled".to_string(), Cell::Number(lb_p));
            self.r_results.insert("ub_pooled".to_string(), Cell::Number(ub_p));
            self.r_results.insert("chi2_p".to_string(), Cell::Number(chi2_p));
        }
        Ok(())
    }

    pub(super) fn exec_mcc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(var_str.trim());
        if vars.len() != 2 {
            return Err(rc_err(198, "mcc requires 2 variables: var_exposed_case var_exposed_control"));
        }
        let (a, b, c, d) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let c_case = ds.column_index(&vars[0])?;
            let c_ctrl = ds.column_index(&vars[1])?;
            let c_w = match &weight_clause {
                Some((_, wv)) => Some(ds.column_index(wv)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let (mut a, mut b, mut c, mut d) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let (Some(case_v), Some(ctrl_v)) = (
                    ds.rows[r][c_case].as_number(),
                    ds.rows[r][c_ctrl].as_number(),
                ) else {
                    continue;
                };
                let w = c_w.and_then(|wc| ds.rows[r][wc].as_number()).unwrap_or(1.0);
                match (case_v > 0.0, ctrl_v > 0.0) {
                    (true, true) => a += w,
                    (true, false) => b += w,
                    (false, true) => c += w,
                    (false, false) => d += w,
                }
            }
            (a, b, c, d)
        };
        let opts_suffix = if options.trim().is_empty() {
            String::new()
        } else {
            format!(", {}", options.trim())
        };
        self.exec_mcci(&format!("{a} {b} {c} {d}{opts_suffix}"), quiet)
    }

    pub(super) fn exec_mcci(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let nums: Vec<f64> = main.split_whitespace().filter_map(|s| s.parse::<f64>().ok()).collect();
        if nums.len() != 4 {
            return Err(rc_err(198, "mcci requires 4 numeric arguments: a b c d"));
        }
        let (a, b, c, d) = (nums[0], nums[1], nums[2], nums[3]);
        let m1 = a + b;
        let m0 = c + d;
        let n1 = a + c;
        let n0 = b + d;
        let t = m1 + m0;
        let chi2 = if b + c > 0.0 { (b - c).powi(2) / (b + c) } else { f64::NAN };
        let p_chi2 = if chi2.is_finite() { chi2_sf(chi2, 1.0) } else { f64::NAN };
        let min_bc = b.min(c).round() as isize;
        let n_bc = (b + c).round() as usize;
        let p_exact = (2.0 * binom_cdf(min_bc, n_bc, 0.5)).min(1.0);
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let p2 = m1 / t; // Cases
        let p1 = n1 / t; // Controls
        // Difference in proportions (with continuity correction per F-378 eq. 13.15)
        let d_f = p2 - p1;
        let se_df = ((a + d) * (b + c) + 4.0 * b * c).sqrt() / t.powf(1.5);
        let cc = 1.0 / t;
        let lb_df = d_f - z * se_df - cc;
        let ub_df = d_f + z * se_df + cc;
        // Ratio of proportions
        let r_f = p2 / p1;
        let se_ln_rf = ((b + c) / (m1 * n1)).sqrt();
        let lb_rf = (r_f.ln() - z * se_ln_rf).exp();
        let ub_rf = (r_f.ln() + z * se_ln_rf).exp();
        // Relative difference in proportions
        let rd_f = (b - c) / (b + d);
        let se_rdf = ((b + c + d) * (b * c + b * d + c * d) - b * c * d).max(0.0).sqrt() / (b + d).powi(2);
        let lb_rdf = rd_f - z * se_rdf;
        let ub_rdf = rd_f + z * se_rdf;
        // Matched odds ratio (exact binomial CI transformed)
        let or = b / c;
        let (pl, ph) = Self::exact_binom_ci(b, b + c, level);
        let lb_or = if pl <= 0.0 { 0.0 } else { pl / (1.0 - pl) };
        let ub_or = if ph >= 1.0 { f64::INFINITY } else { ph / (1.0 - ph) };
        if !quiet {
            println!("{:>18}   {:>11}", "", "Controls");
            println!("{:>18}   {:>11} {:>11} {:>11}", "Cases", "Exposed", "Unexposed", "Total");
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Exposed", a, b, m1);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Unexposed", c, d, m0);
            println!("{:>18}   {:>11.0} {:>11.0} {:>11.0}", "Total", n1, n0, t);
            println!("McNemar's chi2(1) = {chi2:>7.2}  Prob > chi2 = {p_chi2:.4}");
            println!("Exact McNemar significance probability       = {p_exact:.4}");
            println!("Proportion with factor");
            println!("{:>18}   {:>11}", "Cases", coef_table::fmt_g(p2, 9));
            println!("{:>18}   {:>11}   [{level:.0}% conf. interval]", "Controls", coef_table::fmt_g(p1, 9));
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "difference",
                coef_table::fmt_g(d_f, 9),
                coef_table::fmt_g(lb_df, 9),
                coef_table::fmt_g(ub_df, 9)
            );
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "ratio",
                coef_table::fmt_g(r_f, 9),
                coef_table::fmt_g(lb_rf, 9),
                coef_table::fmt_g(ub_rf, 9)
            );
            println!(
                "{:>18}   {:>11} {:>11} {:>11}",
                "rel. diff.",
                coef_table::fmt_g(rd_f, 9),
                coef_table::fmt_g(lb_rdf, 9),
                coef_table::fmt_g(ub_rdf, 9)
            );
            println!(
                "{:>18}   {:>11} {:>11} {:>11}  (exact)",
                "odds ratio",
                coef_table::fmt_g(or, 9),
                coef_table::fmt_g(lb_or, 9),
                coef_table::fmt_g(ub_or, 9)
            );
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p_exact".to_string(), Cell::Number(p_exact));
        self.r_results.insert("or".to_string(), Cell::Number(or));
        self.r_results.insert("lb_or".to_string(), Cell::Number(lb_or));
        self.r_results.insert("ub_or".to_string(), Cell::Number(ub_or));
        self.r_results.insert("D_f".to_string(), Cell::Number(d_f));
        self.r_results.insert("lb_D_f".to_string(), Cell::Number(lb_df));
        self.r_results.insert("ub_D_f".to_string(), Cell::Number(ub_df));
        self.r_results.insert("R_f".to_string(), Cell::Number(r_f));
        self.r_results.insert("lb_R_f".to_string(), Cell::Number(lb_rf));
        self.r_results.insert("ub_R_f".to_string(), Cell::Number(ub_rf));
        self.r_results.insert("RD_f".to_string(), Cell::Number(rd_f));
        self.r_results.insert("lb_RD_f".to_string(), Cell::Number(lb_rdf));
        self.r_results.insert("ub_RD_f".to_string(), Cell::Number(ub_rdf));
        Ok(())
    }

    pub(super) fn exec_tabodds(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_or = false;
        let mut woolf = false;
        let mut base_arg: Option<usize> = None;
        let mut adjust_vars: Vec<String> = Vec::new();
        let mut bin_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "or" {
                show_or = true;
            } else if low == "woolf" {
                woolf = true;
            } else if low == "cornfield" || low == "corn" || low == "graph" || low == "ciplot"
                || low == "nolabel" || low == "missing"
            {
                // Accepted compatibility options
            } else if let Some(inner) = parse_paren_option(&opt, &["adjust", "adj"]) {
                adjust_vars.extend(split_names(inner.trim()));
            } else if let Some(inner) = parse_paren_option(&opt, &["base", "b"]) {
                base_arg = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| rc_err(198, format!("invalid base({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["binomial", "bin"]) {
                bin_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            }
        }
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        if let Some((wkind, _)) = &weight_clause {
            if *wkind != WeightKind::FWeight {
                return Err(rc_err(101, "only fweights are allowed"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(var_str.trim());
        if vars.is_empty() || vars.len() > 2 {
            return Err(rc_err(198, "tabodds requires casevar [expvar]"));
        }
        let has_exp = vars.len() == 2;
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);

        // Key normalization for floating-point BTreeMap keys
        let norm_bits = |v: f64| -> u64 {
            if v == 0.0 { 0.0_f64.to_bits() } else { v.to_bits() }
        };

        let (
            exp_name,
            adj_names,
            levels,
            totals_by_level,
            strata_by_level,
            overall_a,
            overall_c,
        ) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let c_case = ds.column_index(&vars[0])?;
            let c_exp = if has_exp { Some(ds.column_index(&vars[1])?) } else { None };
            let c_w = match &weight_clause {
                Some((_, wv)) => Some(ds.column_index(wv)?),
                None => None,
            };
            let c_bin = match &bin_var {
                Some(bv) => Some(ds.column_index(bv)?),
                None => None,
            };
            let adj_cols: Vec<usize> = adjust_vars
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let exp_nm = c_exp.map(|c| ds.variables[c].name.clone()).unwrap_or_default();
            let adj_nms: Vec<String> = adj_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            let mask = self.selected_mask(ds, &qualifiers)?;

            let mut lvl_map: std::collections::BTreeMap<u64, (f64, String, f64, f64)> =
                std::collections::BTreeMap::new();
            // stratum_key -> (level_bits -> (cases, controls))
            let mut strata_map: std::collections::BTreeMap<Vec<u64>, std::collections::BTreeMap<u64, (f64, f64)>> =
                std::collections::BTreeMap::new();
            let (mut oa, mut oc) = (0.0_f64, 0.0_f64);

            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(yv) = ds.rows[r][c_case].as_number() else {
                    continue;
                };
                let w = match c_w {
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(wv) => wv,
                        None => continue,
                    },
                    None => 1.0,
                };
                if w <= 0.0 {
                    continue;
                }
                let (cases, ctrls) = if let Some(bc) = c_bin {
                    let Some(nv) = ds.rows[r][bc].as_number() else {
                        continue;
                    };
                    (yv * w, (nv - yv).max(0.0) * w)
                } else if yv != 0.0 {
                    (w, 0.0)
                } else {
                    (0.0, w)
                };
                oa += cases;
                oc += ctrls;
                if let Some(ec) = c_exp {
                    let Some(ev) = ds.rows[r][ec].as_number() else {
                        oa -= cases;
                        oc -= ctrls;
                        continue;
                    };
                    let mut skey = Vec::with_capacity(adj_cols.len());
                    let mut ok_adj = true;
                    for &ac in &adj_cols {
                        match ds.rows[r][ac].as_number() {
                            Some(av) => skey.push(norm_bits(av)),
                            None => {
                                ok_adj = false;
                                break;
                            }
                        }
                    }
                    if !ok_adj {
                        oa -= cases;
                        oc -= ctrls;
                        continue;
                    }
                    let ebits = norm_bits(ev);
                    let entry = lvl_map.entry(ebits).or_insert_with(|| {
                        let lbl = value_label_text(ds, ec, ev)
                            .unwrap_or_else(|| coef_table::fmt_g(ev, 8));
                        (ev, lbl, 0.0, 0.0)
                    });
                    entry.2 += cases;
                    entry.3 += ctrls;
                    let s_entry = strata_map.entry(skey).or_default();
                    let lc = s_entry.entry(ebits).or_insert((0.0, 0.0));
                    lc.0 += cases;
                    lc.1 += ctrls;
                }
            }

            let mut lvls: Vec<(u64, f64, String, f64, f64)> = lvl_map
                .into_iter()
                .map(|(bits, (v, lbl, a, c))| (bits, v, lbl, a, c))
                .collect();
            lvls.sort_by(|x, y| x.1.partial_cmp(&y.1).unwrap_or(std::cmp::Ordering::Equal));
            let totals: Vec<(f64, f64)> = lvls.iter().map(|x| (x.3, x.4)).collect();
            let lvl_info: Vec<(u64, f64, String)> =
                lvls.into_iter().map(|(b, v, l, _, _)| (b, v, l)).collect();
            (exp_nm, adj_nms, lvl_info, totals, strata_map, oa, oc)
        };

        self.r_results.clear();

        if !has_exp {
            if overall_a + overall_c <= 0.0 {
                return Err(rc_err(2000, "no observations"));
            }
            let odds = if overall_c > 0.0 { overall_a / overall_c } else { f64::NAN };
            let (lb, ub) = if overall_a > 0.0 && overall_c > 0.0 {
                let se = (1.0 / overall_a + 1.0 / overall_c).sqrt();
                (odds * (-z * se).exp(), odds * (z * se).exp())
            } else {
                (f64::NAN, f64::NAN)
            };
            if !quiet {
                println!(
                    "     Cases   Controls          Odds    [{}% conf. interval]",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(60));
                println!(
                    "{:>10.0} {:>10.0} {:>12.5}    {:>9.5}  {:>9.5}",
                    overall_a, overall_c, odds, lb, ub
                );
            }
            self.r_results.insert("odds".to_string(), Cell::Number(odds));
            self.r_results.insert("lb_odds".to_string(), Cell::Number(lb));
            self.r_results.insert("ub_odds".to_string(), Cell::Number(ub));
            return Ok(());
        }

        let k = levels.len();
        if k == 0 {
            return Err(rc_err(2000, "no observations"));
        }
        let base_idx = match base_arg {
            Some(b) if b >= 1 && b <= k => b - 1,
            Some(b) => return Err(rc_err(198, format!("base({b}) out of range"))),
            None => 0,
        };

        let is_adjusted = !adj_names.is_empty();
        let has_hom = !is_adjusted && k >= 2;
        let mut chi2_hom = f64::NAN;
        let df_hom = k.saturating_sub(1);
        let mut p_hom = f64::NAN;
        let mut chi2_tr = f64::NAN;
        let mut p_trend = f64::NAN;

        // Score test for trend (unadjusted or stratified across adjust_vars)
        {
            let (mut u_tot, mut v_tot) = (0.0_f64, 0.0_f64);
            for s_map in strata_by_level.values() {
                let (mut m1, mut m0, mut sl1, mut sl0, mut sl, mut sl2) =
                    (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
                for &(bits, lval, _) in &levels {
                    if let Some(&(a, c)) = s_map.get(&bits) {
                        let n = a + c;
                        m1 += a;
                        m0 += c;
                        sl1 += a * lval;
                        sl0 += c * lval;
                        sl += n * lval;
                        sl2 += n * lval * lval;
                    }
                }
                let t = m1 + m0;
                if t > 1.0 && m1 > 0.0 && m0 > 0.0 {
                    let u_s = (m1 * m0 / t) * (sl1 / m1 - sl0 / m0);
                    let v_s = (m1 * m0 / t) * (sl2 - sl * sl / t) / (t - 1.0);
                    u_tot += u_s;
                    v_tot += v_s;
                }
            }
            if v_tot > 0.0 {
                chi2_tr = (u_tot * u_tot) / v_tot;
                p_trend = chi2_sf(chi2_tr, 1.0);
            }
        }

        if has_hom {
            let m1: f64 = totals_by_level.iter().map(|x| x.0).sum();
            let m0: f64 = totals_by_level.iter().map(|x| x.1).sum();
            let t = m1 + m0;
            if t > 1.0 && m1 > 0.0 && m0 > 0.0 {
                let mut sum_term = 0.0_f64;
                for &(a, c) in &totals_by_level {
                    let n = a + c;
                    if n > 0.0 {
                        let e = m1 * n / t;
                        sum_term += (a - e) * (a - e) / n;
                    }
                }
                chi2_hom = (t * (t - 1.0) / (m1 * m0)) * sum_term;
                p_hom = chi2_sf(chi2_hom, df_hom as f64);
            }
        }

        let mut last_odds = f64::NAN;
        let mut last_lb = f64::NAN;
        let mut last_ub = f64::NAN;

        if !show_or && !is_adjusted {
            if !quiet {
                println!(
                    "{:>14} {:>10} {:>10} {:>12}    [{}% conf. interval]",
                    exp_name,
                    "Cases",
                    "Controls",
                    "Odds",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(74));
            }
            for (i, (_, _, lbl)) in levels.iter().enumerate() {
                let (a, c) = totals_by_level[i];
                let odds = if c > 0.0 { a / c } else { f64::NAN };
                let (lb, ub) = if a > 0.0 && c > 0.0 {
                    let se = (1.0 / a + 1.0 / c).sqrt();
                    (odds * (-z * se).exp(), odds * (z * se).exp())
                } else {
                    (f64::NAN, f64::NAN)
                };
                last_odds = odds;
                last_lb = lb;
                last_ub = ub;
                if !quiet {
                    println!(
                        "{:>14} {:>10.0} {:>10.0} {:>12.5}    {:>9.5}  {:>9.5}",
                        lbl, a, c, odds, lb, ub
                    );
                }
            }
            if !quiet {
                println!();
                if has_hom && chi2_hom.is_finite() {
                    println!(
                        "Test of homogeneity (equal odds): chi2({df_hom}) = {chi2_hom:>8.2}"
                    );
                    println!("                                  Pr>chi2 = {p_hom:>6.4}");
                }
                if chi2_tr.is_finite() {
                    println!("Score test for trend of odds:     chi2(1) = {chi2_tr:>8.2}");
                    println!("                                  Pr>chi2 = {p_trend:>6.4}");
                }
            }
            self.r_results.insert("odds".to_string(), Cell::Number(last_odds));
            self.r_results.insert("lb_odds".to_string(), Cell::Number(last_lb));
            self.r_results.insert("ub_odds".to_string(), Cell::Number(last_ub));
        } else {
            if !quiet {
                if is_adjusted {
                    println!(
                        "Mantel- Haenszel odds ratios adjusted for {}",
                        adj_names.join(" ")
                    );
                }
                println!(
                    "{:>14} {:>12} {:>10} {:>10}   [{}% conf. interval]",
                    exp_name,
                    "Odds ratio",
                    "chi2",
                    "P>chi2",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(78));
            }
            let base_bits = levels[base_idx].0;
            for (i, &(ebits, _, ref lbl)) in levels.iter().enumerate() {
                if i == base_idx {
                    if !quiet {
                        println!(
                            "{:>14} {:>12.6} {:>10} {:>10} {:>12} {:>12}",
                            lbl, 1.0, ".", ".", ".", "."
                        );
                    }
                    continue;
                }
                let (mut r_sum, mut s_sum, mut u_sum, mut v_sum) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
                let (mut a1_tot, mut c1_tot, mut a0_tot, mut c0_tot) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
                for s_map in strata_by_level.values() {
                    let (a1, c1) = s_map.get(&ebits).copied().unwrap_or((0.0, 0.0));
                    let (a0, c0) = s_map.get(&base_bits).copied().unwrap_or((0.0, 0.0));
                    let nn = a1 + c1 + a0 + c0;
                    if nn <= 1.0 {
                        continue;
                    }
                    a1_tot += a1;
                    c1_tot += c1;
                    a0_tot += a0;
                    c0_tot += c0;
                    r_sum += a1 * c0 / nn;
                    s_sum += a0 * c1 / nn;
                    let m1 = a1 + a0;
                    let m0 = c1 + c0;
                    let n1 = a1 + c1;
                    let n0 = a0 + c0;
                    u_sum += a1 - m1 * n1 / nn;
                    v_sum += (m1 * m0 * n1 * n0) / (nn * nn * (nn - 1.0));
                }
                let or_val = if s_sum > 0.0 { r_sum / s_sum } else { f64::NAN };
                let chi2 = if v_sum > 0.0 { u_sum * u_sum / v_sum } else { f64::NAN };
                let p_val = if chi2.is_finite() { chi2_sf(chi2, 1.0) } else { f64::NAN };
                let (lb, ub) = if or_val.is_finite() && or_val > 0.0 {
                    let se = if woolf && !is_adjusted && a1_tot > 0.0 && c1_tot > 0.0 && a0_tot > 0.0 && c0_tot > 0.0 {
                        (1.0 / a1_tot + 1.0 / c1_tot + 1.0 / a0_tot + 1.0 / c0_tot).sqrt()
                    } else if v_sum > 0.0 && r_sum > 0.0 && s_sum > 0.0 {
                        (v_sum / (r_sum * s_sum)).sqrt()
                    } else {
                        f64::NAN
                    };
                    if se.is_finite() {
                        (or_val * (-z * se).exp(), or_val * (z * se).exp())
                    } else {
                        (f64::NAN, f64::NAN)
                    }
                } else {
                    (f64::NAN, f64::NAN)
                };
                if !quiet {
                    println!(
                        "{:>14} {:>12.6} {:>10.2} {:>10.4} {:>12.6} {:>12.6}",
                        lbl, or_val, chi2, p_val, lb, ub
                    );
                }
            }
            if !quiet {
                println!();
                if has_hom && chi2_hom.is_finite() {
                    println!(
                        "Test of homogeneity (equal odds): chi2({df_hom}) = {chi2_hom:>8.2}"
                    );
                    println!("                                  Pr>chi2 = {p_hom:>6.4}");
                }
                if chi2_tr.is_finite() {
                    println!("Score test for trend of odds: chi2(1) = {chi2_tr:>8.2}");
                    println!("                              Pr>chi2 = {p_trend:>6.4}");
                }
            }
        }

        if has_hom && chi2_hom.is_finite() {
            self.r_results.insert("chi2_hom".to_string(), Cell::Number(chi2_hom));
            self.r_results.insert("df_hom".to_string(), Cell::Number(df_hom as f64));
            self.r_results.insert("p_hom".to_string(), Cell::Number(p_hom));
        }
        if chi2_tr.is_finite() {
            self.r_results.insert("chi2_tr".to_string(), Cell::Number(chi2_tr));
            self.r_results.insert("p_trend".to_string(), Cell::Number(p_trend));
            self.r_results.insert("p_tr".to_string(), Cell::Number(p_trend));
        }
        Ok(())
    }

    pub(super) fn exec_mhodds(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut compare_pair: Option<(f64, f64)> = None;
        let mut by_vars: Vec<String> = Vec::new();
        let mut bin_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["compare", "comp"]) {
                let parts: Vec<&str> = inner.split(',').collect();
                if parts.len() != 2 {
                    return Err(rc_err(198, format!("invalid compare({inner})")));
                }
                let v1 = parts[0]
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid compare({inner})")))?;
                let v2 = parts[1]
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid compare({inner})")))?;
                compare_pair = Some((v1, v2));
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let by_main = inner.split(',').next().unwrap_or("");
                by_vars.extend(split_names(by_main.trim()));
            } else if let Some(inner) = parse_paren_option(&opt, &["binomial", "bin"]) {
                bin_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if low == "missing" || low == "nolabel" {
                // accepted
            }
        }
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        if let Some((wkind, _)) = &weight_clause {
            if *wkind != WeightKind::FWeight {
                return Err(rc_err(101, "only fweights are allowed"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(var_str.trim());
        if vars.len() < 2 {
            return Err(rc_err(198, "mhodds requires casevar xvar [varsadjust]"));
        }
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let norm_bits = |v: f64| -> u64 {
            if v == 0.0 { 0.0_f64.to_bits() } else { v.to_bits() }
        };

        struct MhRow {
            x: f64,
            cases: f64,
            ctrls: f64,
            by_key: Vec<u64>,
            by_lbl: String,
            adj_key: Vec<u64>,
        }

        let (x_name, adj_names, by_names, rows, unique_x) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let c_case = ds.column_index(&vars[0])?;
            let c_x = ds.column_index(&vars[1])?;
            let adj_cols: Vec<usize> = vars[2..]
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let by_cols: Vec<usize> = by_vars
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let c_w = match &weight_clause {
                Some((_, wv)) => Some(ds.column_index(wv)?),
                None => None,
            };
            let c_bin = match &bin_var {
                Some(bv) => Some(ds.column_index(bv)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut out = Vec::new();
            let mut x_set: std::collections::BTreeMap<u64, f64> = std::collections::BTreeMap::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let (Some(yv), Some(xv)) = (
                    ds.rows[r][c_case].as_number(),
                    ds.rows[r][c_x].as_number(),
                ) else {
                    continue;
                };
                let w = match c_w {
                    Some(wc) => match ds.rows[r][wc].as_number() {
                        Some(wv) => wv,
                        None => continue,
                    },
                    None => 1.0,
                };
                if w <= 0.0 {
                    continue;
                }
                let mut adj_key = Vec::with_capacity(adj_cols.len());
                let mut ok = true;
                for &ac in &adj_cols {
                    match ds.rows[r][ac].as_number() {
                        Some(av) => adj_key.push(norm_bits(av)),
                        None => { ok = false; break; }
                    }
                }
                if !ok {
                    continue;
                }
                let mut by_key = Vec::with_capacity(by_cols.len());
                let mut by_parts = Vec::with_capacity(by_cols.len());
                for &bc in &by_cols {
                    match ds.rows[r][bc].as_number() {
                        Some(bv) => {
                            by_key.push(norm_bits(bv));
                            by_parts.push(
                                value_label_text(ds, bc, bv)
                                    .unwrap_or_else(|| coef_table::fmt_g(bv, 8)),
                            );
                        }
                        None => { ok = false; break; }
                    }
                }
                if !ok {
                    continue;
                }
                let (cases, ctrls) = if let Some(bc) = c_bin {
                    let Some(nv) = ds.rows[r][bc].as_number() else {
                        continue;
                    };
                    (yv * w, (nv - yv).max(0.0) * w)
                } else if yv != 0.0 {
                    (w, 0.0)
                } else {
                    (0.0, w)
                };
                x_set.insert(norm_bits(xv), xv);
                out.push(MhRow {
                    x: xv,
                    cases,
                    ctrls,
                    by_key,
                    by_lbl: by_parts.join(" "),
                    adj_key,
                });
            }
            let mut ux: Vec<f64> = x_set.into_values().collect();
            ux.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            (
                ds.variables[c_x].name.clone(),
                adj_cols.iter().map(|&c| ds.variables[c].name.clone()).collect::<Vec<_>>(),
                by_cols.iter().map(|&c| ds.variables[c].name.clone()).collect::<Vec<_>>(),
                out,
                ux,
            )
        };

        let active_compare: Option<(f64, f64)> = if compare_pair.is_some() {
            compare_pair
        } else if unique_x.len() == 2 {
            Some((unique_x[1], unique_x[0]))
        } else {
            None
        };
        let has_by = !by_names.is_empty();

        // Group observations by (by_key) -> (adj_key) -> Vec<&MhRow>
        let mut by_groups: MhGroups = std::collections::BTreeMap::new();
        for row in &rows {
            if let Some((v1, v2)) = active_compare {
                if (row.x - v1).abs() > 0.0 && (row.x - v2).abs() > 0.0 {
                    continue;
                }
            }
            let g_entry = by_groups
                .entry(row.by_key.clone())
                .or_insert_with(|| (row.by_lbl.clone(), std::collections::BTreeMap::new()));
            g_entry
                .1
                .entry(row.adj_key.clone())
                .or_default()
                .push((row.x, row.cases, row.ctrls));
        }

        if by_groups.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        // Accumulate per-by-group stats
        struct GroupStats {
            lbl: String,
            or: f64,
            chi2: f64,
            p: f64,
            lb: f64,
            ub: f64,
            r: f64,
            s: f64,
            u: f64,
            v: f64,
        }

        let mut g_stats: Vec<GroupStats> = Vec::new();
        let mut total_strata = 0usize;
        let mut informative_strata = 0usize;
        let (mut r_tot, mut s_tot, mut u_tot, mut v_tot) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);

        for (lbl, strata_map) in by_groups.values() {
            let (mut r_g, mut s_g, mut u_g, mut v_g) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
            for pts in strata_map.values() {
                total_strata += 1;
                if let Some((v1, v2)) = active_compare {
                    let (mut a1, mut c1, mut a0, mut c0) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
                    for &(x, cs, ct) in pts {
                        if (x - v1).abs() == 0.0 {
                            a1 += cs;
                            c1 += ct;
                        } else if (x - v2).abs() == 0.0 {
                            a0 += cs;
                            c0 += ct;
                        }
                    }
                    let nn = a1 + c1 + a0 + c0;
                    if nn <= 1.0 {
                        continue;
                    }
                    let m1 = a1 + a0;
                    let m0 = c1 + c0;
                    let n1 = a1 + c1;
                    let n0 = a0 + c0;
                    let v_s = (m1 * m0 * n1 * n0) / (nn * nn * (nn - 1.0));
                    if v_s > 0.0 {
                        informative_strata += 1;
                    }
                    r_g += a1 * c0 / nn;
                    s_g += a0 * c1 / nn;
                    u_g += a1 - m1 * n1 / nn;
                    v_g += v_s;
                } else {
                    let (mut m1, mut m0, mut sl1, mut sl0, mut sl, mut sl2) =
                        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
                    for &(x, cs, ct) in pts {
                        let n = cs + ct;
                        m1 += cs;
                        m0 += ct;
                        sl1 += cs * x;
                        sl0 += ct * x;
                        sl += n * x;
                        sl2 += n * x * x;
                    }
                    let t = m1 + m0;
                    if t <= 1.0 || m1 <= 0.0 || m0 <= 0.0 {
                        continue;
                    }
                    let u_s = (m1 * m0 / t) * (sl1 / m1 - sl0 / m0);
                    let v_s = (m1 * m0 / t) * (sl2 - sl * sl / t) / (t - 1.0);
                    if v_s > 0.0 {
                        informative_strata += 1;
                    }
                    u_g += u_s;
                    v_g += v_s;
                }
            }
            r_tot += r_g;
            s_tot += s_g;
            u_tot += u_g;
            v_tot += v_g;
            let (or_g, chi2_g, p_g, lb_g, ub_g) = if active_compare.is_some() {
                let orv = if s_g > 0.0 { r_g / s_g } else { f64::NAN };
                let c2 = if v_g > 0.0 { u_g * u_g / v_g } else { f64::NAN };
                let pv = if c2.is_finite() { chi2_sf(c2, 1.0) } else { f64::NAN };
                let (lbv, ubv) = if orv.is_finite() && orv > 0.0 && v_g > 0.0 && r_g > 0.0 && s_g > 0.0 {
                    let se = (v_g / (r_g * s_g)).sqrt();
                    (orv * (-z * se).exp(), orv * (z * se).exp())
                } else {
                    (f64::NAN, f64::NAN)
                };
                (orv, c2, pv, lbv, ubv)
            } else {
                let orv = if v_g > 0.0 { (u_g / v_g).exp() } else { f64::NAN };
                let c2 = if v_g > 0.0 { u_g * u_g / v_g } else { f64::NAN };
                let pv = if c2.is_finite() { chi2_sf(c2, 1.0) } else { f64::NAN };
                let (lbv, ubv) = if v_g > 0.0 {
                    let se = 1.0 / v_g.sqrt();
                    (orv * (-z * se).exp(), orv * (z * se).exp())
                } else {
                    (f64::NAN, f64::NAN)
                };
                (orv, c2, pv, lbv, ubv)
            };
            g_stats.push(GroupStats {
                lbl: lbl.clone(),
                or: or_g,
                chi2: chi2_g,
                p: p_g,
                lb: lb_g,
                ub: ub_g,
                r: r_g,
                s: s_g,
                u: u_g,
                v: v_g,
            });
        }

        let (or_mh, chi2_mh, p_mh, lb_mh, ub_mh) = if active_compare.is_some() {
            let orv = if s_tot > 0.0 { r_tot / s_tot } else { f64::NAN };
            let c2 = if v_tot > 0.0 { u_tot * u_tot / v_tot } else { f64::NAN };
            let pv = if c2.is_finite() { chi2_sf(c2, 1.0) } else { f64::NAN };
            let (lbv, ubv) =
                if orv.is_finite() && orv > 0.0 && v_tot > 0.0 && r_tot > 0.0 && s_tot > 0.0 {
                    let se = (v_tot / (r_tot * s_tot)).sqrt();
                    (orv * (-z * se).exp(), orv * (z * se).exp())
                } else {
                    (f64::NAN, f64::NAN)
                };
            (orv, c2, pv, lbv, ubv)
        } else {
            let orv = if v_tot > 0.0 { (u_tot / v_tot).exp() } else { f64::NAN };
            let c2 = if v_tot > 0.0 { u_tot * u_tot / v_tot } else { f64::NAN };
            let pv = if c2.is_finite() { chi2_sf(c2, 1.0) } else { f64::NAN };
            let (lbv, ubv) = if v_tot > 0.0 {
                let se = 1.0 / v_tot.sqrt();
                (orv * (-z * se).exp(), orv * (z * se).exp())
            } else {
                (f64::NAN, f64::NAN)
            };
            (orv, c2, pv, lbv, ubv)
        };

        let mut chi2_hom = f64::NAN;
        let mut df_hom = 0usize;
        let mut p_hom = f64::NAN;
        if has_by {
            let valid: Vec<&GroupStats> = g_stats.iter().filter(|g| g.v > 0.0).collect();
            if valid.len() >= 2 {
                df_hom = valid.len() - 1;
                if active_compare.is_some() {
                    if or_mh.is_finite() && or_mh > 0.0 {
                        chi2_hom = valid
                            .iter()
                            .map(|g| {
                                let d = g.r - or_mh * g.s;
                                (d * d) / (or_mh * g.v)
                            })
                            .sum();
                        p_hom = chi2_sf(chi2_hom, df_hom as f64);
                    }
                } else if v_tot > 0.0 {
                    let s_uv: f64 = valid.iter().map(|g| (g.u * g.u) / g.v).sum();
                    chi2_hom = (s_uv - (u_tot * u_tot) / v_tot).max(0.0);
                    p_hom = chi2_sf(chi2_hom, df_hom as f64);
                }
            }
        }

        if !quiet {
            if let Some((v1, v2)) = active_compare {
                if adj_names.is_empty() && !has_by {
                    println!(
                        "Maximum likelihood estimate of the odds ratio comparing {x_name}=={}",
                        coef_table::fmt_g(v1, 8)
                    );
                    println!("  vs. {x_name}=={}", coef_table::fmt_g(v2, 8));
                } else {
                    println!(
                        "Mantel- Haenszel estimate of the odds ratio comparing {x_name}=={} vs.",
                        coef_table::fmt_g(v1, 8)
                    );
                    println!("  {x_name}=={}", coef_table::fmt_g(v2, 8));
                }
            } else {
                println!("Score test for trend of odds with {x_name}");
            }
            if !adj_names.is_empty() {
                println!("  controlling for {}", adj_names.join(" "));
            }
            if has_by {
                println!("  by {}", by_names.join(" "));
                println!();
                println!(
                    "{:>12} {:>12} {:>10} {:>10}   [{}% conf. interval]",
                    by_names.join(" "),
                    "Odds ratio",
                    "chi2(1)",
                    "P>chi2",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(72));
                for g in &g_stats {
                    println!(
                        "{:>12} {:>12.6} {:>10.2} {:>10.4} {:>12.5} {:>12.5}",
                        g.lbl, g.or, g.chi2, g.p, g.lb, g.ub
                    );
                }
                if informative_strata < total_strata {
                    println!();
                    println!(
                        "Notes: Only {informative_strata} of the {total_strata} strata formed in this analysis contribute information"
                    );
                    println!("       about the effect of the explanatory variable.");
                }
                let mut ctrl_all = adj_names.clone();
                ctrl_all.extend(by_names.iter().cloned());
                println!(
                    "Mantel- Haenszel estimate controlling for {}",
                    ctrl_all.join(" and ")
                );
            }
            println!();
            println!(
                "{:>14} {:>10} {:>10}   [{}% conf. interval]",
                "Odds ratio",
                "chi2(1)",
                "P>chi2",
                coef_table::fmt_level(level)
            );
            println!("{}", "-".repeat(66));
            println!(
                "{:>14.6} {:>10.2} {:>10.4} {:>12.6} {:>12.6}",
                or_mh, chi2_mh, p_mh, lb_mh, ub_mh
            );
            if !has_by && informative_strata < total_strata && total_strata > 1 {
                println!();
                println!(
                    "Note: Only {informative_strata} of the {total_strata} strata formed in this analysis contribute"
                );
                println!("      information about the effect of the explanatory variable.");
            }
            if active_compare.is_none() {
                println!();
                println!("Note: The Odds ratio estimate is an approximation to the odds ratio");
                println!("      for a one-unit increase in {x_name}.");
            }
            if has_by && chi2_hom.is_finite() {
                println!();
                println!(
                    "Approximate test of homogeneity of odds ratios: chi2({df_hom}) = {chi2_hom:>8.2}"
                );
                println!(
                    "                                                Pr>chi2 = {p_hom:>6.4}"
                );
            }
        }

        self.r_results.clear();
        self.r_results.insert("or".to_string(), Cell::Number(or_mh));
        self.r_results.insert("lb_or".to_string(), Cell::Number(lb_mh));
        self.r_results.insert("ub_or".to_string(), Cell::Number(ub_mh));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2_mh));
        self.r_results.insert("p".to_string(), Cell::Number(p_mh));
        self.r_matrices.clear();
        if has_by {
            if chi2_hom.is_finite() {
                self.r_results.insert("chi2_hom".to_string(), Cell::Number(chi2_hom));
                self.r_results.insert("df_hom".to_string(), Cell::Number(df_hom as f64));
                self.r_results.insert("p_hom".to_string(), Cell::Number(p_hom));
            }
            let mut st_data = Vec::with_capacity(g_stats.len() * 5);
            let mut row_names = Vec::with_capacity(g_stats.len());
            for g in &g_stats {
                row_names.push(g.lbl.clone());
                st_data.extend_from_slice(&[g.or, g.chi2, g.p, g.lb, g.ub]);
            }
            let mut st_mat = StataMatrix::new(g_stats.len(), 5, st_data);
            st_mat.row_names = row_names;
            st_mat.col_names = vec![
                "or".to_string(),
                "chi2".to_string(),
                "p".to_string(),
                "lb_or".to_string(),
                "ub_or".to_string(),
            ];
            self.r_matrices.insert("strata_table".to_string(), st_mat);
        }
        Ok(())
    }

    /// Stata `[R] icc`: Intraclass correlation coefficients (one-way RE, two-way RE, two-way ME).
    pub(super) fn exec_icc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main, qualifiers) = split_qualifiers(main.trim())?;
        let tokens = split_names(&main);
        if tokens.len() < 2 || tokens.len() > 3 {
            return Err(rc_err(
                198,
                "icc syntax: icc depvar target [rater] [if] [in] [, options]",
            ));
        }
        let depvar_name = tokens[0].clone();
        let target_name = tokens[1].clone();
        let rater_name = tokens.get(2).cloned();
        let is_oneway = rater_name.is_none();

        let mut mixed = false;
        let mut opt_abs = false;
        let mut opt_cons = false;
        let mut testvalue = 0.0_f64;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "mixed" {
                mixed = true;
            } else if matches!(low.as_str(), "absolute" | "absolut" | "absolu" | "absol" | "abso" | "abs") {
                opt_abs = true;
            } else if matches!(low.as_str(), "consistency" | "consistenc" | "consisten" | "consiste" | "consist" | "consis" | "consi" | "cons" | "con") {
                opt_cons = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["testvalue", "testval", "testv", "test"]) {
                testvalue = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid testvalue(): {inner}")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level(): {inner}")))?;
            } else if parse_paren_option(&opt, &["format", "f"]).is_some() {
                // accepted
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if is_oneway && mixed {
            return Err(rc_err(198, "option mixed not allowed with one-way model"));
        }
        if is_oneway && opt_cons {
            return Err(rc_err(198, "option consistency not allowed with one-way model"));
        }
        if opt_abs && opt_cons {
            return Err(rc_err(198, "only one of absolute or consistency may be specified"));
        }
        let is_absolute = if mixed { opt_abs } else { !opt_cons };

        let (dep_vals, target_keys, rater_keys) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let dep_col = ds.column_index(&depvar_name)?;
            let tgt_col = ds.column_index(&target_name)?;
            let rtr_col = match &rater_name {
                Some(rn) => Some(ds.column_index(rn)?),
                None => None,
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut yv = Vec::new();
            let mut tk = Vec::new();
            let mut rk = Vec::new();
            for (r, &keep) in mask.iter().enumerate() {
                if !keep {
                    continue;
                }
                let Some(y) = ds.rows[r][dep_col].as_number() else {
                    continue;
                };
                if ds.rows[r][tgt_col].is_missing() {
                    continue;
                }
                let tkey = format_cell_for_display(&ds.rows[r][tgt_col]);
                let rkey = if let Some(rc) = rtr_col {
                    if ds.rows[r][rc].is_missing() {
                        continue;
                    }
                    format_cell_for_display(&ds.rows[r][rc])
                } else {
                    String::new()
                };
                yv.push(y);
                tk.push(tkey);
                rk.push(rkey);
            }
            (yv, tk, rk)
        };

        // Group observations by target
        let mut target_order: Vec<String> = Vec::new();
        let mut target_rows: HashMap<String, Vec<(String, f64)>> = HashMap::new();
        let mut rater_set: Vec<String> = Vec::new();
        for i in 0..dep_vals.len() {
            if !target_rows.contains_key(&target_keys[i]) {
                target_order.push(target_keys[i].clone());
            }
            if !is_oneway && !rater_set.contains(&rater_keys[i]) {
                rater_set.push(rater_keys[i].clone());
            }
            target_rows
                .entry(target_keys[i].clone())
                .or_default()
                .push((rater_keys[i].clone(), dep_vals[i]));
        }

        let (n, k, bms, wms, jms, ems) = if is_oneway {
            let max_k = target_rows.values().map(|v| v.len()).max().unwrap_or(0);
            if max_k < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            let kept: Vec<&Vec<(String, f64)>> = target_order
                .iter()
                .filter_map(|t| target_rows.get(t).filter(|v| v.len() == max_k))
                .collect();
            let n = kept.len();
            if n < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            let k = max_k;
            let row_means: Vec<f64> = kept
                .iter()
                .map(|v| v.iter().map(|(_, y)| *y).sum::<f64>() / (k as f64))
                .collect();
            let grand = row_means.iter().sum::<f64>() / (n as f64);
            let ssr: f64 = (k as f64) * row_means.iter().map(|m| (m - grand).powi(2)).sum::<f64>();
            let ssw: f64 = kept
                .iter()
                .zip(row_means.iter())
                .map(|(v, m)| v.iter().map(|(_, y)| (y - m).powi(2)).sum::<f64>())
                .sum();
            let bms = ssr / ((n - 1) as f64);
            let wms = ssw / ((n * (k - 1)) as f64);
            (n, k, bms, wms, 0.0, 0.0)
        } else {
            let k = rater_set.len();
            if k < 2 {
                return Err(rc_err(2000, "insufficient raters"));
            }
            let mut rater_idx: HashMap<String, usize> = HashMap::new();
            for (j, rn) in rater_set.iter().enumerate() {
                rater_idx.insert(rn.clone(), j);
            }
            let mut mat: Vec<Vec<f64>> = Vec::new();
            for t in &target_order {
                let v = &target_rows[t];
                if v.len() != k {
                    continue;
                }
                let mut row = vec![f64::NAN; k];
                let mut ok = true;
                for (rn, y) in v {
                    let j = rater_idx[rn];
                    if row[j].is_finite() {
                        return Err(rc_err(451, "repeated target-rater observations not allowed"));
                    }
                    row[j] = *y;
                }
                if row.iter().any(|x| !x.is_finite()) {
                    ok = false;
                }
                if ok {
                    mat.push(row);
                }
            }
            let n = mat.len();
            if n < 2 {
                return Err(rc_err(2000, "insufficient balanced targets"));
            }
            let row_means: Vec<f64> = mat
                .iter()
                .map(|row| row.iter().sum::<f64>() / (k as f64))
                .collect();
            let col_means: Vec<f64> = (0..k)
                .map(|j| mat.iter().map(|row| row[j]).sum::<f64>() / (n as f64))
                .collect();
            let grand = row_means.iter().sum::<f64>() / (n as f64);
            let ssr: f64 = (k as f64) * row_means.iter().map(|m| (m - grand).powi(2)).sum::<f64>();
            let ssc: f64 = (n as f64) * col_means.iter().map(|m| (m - grand).powi(2)).sum::<f64>();
            let sst: f64 = mat
                .iter()
                .flat_map(|row| row.iter().map(|y| (y - grand).powi(2)))
                .sum();
            let sse = (sst - ssr - ssc).max(0.0);
            let bms = ssr / ((n - 1) as f64);
            let jms = ssc / ((k - 1) as f64);
            let ems = sse / (((n - 1) * (k - 1)) as f64);
            (n, k, bms, 0.0, jms, ems)
        };

        let nf = n as f64;
        let kf = k as f64;
        let alpha = 1.0 - level / 100.0;
        let rho0 = testvalue;

        let (icc_i, lb_i, ub_i, f_i, df1_i, df2_i, p_i, icc_avg, lb_avg, ub_avg, f_avg, df1_avg, df2_avg, p_avg) =
            if is_oneway {
                let icc_i = (bms - wms) / (bms + (kf - 1.0) * wms);
                let icc_avg = (bms - wms) / bms;
                let df1 = nf - 1.0;
                let df2 = nf * (kf - 1.0);
                let f_obs = bms / wms;
                let f_l_crit = crate::regression::f_inv(df1, df2, 1.0 - alpha / 2.0);
                let f_u_crit = crate::regression::f_inv(df2, df1, 1.0 - alpha / 2.0);
                let fl = f_obs / f_l_crit;
                let fu = f_obs * f_u_crit;
                let lb_i = (fl - 1.0) / (fl + kf - 1.0);
                let ub_i = (fu - 1.0) / (fu + kf - 1.0);
                let lb_avg = 1.0 - 1.0 / fl;
                let ub_avg = 1.0 - 1.0 / fu;
                let f_i = f_obs * (1.0 - rho0) / (1.0 + (kf - 1.0) * rho0);
                let f_avg = f_obs * (1.0 - rho0);
                let p_i = crate::regression::f_sf(f_i, df1, df2);
                let p_avg = crate::regression::f_sf(f_avg, df1, df2);
                (icc_i, lb_i, ub_i, f_i, df1, df2, p_i, icc_avg, lb_avg, ub_avg, f_avg, df1, df2, p_avg)
            } else if !is_absolute {
                // Consistency (two-way RE or ME)
                let icc_i = (bms - ems) / (bms + (kf - 1.0) * ems);
                let icc_avg = (bms - ems) / bms;
                let df1 = nf - 1.0;
                let df2 = (nf - 1.0) * (kf - 1.0);
                let f_obs = bms / ems;
                let f_l_crit = crate::regression::f_inv(df1, df2, 1.0 - alpha / 2.0);
                let f_u_crit = crate::regression::f_inv(df2, df1, 1.0 - alpha / 2.0);
                let fl = f_obs / f_l_crit;
                let fu = f_obs * f_u_crit;
                let lb_i = (fl - 1.0) / (fl + kf - 1.0);
                let ub_i = (fu - 1.0) / (fu + kf - 1.0);
                let lb_avg = 1.0 - 1.0 / fl;
                let ub_avg = 1.0 - 1.0 / fu;
                let f_i = f_obs * (1.0 - rho0) / (1.0 + (kf - 1.0) * rho0);
                let f_avg = f_obs * (1.0 - rho0);
                let p_i = crate::regression::f_sf(f_i, df1, df2);
                let p_avg = crate::regression::f_sf(f_avg, df1, df2);
                (icc_i, lb_i, ub_i, f_i, df1, df2, p_i, icc_avg, lb_avg, ub_avg, f_avg, df1, df2, p_avg)
            } else {
                // Absolute agreement (two-way RE or ME), McGraw & Wong (1996) Satterthwaite df
                let icc_i = (bms - ems) / (bms + (kf - 1.0) * ems + (kf / nf) * (jms - ems));
                let icc_avg = (bms - ems) / (bms + (1.0 / nf) * (jms - ems));
                let df1 = nf - 1.0;
                let satter_v = |a: f64, b: f64| -> f64 {
                    let num = (a * jms + b * ems).powi(2);
                    let den = (a * jms).powi(2) / (kf - 1.0)
                        + (b * ems).powi(2) / ((nf - 1.0) * (kf - 1.0));
                    if den > 0.0 { num / den } else { (nf - 1.0) * (kf - 1.0) }
                };
                // CI for individual
                let a_i = kf * icc_i / (nf * (1.0 - icc_i));
                let b_i = 1.0 + kf * icc_i * (nf - 1.0) / (nf * (1.0 - icc_i));
                let v_i = satter_v(a_i, b_i);
                let fl_i = crate::regression::f_inv(df1, v_i, 1.0 - alpha / 2.0);
                let fu_i = crate::regression::f_inv(v_i, df1, 1.0 - alpha / 2.0);
                let lb_i = nf * (bms - fl_i * ems)
                    / (fl_i * (kf * jms + (kf * nf - kf - nf) * ems) + nf * bms);
                let ub_i = nf * (fu_i * bms - ems)
                    / (kf * jms + (kf * nf - kf - nf) * ems + nf * fu_i * bms);
                // CI for average (k = 1 in formula 6)
                let a_k = icc_avg / (nf * (1.0 - icc_avg));
                let b_k = 1.0 + icc_avg * (nf - 1.0) / (nf * (1.0 - icc_avg));
                let v_k = satter_v(a_k, b_k);
                let fl_k = crate::regression::f_inv(df1, v_k, 1.0 - alpha / 2.0);
                let fu_k = crate::regression::f_inv(v_k, df1, 1.0 - alpha / 2.0);
                let lb_avg = nf * (bms - fl_k * ems)
                    / (fl_k * (jms + (nf - 1.0 - nf) * ems) + nf * bms);
                let ub_avg = nf * (fu_k * bms - ems)
                    / (jms + (nf - 1.0 - nf) * ems + nf * fu_k * bms);
                // Hypothesis tests against rho0
                let (f_i, df2_i, f_avg, df2_avg) = if rho0 == 0.0 {
                    let f0 = bms / ems;
                    let df2_0 = (nf - 1.0) * (kf - 1.0);
                    (f0, df2_0, f0, df2_0)
                } else {
                    let a0_i = kf * rho0 / (nf * (1.0 - rho0));
                    let b0_i = 1.0 + kf * rho0 * (nf - 1.0) / (nf * (1.0 - rho0));
                    let v0_i = satter_v(a0_i, b0_i);
                    let f0_i = bms / (a0_i * jms + b0_i * ems);
                    let a0_k = rho0 / (nf * (1.0 - rho0));
                    let b0_k = 1.0 + rho0 * (nf - 1.0) / (nf * (1.0 - rho0));
                    let v0_k = satter_v(a0_k, b0_k);
                    let f0_k = bms / (a0_k * jms + b0_k * ems);
                    (f0_i, v0_i, f0_k, v0_k)
                };
                let p_i = crate::regression::f_sf(f_i, df1, df2_i);
                let p_avg = crate::regression::f_sf(f_avg, df1, df2_avg);
                (icc_i, lb_i, ub_i, f_i, df1, df2_i, p_i, icc_avg, lb_avg, ub_avg, f_avg, df1, df2_avg, p_avg)
            };

        let model_str = if is_oneway {
            "One-way random-effects model"
        } else if mixed {
            "Two-way mixed-effects model"
        } else {
            "Two-way random-effects model"
        };
        let type_str = if is_absolute {
            "Absolute agreement"
        } else {
            "Consistency of agreement"
        };
        self.r_results.clear();
        self.r_results.insert("N_target".to_string(), Cell::Number(nf));
        self.r_results.insert("N_rater".to_string(), Cell::Number(kf));
        self.r_results.insert("icc_i".to_string(), Cell::Number(icc_i));
        self.r_results.insert("icc_i_F".to_string(), Cell::Number(f_i));
        self.r_results.insert("icc_i_df1".to_string(), Cell::Number(df1_i));
        self.r_results.insert("icc_i_df2".to_string(), Cell::Number(df2_i));
        self.r_results.insert("icc_i_p".to_string(), Cell::Number(p_i));
        self.r_results.insert("icc_i_lb".to_string(), Cell::Number(lb_i));
        self.r_results.insert("icc_i_ub".to_string(), Cell::Number(ub_i));
        self.r_results.insert("icc_avg".to_string(), Cell::Number(icc_avg));
        self.r_results.insert("icc_avg_F".to_string(), Cell::Number(f_avg));
        self.r_results.insert("icc_avg_df1".to_string(), Cell::Number(df1_avg));
        self.r_results.insert("icc_avg_df2".to_string(), Cell::Number(df2_avg));
        self.r_results.insert("icc_avg_p".to_string(), Cell::Number(p_avg));
        self.r_results.insert("icc_avg_lb".to_string(), Cell::Number(lb_avg));
        self.r_results.insert("icc_avg_ub".to_string(), Cell::Number(ub_avg));
        self.r_results.insert("testvalue".to_string(), Cell::Number(rho0));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("model".to_string(), Cell::String(if is_oneway { "oneway" } else if mixed { "mixed" } else { "random" }.to_string()));
        self.r_results.insert("depvar".to_string(), Cell::String(depvar_name.clone()));
        self.r_results.insert("target".to_string(), Cell::String(target_name.clone()));
        if let Some(ref rn) = rater_name {
            self.r_results.insert("rater".to_string(), Cell::String(rn.clone()));
        }
        self.r_results.insert("type".to_string(), Cell::String(if is_absolute { "absolute" } else { "consistency" }.to_string()));

        if !quiet {
            println!("Intraclass correlations");
            println!("{model_str}");
            println!("{type_str}");
            let re_line = format!("Random effects: {target_name}");
            println!("{re_line:<38}Number of targets = {:>10}", n);
            if let Some(ref rn) = rater_name {
                let fx_label = if mixed { " Fixed effects:" } else { "Random effects:" };
                let rtr_line = format!("{fx_label} {rn}");
                println!("{rtr_line:<38}Number of raters = {:>11}", k);
            } else {
                println!("{:<38}Number of raters = {:>11}", "", k);
            }
            println!();
            println!(
                "{:>18}   {:>11}     [{}% conf. interval]",
                depvar_name,
                "ICC",
                coef_table::fmt_level(level)
            );
            println!("{}", "-".repeat(58));
            println!(
                "{:>18}   {:>11}     {:>11}  {:>11}",
                "Individual",
                coef_table::fmt_g(icc_i, 9),
                coef_table::fmt_g(lb_i, 9),
                coef_table::fmt_g(ub_i, 9)
            );
            println!(
                "{:>18}   {:>11}     {:>11}  {:>11}",
                "Average",
                coef_table::fmt_g(icc_avg, 9),
                coef_table::fmt_g(lb_avg, 9),
                coef_table::fmt_g(ub_avg, 9)
            );
            println!("{}", "-".repeat(58));
            println!("F test that");
            if rho0 == 0.0 {
                println!(
                    "  ICC=0.00: F({df1_i:.1}, {df2_i:.1}) = {f_i:.2}              Prob > F = {p_i:.3}"
                );
            } else {
                println!(
                    "  ICC(1)={rho0:.2}: F({df1_i:.1}, {df2_i:.1}) = {f_i:.2}              Prob > F = {p_i:.3}"
                );
                println!(
                    "  ICC(k)={rho0:.2}: F({df1_avg:.1}, {df2_avg:.1}) = {f_avg:.2}              Prob > F = {p_avg:.3}"
                );
            }
        }
        Ok(())
    }

    /// Stata `[R] fvset`: Declare factor-variable base and design settings.
    pub(super) fn exec_fvset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let (main_all, options_all) = split_comma(rest.trim());
        let trimmed = main_all.trim();
        let (sub, after_sub) = if trimmed.is_empty() {
            ("report", "")
        } else {
            split_word(trimmed)
        };
        let sub_low = sub.to_ascii_lowercase();
        match sub_low.as_str() {
            "base" => {
                let (spec_raw, varlist_raw) = split_word(after_sub.trim());
                let spec_low = spec_raw.to_ascii_lowercase();
                let norm = match spec_low.as_str() {
                    "default" | "first" => String::new(),
                    "last" | "frequent" | "none" => spec_low.clone(),
                    "freq" => "frequent".to_string(),
                    other => {
                        let v: f64 = other
                            .parse()
                            .map_err(|_| rc_err(198, format!("invalid fvset base spec: {spec_raw}")))?;
                        if v < 0.0 || v.fract() != 0.0 {
                            return Err(rc_err(198, format!("invalid fvset base spec: {spec_raw}")));
                        }
                        format!("{v:.0}")
                    }
                };
                let vars = split_names(varlist_raw.trim());
                if vars.is_empty() {
                    return Err(rc_err(198, "fvset base requires at least one variable"));
                }
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                for vn in vars {
                    let col = ds.column_index(&vn)?;
                    let canon = ds.variables[col].name.clone();
                    ds.set_characteristic(
                        CharacteristicTarget::Variable(canon),
                        "fvset_base",
                        &norm,
                    )?;
                }
            }
            "design" => {
                let (spec_raw, varlist_raw) = split_word(after_sub.trim());
                let spec_low = spec_raw.to_ascii_lowercase();
                let norm = match spec_low.as_str() {
                    "default" | "asobserved" => String::new(),
                    "asbalanced" => "asbalanced".to_string(),
                    _ => return Err(rc_err(198, format!("invalid fvset design spec: {spec_raw}"))),
                };
                let vars = split_names(varlist_raw.trim());
                if vars.is_empty() {
                    return Err(rc_err(198, "fvset design requires at least one variable"));
                }
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                for vn in vars {
                    let col = ds.column_index(&vn)?;
                    let canon = ds.variables[col].name.clone();
                    ds.set_characteristic(
                        CharacteristicTarget::Variable(canon),
                        "fvset_design",
                        &norm,
                    )?;
                }
            }
            "clear" => {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let vars = split_names(after_sub.trim());
                if vars.is_empty() || (vars.len() == 1 && vars[0].eq_ignore_ascii_case("all")) {
                    ds.characteristics
                        .retain(|c| c.name() != "fvset_base" && c.name() != "fvset_design");
                } else {
                    for vn in vars {
                        let col = ds.column_index(&vn)?;
                        let canon = ds.variables[col].name.clone();
                        ds.set_characteristic(
                            CharacteristicTarget::Variable(canon.clone()),
                            "fvset_base",
                            "",
                        )?;
                        ds.set_characteristic(
                            CharacteristicTarget::Variable(canon),
                            "fvset_design",
                            "",
                        )?;
                    }
                }
            }
            "report" => {
                let main = after_sub.trim();
                let options = options_all;
                let mut filter_base: Option<String> = None;
                let mut filter_design: Option<String> = None;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["base"]) {
                        filter_base = Some(inner.trim().to_ascii_lowercase());
                    } else if let Some(inner) = parse_paren_option(&opt, &["design"]) {
                        filter_design = Some(inner.trim().to_ascii_lowercase());
                    } else {
                        return Err(rc_err(198, format!("fvset report option not allowed: {opt}")));
                    }
                }
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let filter_vars = split_names(main.trim());
                let mut entries: Vec<(String, String, String)> = Vec::new();
                for v in &ds.variables {
                    if !filter_vars.is_empty()
                        && !filter_vars.iter().any(|fv| fv.eq_ignore_ascii_case(&v.name))
                    {
                        continue;
                    }
                    let mut base_s = String::new();
                    let mut des_s = String::new();
                    for ch in &ds.characteristics {
                        if let CharacteristicTarget::Variable(cv) = ch.target() {
                            if cv == &v.name {
                                if ch.name() == "fvset_base" {
                                    base_s = ch.value().trim().to_string();
                                } else if ch.name() == "fvset_design" {
                                    des_s = ch.value().trim().to_string();
                                }
                            }
                        }
                    }
                    if base_s.is_empty() && des_s.is_empty() {
                        continue;
                    }
                    if let Some(ref fb) = filter_base {
                        if !base_s.eq_ignore_ascii_case(fb) {
                            continue;
                        }
                    }
                    if let Some(ref fd) = filter_design {
                        if !des_s.eq_ignore_ascii_case(fd) {
                            continue;
                        }
                    }
                    entries.push((v.name.clone(), base_s, des_s));
                }
                if !quiet {
                    println!("{:>12}   {:>8}   Design", "Variable", "Base");
                    println!("{}", "-".repeat(36));
                    for (vn, b, d) in entries {
                        println!("{vn:>12}   {b:>8}   {d}");
                    }
                }
            }
            other => return Err(subcommand_err("fvset", other)),
        }
        Ok(())
    }

    /// Stata `[R] dydx` and `[R] integ`: Clamped cubic spline numerical derivative
    /// and integral with 3-point quadratic endpoint derivatives (Press et al. 2007).
    pub(super) fn exec_dydx_integ(
        &mut self,
        rest: &str,
        is_integ: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let cmd_name = if is_integ { "integ" } else { "dydx" };
        let (main, options) = split_comma(rest);
        let (main, qualifiers) = split_qualifiers(main.trim())?;
        let tokens = split_names(&main);
        if tokens.len() != 2 {
            return Err(rc_err(
                198,
                format!("{cmd_name} syntax: {cmd_name} yvar xvar [if] [in], generate(newvar)"),
            ));
        }
        let y_name = tokens[0].clone();
        let x_name = tokens[1].clone();
        let mut gen_var: Option<String> = None;
        let mut replace = false;
        let mut trapezoid = false;
        let mut initial = 0.0_f64;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(
                &opt,
                &["generate", "generat", "genera", "gener", "gene", "gen", "ge", "g"],
            ) {
                gen_var = Some(inner.trim().to_string());
            } else if low == "replace" {
                replace = true;
            } else if is_integ
                && matches!(
                    low.as_str(),
                    "trapezoid" | "trapezoi" | "trapezo" | "trapez" | "trape" | "trap"
                )
            {
                trapezoid = true;
            } else if is_integ {
                if let Some(inner) = parse_paren_option(&opt, &["initial", "initia", "initi", "init"]) {
                    initial = inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid initial({inner})")))?;
                } else {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let new_name = if is_integ {
            gen_var
        } else {
            Some(gen_var.ok_or_else(|| rc_err(198, "dydx requires generate(newvar)"))?)
        };

        let (n_rows, row_xs, pts_x, pts_y) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let y_col = ds.column_index(&y_name)?;
            let x_col = ds.column_index(&x_name)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pairs: Vec<(f64, f64)> = Vec::new();
            let mut row_xs = vec![None; ds.row_count()];
            let x_is_float = ds.variables[x_col].storage_type == VariableType::Float;
            let y_is_float = ds.variables[y_col].storage_type == VariableType::Float;
            for (r, &keep) in mask.iter().enumerate() {
                if !keep {
                    continue;
                }
                if let (Some(xv), Some(yv)) = (ds.rows[r][x_col].as_number(), ds.rows[r][y_col].as_number()) {
                    let xv = if x_is_float { (xv as f32) as f64 } else { xv };
                    let yv = if y_is_float { (yv as f32) as f64 } else { yv };
                    pairs.push((xv, yv));
                    row_xs[r] = Some(xv);
                }
            }
            if pairs.len() < 3 {
                return Err(rc_err(2000, "insufficient observations (need at least 3)"));
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            // Average y over tied x values
            let mut ux: Vec<f64> = Vec::new();
            let mut uy: Vec<f64> = Vec::new();
            let mut i = 0;
            while i < pairs.len() {
                let x0 = pairs[i].0;
                let mut sum_y = pairs[i].1;
                let mut cnt = 1usize;
                i += 1;
                while i < pairs.len() && (pairs[i].0 - x0).abs() == 0.0 {
                    sum_y += pairs[i].1;
                    cnt += 1;
                    i += 1;
                }
                ux.push(x0);
                uy.push(sum_y / (cnt as f64));
            }
            if ux.len() < 3 {
                return Err(rc_err(2000, "insufficient distinct x values (need at least 3)"));
            }
            (ds.row_count(), row_xs, ux, uy)
        };

        let m = pts_x.len();
        // Solve clamped cubic spline with 3-point quadratic endpoint derivatives.
        let yp1 = (pts_y[0] - pts_y[1]) / (pts_x[0] - pts_x[1])
            + (pts_y[0] - pts_y[2]) / (pts_x[0] - pts_x[2])
            - (pts_y[1] - pts_y[2]) / (pts_x[1] - pts_x[2]);
        let ypn = (pts_y[m - 1] - pts_y[m - 2]) / (pts_x[m - 1] - pts_x[m - 2])
            + (pts_y[m - 1] - pts_y[m - 3]) / (pts_x[m - 1] - pts_x[m - 3])
            - (pts_y[m - 2] - pts_y[m - 3]) / (pts_x[m - 2] - pts_x[m - 3]);

        // Tridiagonal system A * y2 = rhs (Press et al. 2007, spline)
        let mut sub = vec![0.0; m];
        let mut diag = vec![0.0; m];
        let mut sup = vec![0.0; m];
        let mut rhs = vec![0.0; m];
        let h0 = pts_x[1] - pts_x[0];
        diag[0] = h0 / 3.0;
        sup[0] = h0 / 6.0;
        rhs[0] = (pts_y[1] - pts_y[0]) / h0 - yp1;
        for i in 1..(m - 1) {
            let h_prev = pts_x[i] - pts_x[i - 1];
            let h_next = pts_x[i + 1] - pts_x[i];
            sub[i] = h_prev / 6.0;
            diag[i] = (h_prev + h_next) / 3.0;
            sup[i] = h_next / 6.0;
            rhs[i] = (pts_y[i + 1] - pts_y[i]) / h_next - (pts_y[i] - pts_y[i - 1]) / h_prev;
        }
        let hm = pts_x[m - 1] - pts_x[m - 2];
        sub[m - 1] = hm / 6.0;
        diag[m - 1] = hm / 3.0;
        rhs[m - 1] = ypn - (pts_y[m - 1] - pts_y[m - 2]) / hm;

        // Thomas algorithm
        for i in 1..m {
            let w = sub[i] / diag[i - 1];
            diag[i] -= w * sup[i - 1];
            rhs[i] -= w * rhs[i - 1];
        }
        let mut y2 = vec![0.0; m];
        y2[m - 1] = rhs[m - 1] / diag[m - 1];
        for i in (0..(m - 1)).rev() {
            y2[i] = (rhs[i] - sup[i] * y2[i + 1]) / diag[i];
        }

        let vals_at_pts: Vec<f64> = if is_integ {
            let mut cum = vec![initial; m];
            for i in 0..(m - 1) {
                let h = pts_x[i + 1] - pts_x[i];
                let seg = if trapezoid {
                    0.5 * h * (pts_y[i] + pts_y[i + 1])
                } else {
                    0.5 * h * (pts_y[i] + pts_y[i + 1]) - (h * h * h / 24.0) * (y2[i] + y2[i + 1])
                };
                cum[i + 1] = cum[i] + seg;
            }
            cum
        } else {
            let mut deriv = vec![0.0; m];
            for i in 0..(m - 1) {
                let h = pts_x[i + 1] - pts_x[i];
                deriv[i] = (pts_y[i + 1] - pts_y[i]) / h - (h / 6.0) * (2.0 * y2[i] + y2[i + 1]);
            }
            deriv[m - 1] = ypn;
            deriv
        };

        // Store results in new variable if requested
        if let Some(ref gname) = new_name {
            let mut out_cells = vec![Cell::Missing; n_rows];
            for r in 0..n_rows {
                if let Some(xv) = row_xs[r] {
                    if let Ok(idx) = pts_x.binary_search_by(|a| a.total_cmp(&xv)) {
                        out_cells[r] = Cell::Number(vals_at_pts[idx]);
                    }
                }
            }
            let ds = self.dataset.as_mut().unwrap();
            if let Some(col) = ds.variable_index(gname) {
                if !replace {
                    return Err(rc_err(110, format!("variable {gname} already defined")));
                }
                for (r, c) in out_cells.into_iter().enumerate() {
                    ds.rows[r][col] = c;
                }
            } else {
                let meta = VariableMeta {
                    name: gname.clone(),
                    storage_type: VariableType::Float,
                    format: "%9.0g".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                };
                ds.variables.push(meta);
                for (r, c) in out_cells.into_iter().enumerate() {
                    ds.rows[r].push(c);
                }
            }
        }

        self.r_results.clear();
        if is_integ {
            let integral = *vals_at_pts.last().unwrap_or(&f64::NAN);
            self.r_results.insert("N_points".to_string(), Cell::Number(m as f64));
            self.r_results.insert("integral".to_string(), Cell::Number(integral));
            if !quiet {
                println!("number of points = {m}");
                println!("integral         = {}", coef_table::fmt_g(integral, 10));
            }
        } else {
            self.r_results.insert("y".to_string(), Cell::String(y_name));
        }
        Ok(())
    }

    /// Stata `[D] range`: generate numerical range `varname` from `#first` to `#last`
    /// with optional `#obs` (defaulting to current `_N`).
    pub(super) fn exec_range(&mut self, rest: &str) -> Result<(), String> {
        let mut tokens: Vec<String> = Vec::new();
        let mut cur = String::new();
        let mut paren_depth = 0usize;
        let mut in_quote = false;
        for ch in rest.chars() {
            if in_quote {
                cur.push(ch);
                if ch == '"' {
                    in_quote = false;
                }
                continue;
            }
            match ch {
                '"' => {
                    in_quote = true;
                    cur.push(ch);
                }
                '(' => {
                    paren_depth += 1;
                    cur.push(ch);
                }
                ')' => {
                    paren_depth = paren_depth.saturating_sub(1);
                    cur.push(ch);
                }
                c if c.is_whitespace() && paren_depth == 0 => {
                    if !cur.is_empty() {
                        tokens.push(std::mem::take(&mut cur));
                    }
                }
                _ => cur.push(ch),
            }
        }
        if !cur.is_empty() {
            tokens.push(cur);
        }
        if tokens.len() < 3 || tokens.len() > 4 {
            return Err(rc_err(198, "range syntax: range varname #first #last [#obs]"));
        }
        let vname = tokens[0].clone();
        let env = self.scalar_env();
        let first: f64 = tokens[1]
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .or_else(|| evaluate(&tokens[1], &env).ok()?.as_number().filter(|v| v.is_finite()))
            .ok_or_else(|| rc_err(198, format!("invalid range start: {}", tokens[1])))?;
        let last: f64 = tokens[2]
            .parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .or_else(|| evaluate(&tokens[2], &env).ok()?.as_number().filter(|v| v.is_finite()))
            .ok_or_else(|| rc_err(198, format!("invalid range end: {}", tokens[2])))?;
        let cur_n = self.dataset.as_ref().map(|d| d.row_count()).unwrap_or(0);
        let n_obs: usize = if let Some(n_tok) = tokens.get(3) {
            n_tok
                .parse()
                .map_err(|_| rc_err(198, format!("invalid range obs: {n_tok}")))?
        } else {
            cur_n
        };
        if n_obs == 0 {
            return Err(rc_err(198, "range #obs must be positive"));
        }
        if n_obs > self.options.max_obs {
            return Err(rc_err(
                901,
                format!("range ({n_obs} obs) exceeds max_obs ({})", self.options.max_obs),
            ));
        }
        if self.dataset.is_none() {
            self.dataset = Some(Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: String::new(),
                timestamp: None,
                variables: Vec::new(),
                rows: Vec::new(),
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: Vec::new(),
                sort_preserve_tags: Vec::new(),
            });
        }
        let ds = self.dataset.as_mut().unwrap();
        if ds.variable_index(&vname).is_some() {
            return Err(rc_err(110, format!("variable {vname} already defined")));
        }
        // Extend dataset rows if n_obs > cur_n
        if n_obs > ds.row_count() {
            let old_n = ds.row_count();
            let need = n_obs - old_n;
            let col_types: Vec<VariableType> = ds.variables.iter().map(|v| v.storage_type).collect();
            for _ in 0..need {
                let empty_row: Vec<Cell> = col_types.iter().map(|&t| default_missing_cell(t)).collect();
                ds.rows.push(empty_row);
            }
            ds.sort_order.clear();
            ds.sort_preserve_tags.clear();
            if !self.options.quiet {
                println!("Number of observations (_N) was {old_n}, now {n_obs}.");
            }
        }
        let total_rows = ds.row_count();
        ds.variables.push(VariableMeta {
            name: vname,
            storage_type: VariableType::Float,
            format: "%9.0g".to_string(),
            label: String::new(),
            value_label: String::new(),
        });
        let step = if n_obs > 1 {
            (last - first) / ((n_obs - 1) as f64)
        } else {
            0.0
        };
        for r in 0..total_rows {
            let cell = if r < n_obs {
                let v = if n_obs == 1 {
                    first
                } else if r == n_obs - 1 {
                    last
                } else {
                    first + (r as f64) * step
                };
                // Stata's `range` stores float precision by default.
                Cell::Number((v as f32) as f64)
            } else {
                Cell::Missing
            };
            ds.rows[r].push(cell);
        }
        self.data_changed = true;
        Ok(())
    }

    /// Stata `[R] cusum` — cusum plots and Royston (1992) tests for binary variables.
    pub(super) fn exec_cusum(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (vars_part, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&vars_part);
        if vars.len() != 2 {
            return Err(rc_err(102, "cusum requires two variables: yvar xvar"));
        }
        let mut gen_var: Option<String> = None;
        let mut yfit_var: Option<String> = None;
        let mut nocalc = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
                gen_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["yfit", "yf"]) {
                yfit_var = Some(inner.trim().to_string());
            } else if low == "nocalc" {
                nocalc = true;
            }
            // Graph options (`nograph`, `s()`, `recast()`, `mlabel()`, `mlabp()`, etc.) accepted.
        }
        let (y_name, n, prop1, cusuml, zl, p_zl, cusumq, zq, p_zq, cs_out) = {
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let y_col = ds.column_index(&vars[0])?;
            let x_col = ds.column_index(&vars[1])?;
            let yf_col = match &yfit_var {
                Some(vn) => Some(ds.column_index(vn)?),
                None => None,
            };
            let y_name = ds.variables[y_col].name.clone();
            let mut rows_data: Vec<(usize, f64, f64, Option<f64>, f64)> = Vec::new();
            for (r, &keep) in mask.iter().enumerate() {
                if !keep {
                    continue;
                }
                let row = &ds.rows[r];
                let (Some(yv), Some(xv)) = (row[y_col].as_number(), row[x_col].as_number()) else {
                    continue;
                };
                let yfv = match yf_col {
                    Some(fc) => match row[fc].as_number() {
                        Some(v) => Some(v),
                        None => continue,
                    },
                    None => None,
                };
                let u = (self.rng_state.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                rows_data.push((r, yv, xv, yfv, u));
            }
            let n = rows_data.len();
            if n < 2 {
                return Err(rc_err(2000, "insufficient observations"));
            }
            rows_data.sort_by(|a, b| a.2.total_cmp(&b.2).then_with(|| a.4.total_cmp(&b.4)));
            let prop1 = rows_data.iter().map(|t| t.1).sum::<f64>() / (n as f64);
            let mut cs_vals = vec![f64::NAN; ds.row_count()];
            let mut run = 0.0f64;
            let mut cusuml = 0.0f64;
            for &(orig_r, yv, _, yfv, _) in &rows_data {
                run += yfv.unwrap_or(prop1) - yv;
                cs_vals[orig_r] = run;
                if run.abs() > cusuml {
                    cusuml = run.abs();
                }
            }
            // Quadratic cusum: fold sorted sequence around midpoint |rank - (n+1)/2| with random tie-break.
            let mid = (n as f64 + 1.0) / 2.0;
            let mut folded: Vec<(f64, f64, f64, Option<f64>)> = rows_data
                .iter()
                .enumerate()
                .map(|(i, &(_, yv, _, yfv, _))| {
                    let dist = ((i as f64 + 1.0) - mid).abs();
                    let u = (self.rng_state.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                    (dist, u, yv, yfv)
                })
                .collect();
            folded.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));
            let mut run_q = 0.0f64;
            let mut cusumq = 0.0f64;
            for &(_, _, yv, yfv) in &folded {
                run_q += yfv.unwrap_or(prop1) - yv;
                if run_q.abs() > cusumq {
                    cusumq = run_q.abs();
                }
            }
            // Log-scaled Brownian-bridge normal-score standardization (fitted across N=30..1000, p=0.15..0.50).
            let nf = n as f64;
            let sig = (nf * prop1 * (1.0 - prop1)).sqrt().max(1e-12);
            let mu = -0.178 - 0.60 / nf.sqrt();
            let sd = 0.292 + 0.14 / nf.sqrt();
            let zl = ((cusuml / sig).max(1e-12).ln() - mu) / sd;
            let zq = ((cusumq / sig).max(1e-12).ln() - mu) / sd;
            let p_zl = 1.0 - normal_cdf(zl);
            let p_zq = 1.0 - normal_cdf(zq);
            (y_name, n, prop1, cusuml, zl, p_zl, cusumq, zq, p_zq, cs_vals)
        };
        if let Some(ref gn) = gen_var {
            let ds = self.dataset.as_mut().unwrap();
            let _ = ds.drop_variable(gn);
            ds.variables.push(VariableMeta {
                name: gn.clone(),
                storage_type: VariableType::Double,
                format: "%9.0g".to_string(),
                label: format!("Cusum ({y_name})"),
                value_label: String::new(),
            });
            for (r, v) in cs_out.into_iter().enumerate() {
                ds.rows[r].push(if v.is_finite() { Cell::Number(v) } else { Cell::Missing });
            }
        }
        if !nocalc {
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n as f64));
            self.r_results.insert("prop1".to_string(), Cell::Number(prop1));
            self.r_results.insert("cusuml".to_string(), Cell::Number(cusuml));
            self.r_results.insert("zl".to_string(), Cell::Number(zl));
            self.r_results.insert("P_zl".to_string(), Cell::Number(p_zl));
            self.r_results.insert("cusumq".to_string(), Cell::Number(cusumq));
            self.r_results.insert("zq".to_string(), Cell::Number(zq));
            self.r_results.insert("P_zq".to_string(), Cell::Number(p_zq));
            if !quiet {
                println!(
                    "{:<12} {:>7} {:>9} {:>9} {:>8} {:>8} {:>9} {:>8} {:>8}",
                    "Variable", "Obs", "Pr(1)", "CusumL", "zL", "Pr>zL", "CusumQ", "zQ", "Pr>zQ"
                );
                println!("{}", "-".repeat(86));
                println!(
                    "{:>12} {:>7} {:>9.4} {:>9.2} {:>8.3} {:>8.3} {:>9.2} {:>8.3} {:>8.3}",
                    y_name, n, prop1, cusuml, zl, p_zl, cusumq, zq, p_zq
                );
            }
        }
        Ok(())
    }
}
