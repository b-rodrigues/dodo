//! Clean-room implementations of Stata 19 Base Reference Manual commands:
//! `ameans`, `bitest`/`bitesti`, `brier`, and `centile`.

use super::*;
use crate::errors::rc_err;
use crate::regression::{
    ln_gamma, ncf_cdf, normal_cdf, normal_inv_cdf, npnf, npnt, reg_incomplete_beta, t_inv_two_sided,
};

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

    /// `[R] dstdize charvar popvar stratavars [if] [in], by(groupvars) [using(file) base(#|str) level(#)]`
    pub(super) fn exec_dstdize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut by_vars: Vec<String> = Vec::new();
        let mut using_file: Option<String> = None;
        let mut level = self.default_level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(inner.trim());
            } else if let Some(inner) = parse_paren_option(&opt, &["using", "usin", "usi", "us", "u"]) {
                using_file = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if low == "print" || low == "nores" || parse_paren_option(&opt, &["format", "saving", "base"]).is_some() {
                // optional formatting/persistence flags
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if by_vars.is_empty() {
            return Err(rc_err(198, "dstdize requires by(groupvars)"));
        }
        let (vars_part, qualifiers) = split_qualifiers(main.trim())?;
        let names = split_names(vars_part.trim());
        if names.len() < 3 {
            return Err(rc_err(198, "dstdize requires charvar popvar stratavars"));
        }
        let char_name = &names[0];
        let pop_name = &names[1];
        let strata_name = &names[2];
        let by_name = &by_vars[0];

        // Load standard population distribution from using(filename) or pooled dataset.
        let std_weights: Vec<(String, String, f64)> = if let Some(ref ufile) = using_file {
            let mut path = self.resolve_path(ufile)?;
            if !path.exists() && path.extension().is_none() {
                path.set_extension("dta");
            }
            let std_ds = Dataset::from_dta(&path)?;
            let spop_col = std_ds.column_index(pop_name)?;
            let sstr_col = std_ds.column_index(strata_name)?;
            let mut raw = Vec::new();
            let mut total = 0.0;
            for r in 0..std_ds.row_count() {
                let Some(pv) = std_ds.rows[r][spop_col].as_number() else {
                    continue;
                };
                if !pv.is_finite() || pv < 0.0 {
                    continue;
                }
                let cell = &std_ds.rows[r][sstr_col];
                let key = match cell {
                    Cell::Number(v) => coef_table::fmt_g(*v, 10),
                    Cell::String(s) => s.clone(),
                    _ => continue,
                };
                let label = cell
                    .as_number()
                    .and_then(|v| value_label_text(&std_ds, sstr_col, v))
                    .unwrap_or_else(|| key.clone());
                total += pv;
                raw.push((key, label, pv));
            }
            raw.into_iter()
                .map(|(k, l, pv)| (k, l, if total > 0.0 { pv / total } else { 0.0 }))
                .collect()
        } else {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let pop_col = ds.column_index(pop_name)?;
            let str_col = ds.column_index(strata_name)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut map: std::collections::BTreeMap<String, (String, f64)> = std::collections::BTreeMap::new();
            let mut total = 0.0;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(pv) = ds.rows[r][pop_col].as_number() else {
                    continue;
                };
                let cell = &ds.rows[r][str_col];
                let key = match cell {
                    Cell::Number(v) => coef_table::fmt_g(*v, 10),
                    Cell::String(s) => s.clone(),
                    _ => continue,
                };
                let label = cell
                    .as_number()
                    .and_then(|v| value_label_text(ds, str_col, v))
                    .unwrap_or_else(|| key.clone());
                total += pv;
                let entry = map.entry(key).or_insert((label, 0.0));
                entry.1 += pv;
            }
            map.into_iter()
                .map(|(k, (l, pv))| (k, l, if total > 0.0 { pv / total } else { 0.0 }))
                .collect()
        };

        let std_map: HashMap<String, f64> = std_weights.iter().map(|(k, _, w)| (k.clone(), *w)).collect();
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let char_col = ds.column_index(char_name)?;
        let pop_col = ds.column_index(pop_name)?;
        let str_col = ds.column_index(strata_name)?;
        let by_col = ds.column_index(by_name)?;
        let mask = self.selected_mask(ds, &qualifiers)?;

        // Group rows by by_var in sorted order.
        let mut groups: std::collections::BTreeMap<String, Vec<usize>> = std::collections::BTreeMap::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let gkey = match &ds.rows[r][by_col] {
                Cell::String(s) => s.clone(),
                Cell::Number(v) => value_label_text(ds, by_col, *v)
                    .unwrap_or_else(|| coef_table::fmt_g(*v, 10)),
                _ => continue,
            };
            groups.entry(gkey).or_default().push(r);
        }

        let z_crit = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let mut summary_rows: Vec<(String, f64, f64, f64, f64, f64)> = Vec::new();
        if !quiet {
            println!("Direct standardization");
        }
        for (gname, rows) in &groups {
            // Aggregate cases and pop per stratum
            let mut strata_agg: std::collections::BTreeMap<String, (String, f64, f64)> =
                std::collections::BTreeMap::new();
            let mut total_pop = 0.0;
            let mut total_cases = 0.0;
            for &r in rows {
                let (Some(cases), Some(pop)) =
                    (ds.rows[r][char_col].as_number(), ds.rows[r][pop_col].as_number())
                else {
                    continue;
                };
                if !cases.is_finite() || !pop.is_finite() || pop <= 0.0 {
                    continue;
                }
                let cell = &ds.rows[r][str_col];
                let key = match cell {
                    Cell::Number(v) => coef_table::fmt_g(*v, 10),
                    Cell::String(s) => s.clone(),
                    _ => continue,
                };
                let label = cell
                    .as_number()
                    .and_then(|v| value_label_text(ds, str_col, v))
                    .unwrap_or_else(|| key.clone());
                total_pop += pop;
                total_cases += cases;
                let e = strata_agg.entry(key).or_insert((label, 0.0, 0.0));
                e.1 += cases;
                e.2 += pop;
            }
            let crude = if total_pop > 0.0 { total_cases / total_pop } else { f64::NAN };
            let mut adj = 0.0;
            let mut var_adj = 0.0;
            if !quiet {
                println!("\n-> {by_name} = {gname}");
                println!("   Stratum       Pop.    Cases     Dist.     Rate     Std.   Adj. rate");
            }
            for (skey, (label, cases, pop)) in &strata_agg {
                let dist = if total_pop > 0.0 { pop / total_pop } else { 0.0 };
                let rate = if *pop > 0.0 { cases / pop } else { 0.0 };
                let w = *std_map.get(skey).unwrap_or(&0.0);
                let contrib = w * rate;
                adj += contrib;
                if *pop > 0.0 {
                    var_adj += w * w * rate * (1.0 - rate) / pop;
                }
                if !quiet {
                    println!(
                        "{:>10} {:>10} {:>8} {:>9.3} {:>8.4} {:>8.3} {:>10.4}",
                        label,
                        fmt_commas_fixed(*pop, 0),
                        fmt_commas_fixed(*cases, 0),
                        dist,
                        rate,
                        w,
                        contrib
                    );
                }
            }
            let se = var_adj.sqrt();
            let lb = adj - z_crit * se;
            let ub = adj + z_crit * se;
            let adj_cases = adj * total_pop;
            if !quiet {
                println!(
                    "    Total: {:>10} {:>8}",
                    fmt_commas_fixed(total_pop, 0),
                    fmt_commas_fixed(total_cases, 0)
                );
                println!("    Adjusted cases = {}", fmt_commas_fixed(adj_cases, 1));
                println!("    Crude rate =     {crude:.4}");
                println!("    Adjusted rate =  {adj:.4}");
                println!("    {level:.0}% conf. interval: [{lb:.4}, {ub:.4}]");
            }
            summary_rows.push((gname.clone(), total_pop, crude, adj, lb, ub));
        }

        if !quiet {
            println!("\nSummary of study populations");
            println!(
                "  {:>12} {:>12} {:>10} {:>10} {:>10} {:>10}",
                by_name, "N", "Crude", "Adjusted", "LB", "UB"
            );
            for (gname, pop, crude, adj, lb, ub) in &summary_rows {
                println!(
                    "  {:>12} {:>12} {:>10.6} {:>10.6} {:>10.6} {:>10.6}",
                    gname,
                    fmt_commas_fixed(*pop, 0),
                    crude,
                    adj,
                    lb,
                    ub
                );
            }
        }
        Ok(())
    }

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
        let inv_sd = |al: f64| -> f64 {
            let bl = m1 - al;
            let cl = n1 - al;
            let dl = m0 - cl;
            (1.0 / al + 1.0 / bl + 1.0 / cl + 1.0 / dl).sqrt()
        };
        let lo_lim = (n1 - m0).max(0.0);
        let hi_lim = m1.min(n1);
        let lb_a = {
            let mut lo = lo_lim + 1e-12;
            let mut hi = a;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let f = mid - a + z / inv_sd(mid);
                if f < 0.0 { lo = mid; } else { hi = mid; }
            }
            0.5 * (lo + hi)
        };
        let ub_a = {
            let mut lo = a;
            let mut hi = hi_lim - 1e-12;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let f = mid - a - z / inv_sd(mid);
                if f < 0.0 { lo = mid; } else { hi = mid; }
            }
            0.5 * (lo + hi)
        };
        let to_or = |al: f64| (al * (m0 - n1 + al)) / ((m1 - al) * (n1 - al));
        (to_or(lb_a).max(0.0), to_or(ub_a).max(0.0))
    }

    fn woolf_or_ci(a: f64, b: f64, c: f64, d: f64, level: f64) -> (f64, f64) {
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let or = (a * d) / (b * c);
        let se = (1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d).sqrt();
        ((or.ln() - z * se).exp(), (or.ln() + z * se).exp())
    }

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
                let afe = 1.0 - 1.0 / irr;
                let lb_afe = if lb_irr > 0.0 { 1.0 - 1.0 / lb_irr } else { f64::NEG_INFINITY };
                let ub_afe = if ub_irr.is_finite() { 1.0 - 1.0 / ub_irr } else { 1.0 };
                let afp = afe * (a / cases_tot);
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  (exact)",
                    "Attr. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(lb_afe, 9),
                    coef_table::fmt_g(ub_afe, 9)
                );
                println!("{:>18}   {:>11}", "Attr. frac. pop", coef_table::fmt_g(afp, 9));
            } else {
                let pfe = 1.0 - irr;
                let lb_pfe = 1.0 - ub_irr;
                let ub_pfe = 1.0 - lb_irr;
                let pfp = pfe * (t1 / t_tot);
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  (exact)",
                    "Prev. frac. ex.",
                    coef_table::fmt_g(pfe, 9),
                    coef_table::fmt_g(lb_pfe, 9),
                    coef_table::fmt_g(ub_pfe, 9)
                );
                println!("{:>18}   {:>11}", "Prev. frac. pop", coef_table::fmt_g(pfp, 9));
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
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("exact") {
                exact = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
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
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut strata_map: std::collections::BTreeMap<i64, (String, f64, f64, f64, f64)> =
                std::collections::BTreeMap::new();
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
                            (lbl, 0.0, 0.0, 0.0, 0.0)
                        });
                        if is_exp { entry.1 += w * yv; entry.3 += w * tv; } else { entry.2 += w * yv; entry.4 += w * tv; }
                    }
                }
            }
            (at, bt, t1t, t0t, strata_map)
        };
        if by_var.is_none() {
            return self.run_iri_core(a_tot, b_tot, t1_tot, t0_tot, exact, level, quiet);
        }
        let z = normal_inv_cdf(1.0 - (100.0 - level) / 200.0);
        let mut mh_num = 0.0;
        let mut mh_den = 0.0;
        let mut mh_var_num = 0.0;
        if !quiet {
            println!("Stratified incidence-rate analysis");
            println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "IRR", &format!("[{level:.0}% conf."), "interval]", "M-H weight");
        }
        for (_, (lbl, a, b, t1, t0)) in &strata {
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
            if !quiet {
                println!(
                    "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}  (exact)",
                    coef_table::fmt_g(irr_s, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                    coef_table::fmt_g(w_mh, 9)
                );
            }
        }
        let irr_crude = (a_tot / t1_tot) / (b_tot / t0_tot);
        let (plc, phc) = Self::exact_binom_ci(a_tot, a_tot + b_tot, level);
        let rtc = t1_tot / t0_tot;
        let lb_crude = (plc / (1.0 - plc)) / rtc;
        let ub_crude = (phc / (1.0 - phc)) / rtc;
        let irr_mh = mh_num / mh_den;
        let se_log_mh = (mh_var_num / (mh_num * mh_den)).sqrt();
        let lb_mh = (irr_mh.ln() - z * se_log_mh).exp();
        let ub_mh = (irr_mh.ln() + z * se_log_mh).exp();
        // M-H homogeneity test
        let mut chi2_hom = 0.0;
        for (_, (_, a, b, t1, t0)) in &strata {
            let m = a + b;
            let e1 = m * t1 / (t1 + t0);
            let num_s = a * t0 - b * t1 * irr_mh;
            let den_s = (t1 + t0) * t1 * t0 * m * irr_mh / (t1 + t0);
            let _ = e1;
            if den_s > 0.0 {
                chi2_hom += (num_s * num_s) / ((t1 + t0) * m * t1 * t0 * irr_mh / (t1 + t0));
            }
        }
        let df_hom = strata.len().saturating_sub(1);
        // Better: Breslow-Day / MH score homogeneity: sum (a - m*p_mh)^2 / (m*p_mh*(1-p_mh))
        let mut chi2_mh_hom = 0.0;
        for (_, (_, a, b, t1, t0)) in &strata {
            let m = a + b;
            let p_mh = (irr_mh * t1) / (irr_mh * t1 + t0);
            let var = m * p_mh * (1.0 - p_mh);
            if var > 0.0 {
                chi2_mh_hom += (a - m * p_mh).powi(2) / var;
            }
        }
        let p_hom = if df_hom > 0 { chi2_sf(chi2_mh_hom, df_hom as f64) } else { f64::NAN };
        let _ = chi2_hom;
        if !quiet {
            println!(
                "{:>12}   {:>11} {:>11} {:>11}",
                "Crude",
                coef_table::fmt_g(irr_crude, 9),
                coef_table::fmt_g(lb_crude, 9),
                coef_table::fmt_g(ub_crude, 9)
            );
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
        self.r_results.clear();
        self.r_results.insert("irr".to_string(), Cell::Number(irr_mh));
        self.r_results.insert("lb_irr".to_string(), Cell::Number(lb_mh));
        self.r_results.insert("ub_irr".to_string(), Cell::Number(ub_mh));
        self.r_results.insert("chi2_hom".to_string(), Cell::Number(chi2_mh_hom));
        self.r_results.insert("p_hom".to_string(), Cell::Number(p_hom));
        Ok(())
    }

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
                let afe = 1.0 - 1.0 / rr;
                let afp = afe * (a / m1);
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}",
                    "Attr. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(1.0 - 1.0 / lb_rr, 9),
                    coef_table::fmt_g(1.0 - 1.0 / ub_rr, 9)
                );
                println!("{:>18}   {:>11}", "Attr. frac. pop", coef_table::fmt_g(afp, 9));
            } else {
                let pfe = 1.0 - rr;
                let pfp = pfe * (n1 / n);
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}",
                    "Prev. frac. ex.",
                    coef_table::fmt_g(pfe, 9),
                    coef_table::fmt_g(1.0 - ub_rr, 9),
                    coef_table::fmt_g(1.0 - lb_rr, 9)
                );
                println!("{:>18}   {:>11}", "Prev. frac. pop", coef_table::fmt_g(pfp, 9));
            }
            if show_or {
                let or = (a * d) / (b * c);
                let (lb_or, ub_or, lbl) = if woolf {
                    let (l, u) = Self::woolf_or_ci(a, b, c, d, level);
                    (l, u, "Woolf")
                } else {
                    let (l, u) = Self::cornfield_or_ci(a, b, c, d, level);
                    (l, u, "Cornfield")
                };
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  ({lbl})",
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
        self.r_results.insert("rd".to_string(), Cell::Number(rd));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p".to_string(), Cell::Number(p_chi2));
        self.r_results.insert("p_exact".to_string(), Cell::Number(p_two));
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
        let mut woolf = false;
        let mut exact = false;
        let mut by_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "or" { show_or = true; }
            else if low == "woolf" { woolf = true; }
            else if low == "exact" { exact = true; }
            else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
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
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut smap: std::collections::BTreeMap<i64, (String, f64, f64, f64, f64)> =
                std::collections::BTreeMap::new();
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
                            (lbl, 0.0, 0.0, 0.0, 0.0)
                        });
                        match (is_c, is_e) {
                            (true, true) => entry.1 += w,
                            (true, false) => entry.2 += w,
                            (false, true) => entry.3 += w,
                            (false, false) => entry.4 += w,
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
        let (mut mh_num, mut mh_den, mut v_num) = (0.0, 0.0, 0.0);
        if !quiet {
            println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "RR", &format!("[{level:.0}% conf."), "interval]", "M-H weight");
        }
        for (_, (lbl, a, b, c, d)) in &strata {
            let n1 = a + c; let n0 = b + d; let n = n1 + n0; let m1 = a + b;
            let rr_s = (a / n1) / (b / n0);
            let se_s = (c / (a * n1) + d / (b * n0)).sqrt();
            let (lb, ub) = ((rr_s.ln() - z * se_s).exp(), (rr_s.ln() + z * se_s).exp());
            let w_mh = b * n1 / n;
            mh_num += a * n0 / n;
            mh_den += w_mh;
            v_num += (m1 * n1 * n0 - a * b * n) / (n * n);
            if !quiet {
                println!(
                    "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}",
                    coef_table::fmt_g(rr_s, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                    coef_table::fmt_g(w_mh, 9)
                );
            }
        }
        let n1t = at + ct; let n0t = bt + dt;
        let rr_crude = (at / n1t) / (bt / n0t);
        let se_c = (ct / (at * n1t) + dt / (bt * n0t)).sqrt();
        let rr_mh = mh_num / mh_den;
        let se_mh = (v_num / (mh_num * mh_den)).max(0.0).sqrt();
        if !quiet {
            println!(
                "{:>12}   {:>11} {:>11} {:>11}",
                "Crude",
                coef_table::fmt_g(rr_crude, 9),
                coef_table::fmt_g((rr_crude.ln() - z * se_c).exp(), 9),
                coef_table::fmt_g((rr_crude.ln() + z * se_c).exp(), 9)
            );
            println!(
                "{:>12}   {:>11} {:>11} {:>11}",
                "M- H combined",
                coef_table::fmt_g(rr_mh, 9),
                coef_table::fmt_g((rr_mh.ln() - z * se_mh).exp(), 9),
                coef_table::fmt_g((rr_mh.ln() + z * se_mh).exp(), 9)
            );
        }
        self.r_results.clear();
        self.r_results.insert("rr".to_string(), Cell::Number(rr_mh));
        Ok(())
    }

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
                let afe = 1.0 - 1.0 / or;
                let afp = afe * (a / m1);
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  ({lbl})",
                    "Attr. frac. ex.",
                    coef_table::fmt_g(afe, 9),
                    coef_table::fmt_g(1.0 - 1.0 / lb_or, 9),
                    coef_table::fmt_g(1.0 - 1.0 / ub_or, 9)
                );
                println!("{:>18}   {:>11}", "Attr. frac. pop", coef_table::fmt_g(afp, 9));
            } else {
                let pfe = 1.0 - or;
                let pfp = pfe * (c / m0);
                println!(
                    "{:>18}   {:>11} {:>11} {:>11}  ({lbl})",
                    "Prev. frac. ex.",
                    coef_table::fmt_g(pfe, 9),
                    coef_table::fmt_g(1.0 - ub_or, 9),
                    coef_table::fmt_g(1.0 - lb_or, 9)
                );
                println!("{:>18}   {:>11}", "Prev. frac. pop", coef_table::fmt_g(pfp, 9));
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
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("p".to_string(), Cell::Number(p_chi2));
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
        let mut by_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "cornfield" || low == "corn" { cornfield = true; }
            else if low == "woolf" { woolf = true; }
            else if low == "exact" { exact = true; }
            else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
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
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut smap: std::collections::BTreeMap<i64, (String, f64, f64, f64, f64)> =
                std::collections::BTreeMap::new();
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
                            (lbl, 0.0, 0.0, 0.0, 0.0)
                        });
                        match (is_c, is_e) {
                            (true, true) => entry.1 += w,
                            (true, false) => entry.2 += w,
                            (false, true) => entry.3 += w,
                            (false, false) => entry.4 += w,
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
        let (mut r_sum, mut s_sum) = (0.0, 0.0);
        let (mut pr_sum, mut ps_qs_sum, mut qr_sum) = (0.0, 0.0, 0.0);
        let (mut mh_chi_num, mut mh_chi_den) = (0.0, 0.0);
        if !quiet {
            println!("{:>12}   {:>11} {:>11} {:>11} {:>11}", by_var.as_deref().unwrap_or(""), "OR", &format!("[{level:.0}% conf."), "interval]", "M-H weight");
        }
        for (_, (lbl, a, b, c, d)) in &strata {
            let n = a + b + c + d;
            let or_s = (a * d) / (b * c);
            let (lb, ub, tag) = if woolf {
                let (l, u) = Self::woolf_or_ci(*a, *b, *c, *d, level);
                (l, u, "Woolf")
            } else if cornfield {
                let (l, u) = Self::cornfield_or_ci(*a, *b, *c, *d, level);
                (l, u, "Cornfield")
            } else {
                let (l, u) = Self::exact_or_ci(*a, *b, *c, *d, level);
                (l, u, "exact")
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
            if !quiet {
                println!(
                    "{lbl:>12}   {:>11} {:>11} {:>11} {:>11}  ({tag})",
                    coef_table::fmt_g(or_s, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                    coef_table::fmt_g(si, 9)
                );
            }
        }
        let or_crude = (at * dt) / (bt * ct);
        let (lbc, ubc) = Self::woolf_or_ci(at, bt, ct, dt, level);
        let or_mh = r_sum / s_sum;
        let var_log_mh = pr_sum / (2.0 * r_sum * r_sum)
            + ps_qs_sum / (2.0 * r_sum * s_sum)
            + qr_sum / (2.0 * s_sum * s_sum);
        let se_mh = var_log_mh.max(0.0).sqrt();
        let chi2_mh = (mh_chi_num * mh_chi_num) / mh_chi_den;
        let p_mh = chi2_sf(chi2_mh, 1.0);
        if !quiet {
            println!(
                "{:>12}   {:>11} {:>11} {:>11}",
                "Crude",
                coef_table::fmt_g(or_crude, 9),
                coef_table::fmt_g(lbc, 9),
                coef_table::fmt_g(ubc, 9)
            );
            println!(
                "{:>12}   {:>11} {:>11} {:>11}",
                "M- H combined",
                coef_table::fmt_g(or_mh, 9),
                coef_table::fmt_g((or_mh.ln() - z * se_mh).exp(), 9),
                coef_table::fmt_g((or_mh.ln() + z * se_mh).exp(), 9)
            );
            println!("Mantel- Haenszel chi2(1) = {chi2_mh:.2}  Pr>chi2 = {p_mh:.4}");
        }
        self.r_results.clear();
        self.r_results.insert("or".to_string(), Cell::Number(or_mh));
        self.r_results.insert("chi2_mh".to_string(), Cell::Number(chi2_mh));
        self.r_results.insert("p_mh".to_string(), Cell::Number(p_mh));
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
                    println!("{:>12}   {:>8}   {}", "Variable", "Base", "Design");
                    println!("{}", "-".repeat(36));
                    for (vn, b, d) in entries {
                        println!("{vn:>12}   {b:>8}   {d}");
                    }
                }
            }
            _ => return Err(rc_err(198, format!("unknown fvset subcommand: {sub}"))),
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
        let tokens: Vec<&str> = rest.trim().split_whitespace().collect();
        if tokens.len() < 3 || tokens.len() > 4 {
            return Err(rc_err(198, "range syntax: range varname #first #last [#obs]"));
        }
        let vname = tokens[0].to_string();
        let first: f64 = tokens[1]
            .parse()
            .map_err(|_| rc_err(198, format!("invalid range start: {}", tokens[1])))?;
        let last: f64 = tokens[2]
            .parse()
            .map_err(|_| rc_err(198, format!("invalid range end: {}", tokens[2])))?;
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
            let need = n_obs - ds.row_count();
            let col_types: Vec<VariableType> = ds.variables.iter().map(|v| v.storage_type).collect();
            for _ in 0..need {
                let empty_row: Vec<Cell> = col_types.iter().map(|&t| default_missing_cell(t)).collect();
                ds.rows.push(empty_row);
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
