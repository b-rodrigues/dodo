//! Stata 19 Adaptive Designs commands: `gsbounds`, `gsdesign`, and `power logrank` / user-method fallback.

use crate::dataset::Cell;
use crate::errors::rc_err;
use crate::gs::format::{fmt_int_commas, format_gs_output};
use crate::gs::methods::{
    compute_look_sizes_and_ess, eval_logrank, eval_onemean, eval_oneproportion,
    eval_twomeans, eval_twoproportions, FixedStudyResult,
};
use crate::gs::parse_boundary_spec;
use crate::gs::solver::{solve_bounds, BoundarySpec, Direction};
use crate::gs::svg::render_bounds_svg;
use crate::gs::GsReturnBundle;
use super::parse_paren_option;
use crate::interpreter::{split_comma, split_option_tokens, split_word, Interpreter};
use crate::output::println;

struct CommonGsOpts {
    alpha: f64,
    power: f64,
    direction: Direction,
    onesided: bool,
    eff_spec: Option<BoundarySpec>,
    fut_spec: Option<BoundarySpec>,
    binding: bool,
    info_fracs: Vec<f64>,
    info_levels: Option<Vec<f64>>,
    nlooks: usize,
    equal_increments: bool,
    nfractional: bool,
    graphbounds: bool,
    graph_xdim_looks: bool,
    graph_xtitle: String,
    graph_subtitle: String,
    remaining_opts: Vec<String>,
}

fn parse_num_list(s: &str) -> Result<Vec<f64>, String> {
    let mut out = Vec::new();
    for tok in s.split_whitespace() {
        let v: f64 = tok
            .parse()
            .map_err(|_| rc_err(198, format!("invalid number in list: {tok}")))?;
        if !v.is_finite() {
            return Err(rc_err(198, format!("invalid number in list: {tok}")));
        }
        out.push(v);
    }
    Ok(out)
}

/// Split option tokens at top-level whitespace while keeping balanced `(...)` together.
fn split_gs_options(opts_str: &str) -> Vec<String> {
    split_option_tokens(opts_str)
}

fn parse_boundary_opt(inner: &str, is_futility: bool) -> Result<(BoundarySpec, bool), String> {
    // Support `kdemets(3), binding` or `pocock, binding` or `wt(0.25)`
    let mut depth = 0i32;
    let mut comma_idx = None;
    for (i, ch) in inner.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => depth -= 1,
            ',' if depth == 0 => {
                comma_idx = Some(i);
                break;
            }
            _ => {}
        }
    }
    let (spec_str, sub_opts) = match comma_idx {
        Some(idx) => (inner[..idx].trim(), inner[idx + 1..].trim()),
        None => (inner.trim(), ""),
    };
    let spec = parse_boundary_spec(spec_str).map_err(|e| rc_err(198, e))?;
    let mut binding = false;
    if is_futility && !sub_opts.is_empty() {
        for tok in split_gs_options(sub_opts) {
            let low = tok.to_ascii_lowercase();
            if "binding".starts_with(&low) && low.len() >= 4 {
                binding = true;
            } else if "nonbinding".starts_with(&low) && low.len() >= 7 {
                binding = false;
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed in futility()")));
            }
        }
    }
    Ok((spec, binding))
}

fn parse_common_gs_opts(opts_str: &str, is_gsbounds: bool) -> Result<CommonGsOpts, String> {
    let mut alpha_opt: Option<f64> = None;
    let mut power = 0.8_f64;
    let mut power_given = false;
    let mut beta_given = false;
    let mut onesided = false;
    let mut upper = false;
    let mut lower = false;
    let mut eff_spec: Option<BoundarySpec> = None;
    let mut fut_spec: Option<BoundarySpec> = None;
    let mut binding = false;
    let mut nlooks_opt: Option<usize> = None;
    let mut equal_increments = false;
    let mut info_opt: Option<Vec<f64>> = None;
    let mut nfractional = false;
    let mut graphbounds = false;
    let mut graph_xdim_looks = false;
    let mut graph_xtitle = String::from("Information fraction");
    let mut graph_subtitle = String::new();
    let mut remaining_opts = Vec::new();

    for opt in split_gs_options(opts_str) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["alpha", "a"]) {
            let v: f64 = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid alpha({inner})")))?;
            alpha_opt = Some(v);
        } else if let Some(inner) = parse_paren_option(&opt, &["power", "p"]) {
            power = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid power({inner})")))?;
            power_given = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["beta"]) {
            let b: f64 = inner
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid beta({inner})")))?;
            if !(b.is_finite() && b > 0.0 && b < 1.0) {
                return Err(rc_err(198, "beta() must be between 0 and 1"));
            }
            power = 1.0 - b;
            beta_given = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["efficacy", "eff"]) {
            let (spec, _) = parse_boundary_opt(&inner, false)?;
            eff_spec = Some(spec);
        } else if let Some(inner) = parse_paren_option(&opt, &["futility", "fut"]) {
            let (spec, b) = parse_boundary_opt(&inner, true)?;
            fut_spec = Some(spec);
            binding = b;
        } else if let Some(inner) = parse_paren_option(&opt, &["nlooks", "nlook"]) {
            let (n_str, sub) = split_comma(inner.trim());
            let n: usize = n_str
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid nlooks({inner})")))?;
            if n < 2 {
                return Err(rc_err(198, "nlooks() must be >= 2"));
            }
            nlooks_opt = Some(n);
            if !sub.trim().is_empty() {
                for tok in split_gs_options(sub.trim()) {
                    let tl = tok.to_ascii_lowercase();
                    if "equal".starts_with(&tl) && tl.len() >= 2 {
                        equal_increments = true;
                    } else {
                        return Err(rc_err(198, format!("option {tok} not allowed in nlooks()")));
                    }
                }
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["information", "info"]) {
            let vals = parse_num_list(&inner)?;
            if vals.len() < 2 {
                return Err(rc_err(198, "information() requires at least 2 values"));
            }
            if vals[0] <= 0.0 || !vals.windows(2).all(|w| w[1] > w[0]) {
                return Err(rc_err(
                    198,
                    "information() must be a strictly increasing sequence of positive numbers",
                ));
            }
            info_opt = Some(vals);
        } else if let Some(inner) = parse_paren_option(&opt, &["graphbounds", "graphb"]) {
            graphbounds = true;
            let il = inner.to_ascii_lowercase();
            if il.contains("xdimlooks") {
                graph_xdim_looks = true;
            }
            if let Some(xt) = extract_quoted_opt(&inner, "xtitle") {
                graph_xtitle = xt;
            }
            if let Some(st) = extract_quoted_opt(&inner, "subtitle") {
                graph_subtitle = st;
            }
        } else if low == "graphbounds" || low == "graphb" || ("graphbounds".starts_with(&low) && low.len() >= 6) {
            graphbounds = true;
        } else if "onesided".starts_with(&low) && low.len() >= 6 {
            onesided = true;
        } else if low == "upper" {
            upper = true;
            onesided = true;
        } else if low == "lower" {
            lower = true;
            onesided = true;
        } else if "nfractional".starts_with(&low) && low.len() >= 5 {
            nfractional = true;
        } else if is_gsbounds {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        } else {
            remaining_opts.push(opt);
        }
    }

    if power_given && beta_given {
        return Err(rc_err(198, "options power() and beta() may not be combined"));
    }
    if upper && lower {
        return Err(rc_err(198, "options upper and lower may not be combined"));
    }
    if nlooks_opt.is_some() && info_opt.is_some() {
        return Err(rc_err(198, "options nlooks() and information() may not be combined"));
    }

    // Default efficacy boundary to O'Brien-Fleming if neither efficacy() nor futility() is specified.
    if eff_spec.is_none() && fut_spec.is_none() {
        eff_spec = Some(BoundarySpec::ObFleming);
    }

    let alpha = alpha_opt.unwrap_or(0.05);
    if !(alpha.is_finite() && alpha > 0.0 && alpha < 1.0) {
        return Err(rc_err(198, "alpha() must be between 0 and 1"));
    }
    if !(power.is_finite() && power > 0.0 && power < 1.0) {
        return Err(rc_err(198, "power() must be between 0 and 1"));
    }
    if power <= alpha {
        return Err(rc_err(198, "power() must be greater than alpha()"));
    }
    let direction = if lower {
        Direction::Lower
    } else if upper || onesided {
        Direction::Upper
    } else {
        Direction::TwoSided
    };

    let (info_fracs, info_levels, nlooks) = if let Some(vals) = info_opt {
        let last = *vals.last().unwrap();
        let is_frac = (last - 1.0).abs() < 1e-12 && vals.iter().all(|&v| v > 0.0 && v <= 1.0 + 1e-12);
        let fracs: Vec<f64> = vals.iter().map(|&v| v / last).collect();
        let k = fracs.len();
        (fracs, if is_frac { None } else { Some(vals) }, k)
    } else {
        let k = nlooks_opt.unwrap_or(2);
        let fracs: Vec<f64> = (1..=k).map(|i| i as f64 / k as f64).collect();
        (fracs, None, k)
    };

    Ok(CommonGsOpts {
        alpha,
        power,
        direction,
        onesided: onesided || upper || lower,
        eff_spec,
        fut_spec,
        binding,
        info_fracs,
        info_levels,
        nlooks,
        equal_increments,
        nfractional,
        graphbounds,
        graph_xdim_looks,
        graph_xtitle,
        graph_subtitle,
        remaining_opts,
    })
}

fn extract_quoted_opt(s: &str, name: &str) -> Option<String> {
    let low = s.to_ascii_lowercase();
    let needle = format!("{name}(");
    let pos = low.find(&needle)?;
    let rest = &s[pos + needle.len()..];
    let mut in_quotes = false;
    let mut depth = 0usize;
    let mut end_idx = None;
    for (i, ch) in rest.char_indices() {
        match ch {
            '"' => in_quotes = !in_quotes,
            '(' if !in_quotes => depth += 1,
            ')' if !in_quotes => {
                if depth == 0 {
                    end_idx = Some(i);
                    break;
                }
                depth -= 1;
            }
            _ => {}
        }
    }
    let end = end_idx?;
    Some(rest[..end].trim().trim_matches('"').to_string())
}

fn infer_direction_from_method(common: &mut CommonGsOpts, method_dir: Direction) {
    if common.onesided {
        common.direction = method_dir;
    } else {
        common.direction = Direction::TwoSided;
    }
}

impl Interpreter {
    fn store_gs_return_bundle(&mut self, bundle: GsReturnBundle) {
        self.r_results.clear();
        self.r_matrices.clear();
        for (k, v) in bundle.scalars {
            self.r_results.insert(k, Cell::Number(v));
        }
        for (k, v) in bundle.locals {
            self.r_results.insert(k, Cell::String(v));
        }
        for (k, m) in bundle.matrices {
            self.r_matrices.insert(k, m);
        }
    }

    pub(super) fn exec_gsbounds(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_str) = split_comma(rest.trim());
        let common = parse_common_gs_opts(opts_str.trim(), true)?;
        let solved = solve_bounds(
            common.info_fracs,
            common.info_levels,
            common.alpha,
            common.power,
            common.direction,
            common.eff_spec,
            common.fut_spec,
            common.binding,
        )?;
        let out = format_gs_output(&solved, None);
        if !quiet {
            println!("{out}");
        }
        if common.graphbounds {
            let title = if common.graph_subtitle.is_empty() {
                "Group sequential bounds".to_string()
            } else {
                common.graph_subtitle.clone()
            };
            let svg = render_bounds_svg(&solved, &title, &common.graph_xtitle, common.graph_xdim_looks);
            self.last_graph_svg = Some(svg);
        }
        let bundle = crate::gs::build_return_bundle("gsbounds", &solved, None);
        self.store_gs_return_bundle(bundle);
        Ok(())
    }

    pub(super) fn exec_gsdesign(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (raw_method, after_method) = split_word(rest.trim());
        let method = raw_method.trim_end_matches(',').trim().to_ascii_lowercase();
        let after = if raw_method.ends_with(',') {
            format!(", {after_method}")
        } else {
            after_method.to_string()
        };
        let (pos_str, opts_str) = split_comma(after.trim());
        let mut common = parse_common_gs_opts(opts_str.trim(), false)?;
        let _ = common.nlooks;

        let fixed = match method.as_str() {
            "onemean" => self.eval_gs_onemean(pos_str.trim(), &mut common)?,
            "twomeans" | "twomean" => self.eval_gs_twomeans(pos_str.trim(), &mut common)?,
            "oneproportion" | "oneprop" => self.eval_gs_oneproportion(pos_str.trim(), &mut common)?,
            "twoproportions" | "twoprop" => self.eval_gs_twoproportions(pos_str.trim(), &mut common)?,
            "logrank" => self.eval_gs_logrank(pos_str.trim(), &mut common)?,
            _ => self.eval_gs_usermethod(&method, pos_str.trim(), &mut common)?,
        };

        let solved = solve_bounds(
            common.info_fracs,
            common.info_levels,
            common.alpha,
            common.power,
            common.direction,
            common.eff_spec,
            common.fut_spec,
            common.binding,
        )?;
        let sizes = compute_look_sizes_and_ess(&solved, &fixed, common.nfractional, common.equal_increments);
        let out = format_gs_output(&solved, Some((&fixed, &sizes, common.nfractional)));
        if !quiet {
            println!("{out}");
        }
        if common.graphbounds {
            let title = if common.graph_subtitle.is_empty() {
                format!("Group sequential design {}", fixed.title_suffix)
            } else {
                common.graph_subtitle.clone()
            };
            let svg = render_bounds_svg(&solved, &title, &common.graph_xtitle, common.graph_xdim_looks);
            self.last_graph_svg = Some(svg);
        }
        let bundle = crate::gs::build_return_bundle(
            "gsdesign",
            &solved,
            Some((&fixed, &sizes, common.nfractional)),
        );
        self.store_gs_return_bundle(bundle);
        Ok(())
    }

    fn eval_gs_onemean(
        &self,
        pos_str: &str,
        common: &mut CommonGsOpts,
    ) -> Result<FixedStudyResult, String> {
        let nums = parse_num_list(pos_str)?;
        if nums.len() > 2 {
            return Err(rc_err(198, "onemean accepts at most 2 arguments"));
        }
        let m0 = nums.first().copied().unwrap_or(0.0);
        let mut ma_opt = nums.get(1).copied();
        let mut diff_opt: Option<f64> = None;
        let mut sd = 1.0_f64;
        let mut knownsd = false;

        for opt in &common.remaining_opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["sd"]) {
                sd = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid sd({inner})")))?;
            } else if let Some(inner) = parse_paren_option(opt, &["diff", "d"]) {
                diff_opt = Some(inner.trim().parse().map_err(|_| rc_err(198, format!("invalid diff({inner})")))?);
            } else if "knownsd".starts_with(&low) && low.len() >= 5 {
                knownsd = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if ma_opt.is_some() && diff_opt.is_some() {
            return Err(rc_err(198, "diff() may not be combined with two mean arguments"));
        }
        if !(sd.is_finite() && sd > 0.0) {
            return Err(rc_err(411, "sd() must be positive"));
        }
        let diff_given = diff_opt.is_some();
        let ma = match (ma_opt.take(), diff_opt) {
            (Some(v), _) => v,
            (None, Some(d)) => m0 + d,
            (None, None) => m0 + 1.0,
        };
        if !(m0.is_finite() && ma.is_finite() && (ma - m0).abs() > 0.0) {
            return Err(rc_err(198, "alternative mean must differ from null mean"));
        }
        let dir = if ma >= m0 { Direction::Upper } else { Direction::Lower };
        infer_direction_from_method(common, dir);
        eval_onemean(m0, ma, diff_given, sd, knownsd, common.alpha, common.power, common.direction, common.nfractional)
    }

    fn eval_gs_twomeans(
        &self,
        pos_str: &str,
        common: &mut CommonGsOpts,
    ) -> Result<FixedStudyResult, String> {
        let nums = parse_num_list(pos_str)?;
        if nums.len() > 2 {
            return Err(rc_err(198, "twomeans accepts at most 2 arguments"));
        }
        let m1 = nums.first().copied().unwrap_or(0.0);
        let mut m2_opt = nums.get(1).copied();
        let mut diff_opt: Option<f64> = None;
        let mut sd_common: Option<f64> = None;
        let mut sd1_in: Option<f64> = None;
        let mut sd2_in: Option<f64> = None;
        let mut knownsds = false;
        let mut nratio = 1.0_f64;
        let mut nratio_given = false;

        for opt in &common.remaining_opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["sd"]) {
                sd_common = Some(inner.trim().parse().map_err(|_| rc_err(198, format!("invalid sd({inner})")))?);
            } else if let Some(inner) = parse_paren_option(opt, &["sd1"]) {
                sd1_in = Some(inner.trim().parse().map_err(|_| rc_err(198, format!("invalid sd1({inner})")))?);
            } else if let Some(inner) = parse_paren_option(opt, &["sd2"]) {
                sd2_in = Some(inner.trim().parse().map_err(|_| rc_err(198, format!("invalid sd2({inner})")))?);
            } else if let Some(inner) = parse_paren_option(opt, &["diff", "d"]) {
                diff_opt = Some(inner.trim().parse().map_err(|_| rc_err(198, format!("invalid diff({inner})")))?);
            } else if let Some(inner) = parse_paren_option(opt, &["nratio", "nrat"]) {
                nratio = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid nratio({inner})")))?;
                nratio_given = true;
            } else if "knownsds".starts_with(&low) && low.len() >= 5 {
                knownsds = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if m2_opt.is_some() && diff_opt.is_some() {
            return Err(rc_err(198, "diff() may not be combined with two mean arguments"));
        }
        if sd_common.is_some() && (sd1_in.is_some() || sd2_in.is_some()) {
            return Err(rc_err(198, "sd() may not be combined with sd1() or sd2()"));
        }
        for sd_val in [sd_common, sd1_in, sd2_in].into_iter().flatten() {
            if !(sd_val.is_finite() && sd_val > 0.0) {
                return Err(rc_err(411, "standard deviation must be positive"));
            }
        }
        if !(nratio.is_finite() && nratio > 0.0) {
            return Err(rc_err(198, "nratio() must be positive"));
        }
        if sd_common.is_none() && sd1_in.is_none() && sd2_in.is_none() {
            sd_common = Some(1.0);
        }
        let diff_given = diff_opt.is_some();
        let m2 = match (m2_opt.take(), diff_opt) {
            (Some(v), _) => v,
            (None, Some(d)) => m1 + d,
            (None, None) => m1 + 1.0,
        };
        if !(m1.is_finite() && m2.is_finite() && (m2 - m1).abs() > 0.0) {
            return Err(rc_err(198, "m2 must differ from m1"));
        }
        let dir = if m2 >= m1 { Direction::Upper } else { Direction::Lower };
        infer_direction_from_method(common, dir);
        eval_twomeans(
            m1, m2, diff_given, sd_common, sd1_in, sd2_in, knownsds, nratio, nratio_given,
            common.alpha, common.power, common.direction, common.nfractional,
        )
    }

    fn eval_gs_oneproportion(
        &self,
        pos_str: &str,
        common: &mut CommonGsOpts,
    ) -> Result<FixedStudyResult, String> {
        let nums = parse_num_list(pos_str)?;
        if nums.len() > 2 {
            return Err(rc_err(198, "oneproportion accepts at most 2 arguments"));
        }
        let p0 = nums.first().copied().unwrap_or(0.5);
        let pa_opt = nums.get(1).copied();
        let mut diff_opt: Option<f64> = None;
        let mut continuity = false;

        for opt in &common.remaining_opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["diff", "d"]) {
                let d: f64 = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid diff({inner})")))?;
                diff_opt = Some(d);
            } else if "continuity".starts_with(&low) && low.len() >= 4 {
                continuity = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if pa_opt.is_some() && diff_opt.is_some() {
            return Err(rc_err(198, "diff() may not be combined with two proportion arguments"));
        }
        let pa = match (pa_opt, diff_opt) {
            (Some(v), None) => v,
            (None, Some(d)) => p0 + d,
            _ => 0.5,
        };
        if !(p0.is_finite() && p0 > 0.0 && p0 < 1.0 && pa.is_finite() && pa > 0.0 && pa < 1.0) {
            return Err(rc_err(198, "proportions must be strictly between 0 and 1"));
        }
        if (pa - p0).abs() == 0.0 {
            return Err(rc_err(198, "alternative proportion must differ from null proportion"));
        }
        let dir = if pa >= p0 { Direction::Upper } else { Direction::Lower };
        infer_direction_from_method(common, dir);
        eval_oneproportion(p0, pa, continuity, common.alpha, common.power, common.direction, common.nfractional)
    }

    fn eval_gs_twoproportions(
        &self,
        pos_str: &str,
        common: &mut CommonGsOpts,
    ) -> Result<FixedStudyResult, String> {
        let nums = parse_num_list(pos_str)?;
        if nums.len() > 2 {
            return Err(rc_err(198, "twoproportions accepts at most 2 arguments"));
        }
        let p1 = nums.first().copied().unwrap_or(0.5);
        let p2_opt = nums.get(1).copied();
        let mut diff_opt: Option<f64> = None;
        let mut rrisk_opt: Option<f64> = None;
        let mut continuity = false;
        let mut nratio = 1.0_f64;

        for opt in &common.remaining_opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["rrisk", "rr"]) {
                let rr: f64 = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid rrisk({inner})")))?;
                rrisk_opt = Some(rr);
            } else if let Some(inner) = parse_paren_option(opt, &["diff", "d"]) {
                let d: f64 = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid diff({inner})")))?;
                diff_opt = Some(d);
            } else if let Some(inner) = parse_paren_option(opt, &["nratio", "nrat"]) {
                nratio = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid nratio({inner})")))?;
            } else if "continuity".starts_with(&low) && low.len() >= 4 {
                continuity = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let spec_count = usize::from(p2_opt.is_some())
            + usize::from(diff_opt.is_some())
            + usize::from(rrisk_opt.is_some());
        if spec_count > 1 {
            return Err(rc_err(198, "only one of p2, diff(), or rrisk() may be specified"));
        }
        if let Some(rr) = rrisk_opt {
            if !(rr.is_finite() && rr > 0.0) {
                return Err(rc_err(198, "rrisk() must be positive"));
            }
        }
        if !(nratio.is_finite() && nratio > 0.0) {
            return Err(rc_err(198, "nratio() must be positive"));
        }
        let p2 = if let Some(v) = p2_opt {
            v
        } else if let Some(d) = diff_opt {
            p1 + d
        } else if let Some(rr) = rrisk_opt {
            p1 * rr
        } else {
            p1
        };
        if !(p1.is_finite() && p1 > 0.0 && p1 < 1.0 && p2.is_finite() && p2 > 0.0 && p2 < 1.0) {
            return Err(rc_err(198, "proportions must be strictly between 0 and 1"));
        }
        if (p2 - p1).abs() == 0.0 {
            return Err(rc_err(198, "p2 must differ from p1"));
        }
        let dir = if p2 >= p1 { Direction::Upper } else { Direction::Lower };
        infer_direction_from_method(common, dir);
        eval_twoproportions(p1, p2, rrisk_opt, continuity, nratio, common.alpha, common.power, common.direction, common.nfractional)
    }

    fn eval_gs_logrank(
        &self,
        pos_str: &str,
        common: &mut CommonGsOpts,
    ) -> Result<FixedStudyResult, String> {
        let nums = parse_num_list(pos_str)?;
        if nums.len() > 2 {
            return Err(rc_err(198, "logrank accepts at most 2 arguments"));
        }
        let s1_opt = nums.first().copied();
        let s2_opt = nums.get(1).copied();
        let mut hratio_opt: Option<f64> = None;
        let mut simpson_opt: Option<[f64; 3]> = None;
        let mut wdprob = 0.0_f64;
        let mut schoenfeld = false;
        let mut nratio = 1.0_f64;

        for opt in &common.remaining_opts {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(opt, &["hratio", "hr"]) {
                hratio_opt = Some(inner.trim().parse().map_err(|_| rc_err(198, format!("invalid hratio({inner})")))?);
            } else if let Some(inner) = parse_paren_option(opt, &["simpson", "simp"]) {
                let vals = parse_num_list(&inner)?;
                if vals.len() != 3 {
                    return Err(rc_err(198, "simpson() requires exactly 3 survival probabilities"));
                }
                simpson_opt = Some([vals[0], vals[1], vals[2]]);
            } else if let Some(inner) = parse_paren_option(opt, &["wdprob", "wdp"]) {
                wdprob = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid wdprob({inner})")))?;
            } else if let Some(inner) = parse_paren_option(opt, &["nratio", "nrat"]) {
                nratio = inner.trim().parse().map_err(|_| rc_err(198, format!("invalid nratio({inner})")))?;
            } else if "schoenfeld".starts_with(&low) && low.len() >= 3 {
                schoenfeld = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if s2_opt.is_some() && hratio_opt.is_some() {
            return Err(rc_err(198, "hratio() may not be combined with two survival probabilities"));
        }
        if simpson_opt.is_some() && s1_opt.is_some() {
            return Err(rc_err(198, "simpson() may not be combined with survival probability arguments"));
        }
        for s in [s1_opt, s2_opt].into_iter().flatten() {
            if !(s.is_finite() && s > 0.0 && s < 1.0) {
                return Err(rc_err(198, "survival probabilities must be strictly between 0 and 1"));
            }
        }
        if let Some(arr) = simpson_opt {
            for s in arr {
                if !(s.is_finite() && s > 0.0 && s < 1.0) {
                    return Err(rc_err(198, "survival probabilities must be strictly between 0 and 1"));
                }
            }
        }
        if !(wdprob.is_finite() && (0.0..1.0).contains(&wdprob)) {
            return Err(rc_err(198, "wdprob() must be in [0, 1)"));
        }
        if !(nratio.is_finite() && nratio > 0.0) {
            return Err(rc_err(198, "nratio() must be positive"));
        }
        let hr_eff = match (s1_opt, s2_opt, hratio_opt) {
            (Some(s1), Some(s2), _) => s2.ln() / s1.ln(),
            (_, _, Some(hr)) => hr,
            _ => 0.5,
        };
        if !(hr_eff.is_finite() && hr_eff > 0.0 && (hr_eff - 1.0).abs() >= 1e-12) {
            return Err(rc_err(198, "hazard ratio must be positive and not equal to 1"));
        }
        let dir = if hr_eff <= 1.0 { Direction::Lower } else { Direction::Upper };
        infer_direction_from_method(common, dir);
        eval_logrank(
            s1_opt, s2_opt, hratio_opt, simpson_opt, wdprob, schoenfeld, nratio,
            common.alpha, common.power, common.direction, common.nfractional,
        )
    }

    fn eval_gs_usermethod(
        &mut self,
        method: &str,
        pos_str: &str,
        common: &mut CommonGsOpts,
    ) -> Result<FixedStudyResult, String> {
        let parse_prog = format!("power_cmd_{method}_parse");
        let eval_prog = format!("power_cmd_{method}");
        if !self.programs.contains_key(&eval_prog) {
            return Err(rc_err(199, format!("program {eval_prog} not found")));
        }

        let raw_method_opts = common.remaining_opts.join(" ");

        // 1. Optional sclass parser hook.
        let mut title_suffix = format!("for {method}");
        let mut subtitle = if common.onesided {
            "One-sided test".to_string()
        } else {
            "Two-sided test".to_string()
        };
        let mut colnames: Vec<String> = Vec::new();
        if self.programs.contains_key(&parse_prog) {
            let cmd_line = if pos_str.is_empty() {
                format!("{parse_prog}, {raw_method_opts}")
            } else {
                format!("{parse_prog} {pos_str}, {raw_method_opts}")
            };
            self.exec_command(&cmd_line, true)?;
            if let Some(Cell::String(t)) = self.s_results.get("pss_title") {
                if !t.is_empty() {
                    title_suffix = t.clone();
                }
            }
            if let Some(Cell::String(st)) = self.s_results.get("pss_subtitle") {
                if !st.is_empty() {
                    subtitle = st.clone();
                }
            }
            if let Some(Cell::String(cn)) = self.s_results.get("pss_colnames") {
                colnames = cn.split_whitespace().map(str::to_string).collect();
            }
        }

        // 2. Display-pass call (without forcing `nfractional`).
        let mut base_opts = raw_method_opts.clone();
        if !base_opts.is_empty() {
            base_opts.push(' ');
        }
        base_opts.push_str(&format!("alpha({}) power({})", common.alpha, common.power));
        if common.onesided {
            base_opts.push_str(" onesided");
        }
        if common.nfractional {
            base_opts.push_str(" nfractional");
        }
        let disp_cmd = if pos_str.is_empty() {
            format!("{eval_prog}, {base_opts}")
        } else {
            format!("{eval_prog} {pos_str}, {base_opts}")
        };
        self.exec_command(&disp_cmd, true)?;
        let r_disp = self.r_results.clone();

        // 3. Fractional-pass call (injecting `nfractional`) so info_ratio scales unrounded N/E.
        let r_frac = if common.nfractional {
            r_disp.clone()
        } else {
            let frac_cmd = format!("{disp_cmd} nfractional");
            self.exec_command(&frac_cmd, true)?;
            self.r_results.clone()
        };

        let get_num = |map: &std::collections::HashMap<String, Cell>, k: &str| -> Option<f64> {
            match map.get(k) {
                Some(Cell::Number(v)) => Some(*v),
                _ => None,
            }
        };
        let get_str = |map: &std::collections::HashMap<String, Cell>, k: &str| -> Option<String> {
            match map.get(k) {
                Some(Cell::String(s)) => Some(s.clone()),
                _ => None,
            }
        };

        if let Some(d) = get_str(&r_disp, "direction") {
            let dl = d.to_ascii_lowercase();
            if common.onesided {
                common.direction = if dl == "lower" {
                    Direction::Lower
                } else {
                    Direction::Upper
                };
            }
        }

        let is_survival = get_str(&r_disp, "endpoint")
            .is_some_and(|e| e.eq_ignore_ascii_case("survival"));
        let n_fixed_disp = get_num(&r_disp, "N")
            .ok_or_else(|| rc_err(301, format!("{eval_prog} did not return r(N)")))?;
        let n_fixed_frac = get_num(&r_frac, "N").unwrap_or(n_fixed_disp);
        let n1_frac = get_num(&r_frac, "N1");
        let n2_frac = get_num(&r_frac, "N2");
        let two_sample = n1_frac.is_some() && n2_frac.is_some();
        let nratio = get_num(&r_disp, "nratio").unwrap_or(1.0);

        let printed_params = if !colnames.is_empty() {
            colnames
                .iter()
                .filter(|c| !matches!(c.as_str(), "s1" | "s2" | "Pr_E" | "Pr_w"))
                .filter_map(|c| get_num(&r_disp, c).map(|v| (c.clone(), v, None)))
                .collect()
        } else {
            Vec::new()
        };

        let s1 = get_num(&r_disp, "s1");
        let s2 = get_num(&r_disp, "s2");
        let pr_e = get_num(&r_disp, "Pr_E");
        let pr_w = get_num(&r_disp, "Pr_w").filter(|&w| w > 0.0);
        let show_cens = is_survival && (s1.unwrap_or(0.0) > 0.0 || pr_w.is_some());

        let mut extra_scalars = Vec::new();
        let mut extra_locals = Vec::new();
        for (k, v) in &r_disp {
            match v {
                Cell::Number(x) => extra_scalars.push((k.clone(), *x)),
                Cell::String(s) => extra_locals.push((k.clone(), s.clone())),
                _ => {}
            }
        }

        Ok(FixedStudyResult {
            method: method.to_string(),
            title_suffix,
            subtitle,
            hypothesis_line: None,
            is_survival,
            two_sample,
            nratio,
            n_fixed_frac,
            n1_fixed_frac: n1_frac,
            n2_fixed_frac: n2_frac,
            n_fixed_disp,
            e_fixed_frac: get_num(&r_frac, "E"),
            e_fixed_disp: get_num(&r_disp, "E"),
            pr_e,
            pr_w,
            s1,
            s2,
            show_censoring_header: show_cens,
            extra_scalars,
            extra_locals,
            printed_params,
        })
    }

    /// Handles `power logrank ...` and user-defined `power <method> ...` fallback.
    pub(super) fn exec_power_logrank_or_user(
        &mut self,
        subcmd: &str,
        after: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let sub_lower = subcmd.to_ascii_lowercase();
        if sub_lower == "logrank" {
            let (pos_str, opts_str) = split_comma(after.trim());
            let mut common = parse_common_gs_opts(opts_str.trim(), false)?;
            let fixed = self.eval_gs_logrank(pos_str.trim(), &mut common)?;
            self.r_results.clear();
            for (k, v) in &fixed.extra_scalars {
                self.r_results.insert(k.clone(), Cell::Number(*v));
            }
            for (k, v) in &fixed.extra_locals {
                self.r_results.insert(k.clone(), Cell::String(v.clone()));
            }
            let n1_disp = fixed.n1_fixed_frac.map(|v| if common.nfractional { v } else { v.ceil() }).unwrap_or(0.0);
            let n2_disp = fixed.n2_fixed_frac.map(|v| if common.nfractional { v } else { v.ceil() }).unwrap_or(0.0);
            if let Some(e_disp) = fixed.e_fixed_disp {
                self.r_results.insert("E".into(), Cell::Number(e_disp));
            }
            self.r_results.insert("N".into(), Cell::Number(fixed.n_fixed_disp));
            self.r_results.insert("N1".into(), Cell::Number(n1_disp));
            self.r_results.insert("N2".into(), Cell::Number(n2_disp));
            self.r_results.insert("alpha".into(), Cell::Number(common.alpha));
            self.r_results.insert("power".into(), Cell::Number(common.power));
            if !quiet {
                println!("Estimated sample sizes for two-sample comparison of survivor functions");
                println!("{}", fixed.subtitle);
                println!("  alpha = {:.4}  power = {:.4}", common.alpha, common.power);
                if let Some(e_disp) = fixed.e_fixed_disp {
                    println!("  E = {}", fmt_int_commas(e_disp));
                }
                println!("  N = {}", fmt_int_commas(fixed.n_fixed_disp));
                println!("  N1 = {}", fmt_int_commas(n1_disp));
                println!("  N2 = {}", fmt_int_commas(n2_disp));
            }
            return Ok(true);
        }

        let eval_prog = format!("power_cmd_{sub_lower}");
        if self.programs.contains_key(&eval_prog) {
            let cmd_line = format!("{eval_prog} {after}");
            self.exec_command(&cmd_line, true)?;
            if !quiet {
                println!("Estimated sample sizes for {sub_lower}");
                if let Some(Cell::Number(e)) = self.r_results.get("E") {
                    println!("  E = {}", fmt_int_commas(*e));
                }
                if let Some(Cell::Number(n)) = self.r_results.get("N") {
                    println!("  N = {}", fmt_int_commas(*n));
                }
                if let Some(Cell::Number(n1)) = self.r_results.get("N1") {
                    println!("  N1 = {}", fmt_int_commas(*n1));
                }
                if let Some(Cell::Number(n2)) = self.r_results.get("N2") {
                    println!("  N2 = {}", fmt_int_commas(*n2));
                }
            }
            return Ok(true);
        }

        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::errors::split_rc;
    use crate::interpreter::{RunOptions, StataVersion};

    fn make_interp() -> Interpreter {
        Interpreter::new(RunOptions {
            workdir: std::env::temp_dir(),
            ignore_cd: true,
            username: "tester".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 10_000_000,
            max_loop_iters: 1_000_000,
            timeout_secs: None,
            adopath: Vec::new(),
            no_profile: false,
        })
    }

    fn assert_err_rc<T>(res: Result<T, String>, expected_rc: i32, ctx: &str) {
        match res {
            Ok(_) => panic!("expected error r({expected_rc}) for: {ctx}"),
            Err(e) => {
                let (_, got) = split_rc(&e);
                assert_eq!(got, Some(expected_rc), "wrong rc for {ctx}: {e}");
            }
        }
    }

    #[test]
    fn gs_hardening_and_domain_validation() {
        let mut interp = make_interp();

        // Out-of-range alpha / power / beta (must not panic)
        for cmd in [
            "gsbounds, alpha(0)",
            "gsbounds, alpha(1.2)",
            "gsbounds, power(1)",
            "gsbounds, beta(-0.1)",
            "gsbounds, alpha(0.05) power(0.05)",
            // Non-monotone / non-positive information()
            "gsbounds, information(0.5 0.3 1)",
            "gsbounds, information(0 0.5 1)",
            // Out-of-domain boundary parameters
            "gsbounds, efficacy(wtsiatis(0.8))",
            "gsbounds, efficacy(wtsiatis(-11))",
            "gsbounds, efficacy(kdemets(0))",
            "gsbounds, efficacy(kdemets(11))",
            "gsbounds, efficacy(hsdecani(-31))",
            "gsbounds, efficacy(hsdecani(4))",
            // Conflicting options
            "gsbounds, power(0.8) beta(0.2)",
            "gsbounds, upper lower",
            "gsbounds, nlooks(3) information(0.5 1)",
            "gsdesign onemean 0 1, diff(0.5)",
            "gsdesign twomeans 0 1, sd(2) sd1(1)",
            "gsdesign logrank 0.5 0.7, hratio(0.6)",
            // Method domain guards (rc 198)
            "gsdesign onemean 0 0",
            "gsdesign twomeans 0 1, nratio(0)",
            "gsdesign oneproportion 0 0.5",
            "gsdesign oneproportion 0.5 0.5",
            "gsdesign twoproportions 0.5, rrisk(2.5)",
            "gsdesign logrank, hratio(1)",
            "gsdesign logrank, hratio(-0.5)",
            "gsdesign logrank 0.5, wdprob(1)",
        ] {
            assert_err_rc(interp.exec_command(cmd, true), 198, cmd);
        }

        // Non-positive SD raises r(411)
        assert_err_rc(interp.exec_command("gsdesign onemean 0 1, sd(-1)", true), 411, "onemean sd(-1)");

        // Valid boundary specs with nested parens and XML special chars in SVG title
        interp
            .exec_command(
                r#"gsbounds, graphbounds(xdimlooks subtitle("Log-rank (Freedman) <a & b>"))"#,
                true,
            )
            .expect("gsbounds with parenthesized/XML title should succeed");
        let svg = interp.last_graph_svg.as_deref().expect("SVG should be populated");
        assert!(
            svg.contains("Log-rank (Freedman) &lt;a &amp; b&gt;"),
            "unexpected SVG title in:\n{svg}"
        );

        // matlist with format(%20.3g)
        interp
            .exec_command("matlist r(info_frac), format(%20.3g)", true)
            .expect("matlist format(%20.3g) should succeed");
    }
}
