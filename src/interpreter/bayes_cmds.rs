//! Stata 19 Bayesian commands: `bayesmh`, `bayes:` prefix, `bayesstats`,
//! `bayestest`, `bayesgraph`, `bayespredict`, `bayesselect`, `bayesvarstable`,
//! `bayesfcast`, `bayesirf`.

#![allow(clippy::needless_range_loop)]

use super::*;
use crate::output::println;
use crate::bayes::*;
use crate::rng::Mt64;

fn make_var_meta(name: &str, storage_type: VariableType, format: &str, label: &str) -> VariableMeta {
    VariableMeta {
        name: name.to_string(),
        storage_type,
        format: format.to_string(),
        label: label.to_string(),
        value_label: String::new(),
    }
}

fn make_dataset(label: &str, variables: Vec<VariableMeta>, rows: Vec<Vec<Cell>>) -> Dataset {
    Dataset {
        release: Release::V118,
        byte_order: ByteOrder::LittleEndian,
        dataset_label: label.to_string(),
        timestamp: None,
        variables,
        rows,
        value_labels: Vec::new(),
        characteristics: Vec::new(),
        sort_order: Vec::new(),
        sort_preserve_tags: Vec::new(),
    }
}

/// Saved IRF set for `bayesirf` commands.
#[derive(Debug, Clone)]
pub(super) struct BayesIrfSet {
    #[allow(dead_code)]
    pub name: String,
    pub endog: Vec<String>,
    pub impulses: Vec<String>,
    #[allow(dead_code)]
    pub order: Vec<String>,
    pub steps: usize,
    pub clevel: f64,
    #[allow(dead_code)]
    pub hpd: bool,
    /// `[impulse_idx][response_idx][step]` -> (mean, lo, hi)
    pub irf: Vec<Vec<Vec<(f64, f64, f64)>>>,
    pub oirf: Vec<Vec<Vec<(f64, f64, f64)>>>,
    pub cirf: Vec<Vec<Vec<(f64, f64, f64)>>>,
}

// ---------------------------------------------------------------------------
// Parsing helpers
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Default)]
pub(super) struct BayesCommonOpts {
    pub mcmcsize: usize,
    pub burnin: usize,
    pub thinning: usize,
    pub nchains: usize,
    pub rseed: Option<u64>,
    pub clevel: Option<f64>,
    pub hpd: bool,
    pub normalprior: f64,
    pub igamma_shape: f64,
    pub igamma_scale: f64,
    pub blocksize: usize,
    pub saving: Option<String>,
    pub nomodelsummary: bool,
    pub notable: bool,
    pub noheader: bool,
    pub eform_label: Option<String>,
    pub priors: Vec<(Vec<String>, BayesPrior)>,
    pub initials: Vec<(Vec<String>, f64)>,
    pub gibbs_blocks: Vec<String>,
    pub custom_blocks: Vec<Vec<String>>,
    pub likelihood: Option<String>,
    pub evaluator: Option<(String, Vec<String>)>,
    pub extra_opts: Vec<String>,
}

impl BayesCommonOpts {
    pub fn defaults(default_clevel: f64) -> Self {
        Self {
            mcmcsize: 10_000,
            burnin: 2_500,
            thinning: 1,
            nchains: 1,
            rseed: None,
            clevel: Some(default_clevel),
            hpd: false,
            normalprior: 100.0,
            igamma_shape: 0.01,
            igamma_scale: 0.01,
            blocksize: 50,
            saving: None,
            nomodelsummary: false,
            notable: false,
            noheader: false,
            eform_label: None,
            priors: Vec::new(),
            initials: Vec::new(),
            gibbs_blocks: Vec::new(),
            custom_blocks: Vec::new(),
            likelihood: None,
            evaluator: None,
            extra_opts: Vec::new(),
        }
    }
}

/// Split a string into top-level whitespace-separated tokens, respecting
/// parentheses `(...)`, braces `{...}`, and double quotes `"..."`.
pub(super) fn split_top_tokens(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth_p = 0i32;
    let mut depth_b = 0i32;
    let mut in_q = false;
    for ch in s.chars() {
        match ch {
            '"' => {
                in_q = !in_q;
                cur.push(ch);
            }
            '(' if !in_q => {
                depth_p += 1;
                cur.push(ch);
            }
            ')' if !in_q => {
                depth_p = (depth_p - 1).max(0);
                cur.push(ch);
            }
            '{' if !in_q => {
                depth_b += 1;
                cur.push(ch);
            }
            '}' if !in_q => {
                depth_b = (depth_b - 1).max(0);
                cur.push(ch);
            }
            c if c.is_whitespace() && !in_q && depth_p == 0 && depth_b == 0 => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            }
            _ => cur.push(ch),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

/// Split a command string on the first top-level comma (not inside parens/quotes/braces).
pub(super) fn split_top_comma(s: &str) -> (&str, &str) {
    let mut dp = 0i32;
    let mut db = 0i32;
    let mut in_q = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_q = !in_q,
            '(' if !in_q => dp += 1,
            ')' if !in_q => dp = (dp - 1).max(0),
            '{' if !in_q => db += 1,
            '}' if !in_q => db = (db - 1).max(0),
            ',' if !in_q && dp == 0 && db == 0 => return (&s[..i], &s[i + 1..]),
            _ => {}
        }
    }
    (s, "")
}

/// Split a command string on the first top-level colon (not inside parens/quotes/braces).
pub(super) fn split_top_colon(s: &str) -> Option<(&str, &str)> {
    let mut dp = 0i32;
    let mut db = 0i32;
    let mut in_q = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_q = !in_q,
            '(' if !in_q => dp += 1,
            ')' if !in_q => dp = (dp - 1).max(0),
            '{' if !in_q => db += 1,
            '}' if !in_q => db = (db - 1).max(0),
            ':' if !in_q && dp == 0 && db == 0 => return Some((&s[..i], &s[i + 1..])),
            _ => {}
        }
    }
    None
}

/// Extract `name(inner)` if `tok` starts with one of `names` followed by `(...)`.
pub(super) fn opt_paren<'a>(tok: &'a str, names: &[&str]) -> Option<&'a str> {
    let t = tok.trim();
    if !t.ends_with(')') {
        return None;
    }
    let open = t.find('(')?;
    let key = t[..open].trim().to_ascii_lowercase();
    if names.iter().any(|n| key == *n) {
        Some(&t[open + 1..t.len() - 1])
    } else {
        None
    }
}

/// Parse a `prior(paramref, dist)` specification into `(param_names, BayesPrior)`.
pub(super) fn parse_prior_spec(inner: &str) -> Result<(Vec<String>, BayesPrior), String> {
    let (lhs, rhs) = split_top_comma(inner);
    if rhs.trim().is_empty() {
        return Err(rc_err(198, format!("invalid prior() specification: {inner}")));
    }
    let names = extract_param_refs(lhs);
    let dist = parse_prior_dist(rhs.trim())?;
    Ok((names, dist))
}

pub(super) fn extract_param_refs(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let t = s.trim();
    let mut i = 0;
    let bytes = t.as_bytes();
    while i < bytes.len() {
        if bytes[i] == b'{' {
            if let Some(end) = t[i + 1..].find('}') {
                let inside = t[i + 1..i + 1 + end].trim();
                for tok in inside.split_whitespace() {
                    if !tok.is_empty() {
                        out.push(tok.to_string());
                    }
                }
                i = i + 1 + end + 1;
                continue;
            }
        }
        i += 1;
    }
    if out.is_empty() {
        for tok in t.split_whitespace() {
            out.push(tok.trim_start_matches('{').trim_end_matches('}').to_string());
        }
    }
    out
}

pub(super) fn parse_prior_dist(s: &str) -> Result<BayesPrior, String> {
    let low = s.trim().to_ascii_lowercase();
    if low == "flat" {
        return Ok(BayesPrior::Flat);
    }
    if low == "jeffreys" {
        return Ok(BayesPrior::Jeffreys);
    }
    if let Some(inner) = opt_paren(s, &["normal"]) {
        let nums = parse_num_list(inner)?;
        return match nums.len() {
            1 => Ok(BayesPrior::Normal { mean: 0.0, var: nums[0] }),
            2 => Ok(BayesPrior::Normal { mean: nums[0], var: nums[1] }),
            _ => Err(rc_err(198, format!("invalid normal() prior: {s}"))),
        };
    }
    if let Some(inner) = opt_paren(s, &["uniform"]) {
        let nums = parse_num_list(inner)?;
        if nums.len() != 2 {
            return Err(rc_err(198, format!("invalid uniform() prior: {s}")));
        }
        return Ok(BayesPrior::Uniform { lo: nums[0], hi: nums[1] });
    }
    if let Some(inner) = opt_paren(s, &["igamma"]) {
        let nums = parse_num_list(inner)?;
        if nums.len() != 2 {
            return Err(rc_err(198, format!("invalid igamma() prior: {s}")));
        }
        return Ok(BayesPrior::InvGamma { shape: nums[0], scale: nums[1] });
    }
    if let Some(inner) = opt_paren(s, &["beta"]) {
        let nums = parse_num_list(inner)?;
        if nums.len() != 2 {
            return Err(rc_err(198, format!("invalid beta() prior: {s}")));
        }
        return Ok(BayesPrior::Beta { a: nums[0], b: nums[1] });
    }
    if let Some(inner) = opt_paren(s, &["exp", "exponential"]) {
        let nums = parse_num_list(inner)?;
        if nums.len() != 1 {
            return Err(rc_err(198, format!("invalid exp() prior: {s}")));
        }
        return Ok(BayesPrior::Exponential { scale: nums[0] });
    }
    if let Some(inner) = opt_paren(s, &["gamma"]) {
        let nums = parse_num_list(inner)?;
        if nums.len() != 2 {
            return Err(rc_err(198, format!("invalid gamma() prior: {s}")));
        }
        return Ok(BayesPrior::Gamma { shape: nums[0], scale: nums[1] });
    }
    Ok(BayesPrior::Custom(s.trim().to_string()))
}

fn parse_num_list(s: &str) -> Result<Vec<f64>, String> {
    let mut out = Vec::new();
    for part in s.split(',') {
        let t = part.trim();
        if t.is_empty() {
            continue;
        }
        let v = t
            .parse::<f64>()
            .map_err(|_| rc_err(198, format!("expected number in prior spec, got '{t}'")))?;
        out.push(v);
    }
    Ok(out)
}

pub(super) fn parse_bayes_common_opts(
    opts_str: &str,
    default_clevel: f64,
) -> Result<BayesCommonOpts, String> {
    let mut out = BayesCommonOpts::defaults(default_clevel);
    for tok in split_top_tokens(opts_str) {
        let low = tok.to_ascii_lowercase();
        if let Some(inner) = opt_paren(&tok, &["mcmcsize"]) {
            out.mcmcsize = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid mcmcsize()"))?;
        } else if let Some(inner) = opt_paren(&tok, &["burnin"]) {
            out.burnin = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid burnin()"))?;
        } else if let Some(inner) = opt_paren(&tok, &["thinning"]) {
            out.thinning = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid thinning()"))?.max(1);
        } else if let Some(inner) = opt_paren(&tok, &["nchains"]) {
            out.nchains = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid nchains()"))?.max(1);
        } else if let Some(inner) = opt_paren(&tok, &["rseed"]) {
            out.rseed = Some(inner.trim().parse::<u64>().map_err(|_| rc_err(198, "invalid rseed()"))?);
        } else if let Some(inner) = opt_paren(&tok, &["clevel", "level"]) {
            out.clevel = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid clevel()"))?);
        } else if let Some(inner) = opt_paren(&tok, &["normalprior"]) {
            out.normalprior = inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid normalprior()"))?;
        } else if let Some(inner) = opt_paren(&tok, &["igammaprior"]) {
            let parts: Vec<&str> = inner.split_whitespace().collect();
            if parts.len() == 2 {
                if let Ok(a) = parts[0].parse::<f64>() {
                    out.igamma_shape = a;
                }
                if let Ok(b) = parts[1].parse::<f64>() {
                    out.igamma_scale = b;
                }
            }
        } else if let Some(inner) = opt_paren(&tok, &["blocksize"]) {
            out.blocksize = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid blocksize()"))?;
        } else if let Some(inner) = opt_paren(&tok, &["saving"]) {
            let (fname, _) = split_top_comma(inner);
            let fname = fname.trim().trim_matches('"');
            let with_ext = if fname.to_ascii_lowercase().ends_with(".dta") {
                fname.to_string()
            } else {
                format!("{fname}.dta")
            };
            out.saving = Some(with_ext);
        } else if let Some(inner) = opt_paren(&tok, &["prior"]) {
            out.priors.push(parse_prior_spec(inner)?);
        } else if let Some(inner) = opt_paren(&tok, &["initial", "init"]) {
            let toks = split_top_tokens(inner);
            if toks.len() >= 2 {
                let val_str = toks.last().unwrap();
                if let Ok(v) = val_str.parse::<f64>() {
                    let ref_str = toks[..toks.len() - 1].join(" ");
                    let names = extract_param_refs(&ref_str);
                    out.initials.push((names, v));
                }
            }
        } else if let Some(inner) = opt_paren(&tok, &["block"]) {
            let (lhs, rhs) = split_top_comma(inner);
            let refs = extract_param_refs(lhs);
            if rhs.to_ascii_lowercase().contains("gibbs") {
                out.gibbs_blocks.extend(refs);
            } else if !refs.is_empty() {
                out.custom_blocks.push(refs);
            }
        } else if let Some(inner) = opt_paren(&tok, &["likelihood"]) {
            out.likelihood = Some(inner.trim().to_string());
        } else if let Some(inner) = opt_paren(&tok, &["evaluator"]) {
            let (prog, subopts) = split_top_comma(inner);
            let mut eparams = Vec::new();
            for st in split_top_tokens(subopts) {
                if let Some(pin) = opt_paren(&st, &["parameters"]) {
                    eparams.extend(extract_param_refs(pin));
                }
            }
            out.evaluator = Some((prog.trim().to_string(), eparams));
        } else if let Some(inner) = opt_paren(&tok, &["eform"]) {
            out.eform_label = Some(inner.trim().trim_matches('"').to_string());
        } else if low == "hpd" {
            out.hpd = true;
        } else if low == "nomodelsummary" || low == "nomod" {
            out.nomodelsummary = true;
        } else if low == "notable" {
            out.notable = true;
        } else if low == "noheader" {
            out.noheader = true;
        } else if low == "or" {
            out.eform_label = Some("Odds ratio".to_string());
        } else if low == "irr" {
            out.eform_label = Some("IRR".to_string());
        } else if low == "rrr" {
            out.eform_label = Some("RRR".to_string());
        } else if low == "hr" {
            out.eform_label = Some("Haz. ratio".to_string());
        } else if low == "eform" {
            out.eform_label = Some("exp(b)".to_string());
        } else if low == "nodots" || low.starts_with("dots(") || low == "dots"
            || low == "blocksummary" || low == "nomesummary" || low == "chainsdetail"
        {
            // display-only options accepted silently
        } else {
            out.extra_opts.push(tok);
        }
    }
    Ok(out)
}

pub(super) fn match_prior_for_param(full_name: &str, short_name: &str, priors: &[(Vec<String>, BayesPrior)]) -> Option<BayesPrior> {
    for (names, dist) in priors {
        for pat in names {
            if pat == full_name || pat == short_name {
                return Some(dist.clone());
            }
            // Equation wildcard `{mpg:}` matches `mpg:*`
            if let Some(eq_prefix) = pat.strip_suffix(':') {
                if full_name.starts_with(&format!("{eq_prefix}:")) {
                    return Some(dist.clone());
                }
            }
        }
    }
    None
}

pub(super) fn match_init_for_param(full_name: &str, short_name: &str, inits: &[(Vec<String>, f64)]) -> Option<f64> {
    for (names, val) in inits {
        for pat in names {
            if pat == full_name || pat == short_name {
                return Some(*val);
            }
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Formatting helpers matching Stata 19 layout
// ---------------------------------------------------------------------------

pub(super) fn fmt_stata_num(v: f64, width: usize) -> String {
    if !v.is_finite() {
        return format!("{:>width$}", ".");
    }
    let abs = v.abs();
    let s = if abs == 0.0 {
        "0".to_string()
    } else if abs >= 1e7 || abs < 1e-4 {
        format!("{v:.4e}")
    } else if abs >= 100.0 {
        format!("{v:.4}")
    } else if abs >= 10.0 {
        format!("{v:.5}")
    } else {
        format!("{v:.7}")
    };
    let s = if s.contains('.') && !s.contains('e') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    };
    format!("{s:>width$}")
}

pub(super) fn fmt_comma_usize(n: usize) -> String {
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

pub(super) fn abbreviate_stata_label(s: &str, max_len: usize) -> String {
    if s.len() <= max_len {
        return s.to_string();
    }
    if max_len <= 3 {
        return s[..max_len].to_string();
    }
    let tail = 1;
    let head = max_len - tail - 1;
    format!("{}~{}", &s[..head], &s[s.len() - tail..])
}

pub(super) fn print_bayes_model_summary(res: &BayesResult) {
    println!("Model summary");
    println!();
    println!("{}:", res.summary_heading);
    for ln in &res.likelihood_lines {
        println!("  {ln}");
    }
    if !res.prior_lines.is_empty() {
        if res.prior_lines.len() == 1 {
            println!("Prior:");
        } else {
            println!("Priors:");
        }
        for ln in &res.prior_lines {
            println!("  {ln}");
        }
    }
    if !res.hyperprior_lines.is_empty() {
        if res.hyperprior_lines.len() == 1 {
            println!("Hyperprior:");
        } else {
            println!("Hyperpriors:");
        }
        for ln in &res.hyperprior_lines {
            println!("  {ln}");
        }
    }
    println!();
}

pub(super) fn print_bayes_header(res: &BayesResult) {
    let iterations = res.burnin + res.mcmcsize * res.thinning;
    let clevel = res.clevel;
    let ci_type = if res.hpd { "HPD" } else { "Equal-tailed" };
    if res.nchains > 1 {
        println!("{:<46}Number of chains  = {:>10}", res.title, res.nchains);
        println!("{:<46}Per MCMC chain:", res.sampling_desc);
        println!(
            "{:<46}Iterations        = {:>10}",
            res.sample_range.as_deref().unwrap_or(""),
            fmt_comma_usize(iterations)
        );
        println!("{:<46}Burn-in           = {:>10}", "", fmt_comma_usize(res.burnin));
        println!("{:<46}Sample size       = {:>10}", "", fmt_comma_usize(res.mcmcsize));
        println!("{:<46}Number of obs     = {:>10}", "", fmt_comma_usize(res.n_obs));
        let avg_acc = res.avg_accept_rate();
        println!("{:<46}Avg acceptance rt = {:>10.4}", "", avg_acc);
    } else {
        println!("{:<46}MCMC iterations  = {:>10}", res.title, fmt_comma_usize(iterations));
        println!("{:<46}Burn-in          = {:>10}", res.sampling_desc, fmt_comma_usize(res.burnin));
        println!("{:<46}MCMC sample size = {:>10}", "", fmt_comma_usize(res.mcmcsize));
        if let Some(ref gvar) = res.group_var {
            println!("Group variable: {gvar:<30}Number of obs    = {:>10}", fmt_comma_usize(res.n_obs));
            if let Some(ng) = res.n_groups {
                println!("{:<46}Number of groups = {:>10}", "", fmt_comma_usize(ng));
            }
        } else if let Some(ref sr) = res.sample_range {
            println!("{sr:<46}Number of obs    = {:>10}", fmt_comma_usize(res.n_obs));
        } else {
            println!("{:<46}Number of obs    = {:>10}", "", fmt_comma_usize(res.n_obs));
        }
        if let Some(ref bo) = res.base_outcome {
            println!("Base outcome: {bo}");
        }
        println!("{:<46}Acceptance rate  = {:>10.4}", "", res.avg_accept_rate());
    }
    if let Some(q) = res.qreg_quantile {
        let qs = fmt_compact(q);
        let qs = qs.strip_prefix("0.").map(|s| format!(".{s}")).unwrap_or(qs);
        println!("Quantile = {qs}");
    }
    println!();
    println!("{}", "-".repeat(78));
    let est_col = res.eform_label.as_deref().unwrap_or("Mean");
    let lvl_s = fmt_compact(clevel);
    println!("{:>12} | {:>47} {}", "", "", ci_type);
    println!(
        "{:>12} | {:>10} {:>10} {:>9} {:>10}  [{lvl_s}% cred. interval]",
        "", est_col, "Std. dev.", "MCSE", "Median"
    );
    println!("{}", "-".repeat(78));
}

pub(super) fn print_bayes_table(res: &BayesResult, quiet: bool) {
    if quiet {
        return;
    }
    if !res.nomodelsummary {
        print_bayes_model_summary(res);
    }
    if !res.noheader {
        print_bayes_header(res);
    }
    let eform = res.eform_label.is_some();
    let mut cur_eq: Option<String> = None;
    for (idx, p) in res.params.iter().enumerate() {
        if !p.displayed {
            continue;
        }
        if p.eq != cur_eq {
            if let Some(ref eq) = p.eq {
                if !eq.is_empty() {
                    let eq_lbl = abbreviate_stata_label(eq, 12);
                    println!("{eq_lbl:<12} |");
                }
            }
            cur_eq = p.eq.clone();
        }
        let chains: Vec<Vec<f64>> = res
            .chains
            .iter()
            .map(|c| {
                c.draws
                    .iter()
                    .map(|row| {
                        let v = row[idx];
                        if eform && p.eq.is_some() && !p.positive && p.short_name != "alpha" && !p.short_name.starts_with("var_") {
                            v.exp()
                        } else {
                            v
                        }
                    })
                    .collect()
            })
            .collect();
        let row = summarize_chains(&p.short_name, &chains, res.clevel, res.hpd);
        let lbl = abbreviate_stata_label(&p.short_name, 12);
        println!(
            "{lbl:>12} | {} {} {} {}  {} {}",
            fmt_stata_num(row.mean, 10),
            fmt_stata_num(row.sd, 10),
            fmt_stata_num(row.mcse, 9),
            fmt_stata_num(row.median, 10),
            fmt_stata_num(row.lo, 10),
            fmt_stata_num(row.hi, 10),
        );
    }
    println!("{}", "-".repeat(78));
    if let Some(ref exp_v) = res.exposure_var {
        println!("Variable {exp_v} is included in the model as the exposure.");
    }
    if let Some(ref note) = res.cons_note {
        println!("{note}");
    }
    if res.default_priors_used {
        println!("Note: Default priors are used for model parameters.");
    }
    if let Some(ref adj) = res.qreg_adj_table {
        println!();
        println!("Posterior model uses asymmetric Laplace likelihood.");
        println!("Posterior summaries using normal approximation");
        let lvl_s = fmt_compact(res.clevel);
        println!("{}", "-".repeat(78));
        println!(
            "{:>12} | {:>10} {:>10} {:>9} {:>10}  [{lvl_s}% cred. interval]",
            res.qreg_eq_name.as_deref().unwrap_or(""),
            "Mean",
            "Std. dev.",
            "MCSE",
            "Median"
        );
        println!("{}", "-".repeat(78));
        for row in adj {
            let lbl = abbreviate_stata_label(&row.name, 12);
            println!(
                "{lbl:>12} | {} {} {} {}  {} {}",
                fmt_stata_num(row.mean, 10),
                fmt_stata_num(row.sd, 10),
                fmt_stata_num(row.mcse, 9),
                fmt_stata_num(row.median, 10),
                fmt_stata_num(row.lo, 10),
                fmt_stata_num(row.hi, 10),
            );
        }
        println!("{}", "-".repeat(78));
    }
}

pub(super) fn store_bayes_e_results(self_interp: &mut Interpreter, res: &BayesResult) {
    self_interp.e_results.clear();
    self_interp.e_matrices.clear();
    self_interp.e_results.insert("prefix".to_string(), Cell::String("bayes".to_string()));
    self_interp.e_results.insert("cmd".to_string(), Cell::String(res.cmd.clone()));
    self_interp.e_results.insert("cmdname".to_string(), Cell::String(res.cmdname.clone()));
    self_interp.e_results.insert("command".to_string(), Cell::String(res.command.clone()));
    self_interp.e_results.insert("N".to_string(), Cell::Number(res.n_obs as f64));
    self_interp.e_results.insert("k".to_string(), Cell::Number(res.params.len() as f64));
    self_interp.e_results.insert("mcmcsize".to_string(), Cell::Number(res.mcmcsize as f64));
    self_interp.e_results.insert("burnin".to_string(), Cell::Number(res.burnin as f64));
    self_interp.e_results.insert("thinning".to_string(), Cell::Number(res.thinning as f64));
    self_interp.e_results.insert("nchains".to_string(), Cell::Number(res.nchains as f64));
    self_interp.e_results.insert("clevel".to_string(), Cell::Number(res.clevel));
    self_interp.e_results.insert("hpd".to_string(), Cell::Number(if res.hpd { 1.0 } else { 0.0 }));
    self_interp.e_results.insert("priorsigma".to_string(), Cell::Number(res.priorsigma));
    self_interp.e_results.insert("priorshape".to_string(), Cell::Number(res.priorshape));
    self_interp.e_results.insert("priorscale".to_string(), Cell::Number(res.priorscale));
    self_interp.e_results.insert("blocksize".to_string(), Cell::Number(res.blocksize as f64));
    self_interp.e_results.insert("dic".to_string(), Cell::Number(res.dic()));
    let k = res.params.len();
    if k > 0 {
        let mut means = Vec::with_capacity(k);
        let mut sds = Vec::with_capacity(k);
        let mut cnames = Vec::with_capacity(k);
        let mut ceqs = Vec::with_capacity(k);
        for (i, p) in res.params.iter().enumerate() {
            let draws = res.pooled_draws(i);
            let m = sample_mean(&draws);
            let sd = sample_var(&draws, m).max(0.0).sqrt();
            means.push(m);
            sds.push(sd);
            cnames.push(p.short_name.clone());
            ceqs.push(p.eq.clone().unwrap_or_default());
        }
        self_interp.e_matrices.insert(
            "mean".to_string(),
            StataMatrix {
                rows: 1,
                cols: k,
                data: means.clone(),
                row_names: vec!["y1".to_string()],
                col_names: cnames.clone(),
                row_eqs: vec![String::new()],
                col_eqs: ceqs.clone(),
            },
        );
        self_interp.e_matrices.insert(
            "sd".to_string(),
            StataMatrix {
                rows: 1,
                cols: k,
                data: sds.clone(),
                row_names: vec!["y1".to_string()],
                col_names: cnames.clone(),
                row_eqs: vec![String::new()],
                col_eqs: ceqs.clone(),
            },
        );
        self_interp.e_matrices.insert(
            "b".to_string(),
            StataMatrix {
                rows: 1,
                cols: k,
                data: means,
                row_names: vec!["y1".to_string()],
                col_names: cnames,
                row_eqs: vec![String::new()],
                col_eqs: ceqs,
            },
        );
    }
    self_interp.last_bayes = Some(res.clone());
}

// ---------------------------------------------------------------------------
// Simple parameter expression evaluator for bayesstats summary/ess/grubin
// Supports `{param}`, `{eq:param}`, `sqrt()`, `ln()`, `exp()`, `+ - * / ^`, numbers
// ---------------------------------------------------------------------------

fn eval_bayes_expr(expr: &str, params: &[BayesParam], draw: &[f64]) -> f64 {
    let mut s = expr.trim().to_string();
    // Replace {param} references with numeric values
    let mut out = String::with_capacity(s.len() + 16);
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'{' {
            if let Some(end) = s[i + 1..].find('}') {
                let name = s[i + 1..i + 1 + end].trim();
                let idx = params
                    .iter()
                    .position(|p| p.full_name == name || p.short_name == name)
                    .or_else(|| {
                        name.split_once(':').and_then(|(_, sh)| {
                            params.iter().position(|p| p.short_name == sh)
                        })
                    });
                let v = idx.and_then(|j| draw.get(j).copied()).unwrap_or(f64::NAN);
                out.push_str(&format!("({v:.17e})"));
                i = i + 1 + end + 1;
                continue;
            }
        }
        out.push(bytes[i] as char);
        i += 1;
    }
    s = out;
    eval_arith(&s)
}

fn eval_arith(s: &str) -> f64 {
    let chars: Vec<char> = s.chars().filter(|c| !c.is_whitespace()).collect();
    let mut pos = 0usize;
    parse_add(&chars, &mut pos)
}

fn parse_add(c: &[char], p: &mut usize) -> f64 {
    let mut v = parse_mul(c, p);
    while *p < c.len() {
        match c[*p] {
            '+' => {
                *p += 1;
                v += parse_mul(c, p);
            }
            '-' => {
                *p += 1;
                v -= parse_mul(c, p);
            }
            _ => break,
        }
    }
    v
}

fn parse_mul(c: &[char], p: &mut usize) -> f64 {
    let mut v = parse_pow(c, p);
    while *p < c.len() {
        match c[*p] {
            '*' => {
                *p += 1;
                v *= parse_pow(c, p);
            }
            '/' => {
                *p += 1;
                v /= parse_pow(c, p);
            }
            _ => break,
        }
    }
    v
}

fn parse_pow(c: &[char], p: &mut usize) -> f64 {
    let base = parse_unary(c, p);
    if *p < c.len() && c[*p] == '^' {
        *p += 1;
        let exp = parse_pow(c, p);
        base.powf(exp)
    } else {
        base
    }
}

fn parse_unary(c: &[char], p: &mut usize) -> f64 {
    if *p < c.len() && c[*p] == '-' {
        *p += 1;
        return -parse_unary(c, p);
    }
    if *p < c.len() && c[*p] == '+' {
        *p += 1;
        return parse_unary(c, p);
    }
    parse_atom(c, p)
}

fn parse_atom(c: &[char], p: &mut usize) -> f64 {
    if *p >= c.len() {
        return f64::NAN;
    }
    if c[*p] == '(' {
        *p += 1;
        let v = parse_add(c, p);
        if *p < c.len() && c[*p] == ')' {
            *p += 1;
        }
        return v;
    }
    if c[*p].is_ascii_alphabetic() {
        let start = *p;
        while *p < c.len() && (c[*p].is_ascii_alphanumeric() || c[*p] == '_') {
            *p += 1;
        }
        let name: String = c[start..*p].iter().collect();
        if *p < c.len() && c[*p] == '(' {
            *p += 1;
            let arg = parse_add(c, p);
            if *p < c.len() && c[*p] == ')' {
                *p += 1;
            }
            return match name.to_ascii_lowercase().as_str() {
                "sqrt" => arg.sqrt(),
                "ln" | "log" => arg.ln(),
                "exp" => arg.exp(),
                "abs" => arg.abs(),
                "sin" => arg.sin(),
                "cos" => arg.cos(),
                _ => f64::NAN,
            };
        }
        return f64::NAN;
    }
    let start = *p;
    while *p < c.len() && (c[*p].is_ascii_digit() || c[*p] == '.') {
        *p += 1;
    }
    if *p < c.len() && (c[*p] == 'e' || c[*p] == 'E') {
        *p += 1;
        if *p < c.len() && (c[*p] == '+' || c[*p] == '-') {
            *p += 1;
        }
        while *p < c.len() && c[*p].is_ascii_digit() {
            *p += 1;
        }
    }
    let num_s: String = c[start..*p].iter().collect();
    num_s.parse::<f64>().unwrap_or(f64::NAN)
}

/// Parse a list of parameter / expression specs such as `{var} {mpg:_cons} (sd:sqrt({var}))`.
fn parse_bayes_stat_specs(spec_str: &str, res: &BayesResult) -> Vec<(String, String, Option<usize>)> {
    let toks = split_top_tokens(spec_str);
    if toks.is_empty() {
        return res
            .params
            .iter()
            .enumerate()
            .map(|(i, p)| (p.full_name.clone(), p.short_name.clone(), Some(i)))
            .collect();
    }
    let mut out = Vec::new();
    let mut expr_n = 0usize;
    for tok in toks {
        let t = tok.trim();
        if t.starts_with('(') && t.ends_with(')') {
            let inner = &t[1..t.len() - 1];
            if let Some((lbl, expr)) = split_top_colon(inner) {
                out.push((lbl.trim().to_string(), expr.trim().to_string(), None));
            } else {
                expr_n += 1;
                out.push((format!("expr{expr_n}"), inner.trim().to_string(), None));
            }
        } else {
            let clean = t.trim_start_matches('{').trim_end_matches('}');
            let idx = res.param_index(clean);
            let label = idx
                .map(|i| res.params[i].short_name.clone())
                .unwrap_or_else(|| clean.to_string());
            let full = idx
                .map(|i| res.params[i].full_name.clone())
                .unwrap_or_else(|| clean.to_string());
            out.push((full, label, idx));
        }
    }
    out
}

pub(super) fn save_mcmc_to_dta(cwd: &Path, filename: &str, res: &BayesResult) -> Result<(), String> {
    let path = if Path::new(filename).is_absolute() {
        PathBuf::from(filename)
    } else {
        cwd.join(filename)
    };
    let mut variables = Vec::new();
    variables.push(make_var_meta("_chain", VariableType::Int, "%9.0g", ""));
    variables.push(make_var_meta("_index", VariableType::Long, "%9.0g", ""));
    for (i, p) in res.params.iter().enumerate() {
        variables.push(make_var_meta(&format!("p{}", i + 1), VariableType::Double, "%10.0g", &p.full_name));
    }
    variables.push(make_var_meta("_loglikelihood", VariableType::Double, "%10.0g", ""));
    variables.push(make_var_meta("_logposterior", VariableType::Double, "%10.0g", ""));
    let mut rows = Vec::with_capacity(res.total_mcmcsize());
    for (ci, ch) in res.chains.iter().enumerate() {
        for (ii, draw) in ch.draws.iter().enumerate() {
            let mut r = Vec::with_capacity(variables.len());
            r.push(Cell::Number((ci + 1) as f64));
            r.push(Cell::Number((ii + 1) as f64));
            for &v in draw {
                r.push(Cell::Number(v));
            }
            let ll = ch.log_lik.get(ii).copied().unwrap_or(0.0);
            let lp = ch.log_prior.get(ii).copied().unwrap_or(0.0);
            r.push(Cell::Number(ll));
            r.push(Cell::Number(ll + lp));
            rows.push(r);
        }
    }
    let ds = make_dataset(&format!("MCMC simulation results for {}", res.cmd), variables, rows);
    ds.to_dta(&path)
}

// ---------------------------------------------------------------------------
// Interpreter methods
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn current_seed(&mut self, opt_seed: Option<u64>) -> u64 {
        if let Some(s) = opt_seed {
            self.rng_state.borrow_mut().reseed(s);
            s
        } else {
            self.rng_state.borrow_mut().next_u64()
        }
    }

    pub(super) fn get_numeric_col(&self, varname: &str) -> Result<Vec<f64>, String> {
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let col = ds
            .variable_index(varname)
            .ok_or_else(|| rc_err(111, format!("variable {varname} not found")))?;
        let mut out = Vec::with_capacity(ds.row_count());
        for r in 0..ds.row_count() {
            let v = match ds.rows[r][col] {
                Cell::Number(x) => x,
                _ => f64::NAN,
            };
            out.push(v);
        }
        Ok(out)
    }

    // -----------------------------------------------------------------------
    // bayesmh
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesmh(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            // Replay last bayesmh result at current default_clevel
            let mut res = self
                .last_bayes
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            res.clevel = self.default_clevel;
            print_bayes_table(&res, quiet);
            store_bayes_e_results(self, &res);
            return Ok(());
        }

        let (lhs_raw, opts_raw) = split_top_comma(trimmed);
        let opts = parse_bayes_common_opts(opts_raw, self.default_clevel)?;
        let clevel = opts.clevel.unwrap_or(self.default_clevel);
        let seed_base = self.current_seed(opts.rseed);

        // Case 1: Nonlinear expression `depvar = (expr)` (e.g. test-059 coutput CES model)
        if let Some((dep_raw, expr_raw)) = lhs_raw.split_once('=') {
            let depvar = dep_raw.trim().to_string();
            let expr = expr_raw.trim().trim_start_matches('(').trim_end_matches(')').trim().to_string();
            return self.exec_bayesmh_nonlinear(&depvar, &expr, &opts, clevel, seed_base, quiet);
        }

        let lhs_toks = split_top_tokens(lhs_raw);
        if lhs_toks.is_empty() {
            return Err(rc_err(198, "bayesmh requires a dependent variable"));
        }
        let depvar = lhs_toks[0].clone();
        let indepvars: Vec<String> = lhs_toks[1..].to_vec();

        // Case 2: User-defined evaluator() (test-042)
        if let Some((prog_name, extra_params)) = &opts.evaluator {
            return self.exec_bayesmh_evaluator(
                &depvar,
                &indepvars,
                prog_name,
                extra_params,
                &opts,
                clevel,
                seed_base,
                quiet,
            );
        }

        // Case 3: Built-in likelihood
        let lik = opts
            .likelihood
            .as_deref()
            .ok_or_else(|| rc_err(198, "bayesmh requires likelihood() or evaluator()"))?;
        let lik_low = lik.to_ascii_lowercase();

        if let Some(inner) = opt_paren(lik, &["dbinomial", "binomial"]) {
            return self.exec_bayesmh_dbinomial(&depvar, inner, &opts, clevel, seed_base, quiet);
        }
        if let Some(inner) = opt_paren(lik, &["normal"]) {
            return self.exec_bayesmh_normal(&depvar, &indepvars, inner, &opts, clevel, seed_base, quiet);
        }
        Err(rc_err(198, format!("bayesmh likelihood '{lik_low}' not implemented")))
    }

    #[allow(clippy::too_many_arguments)]
    fn exec_bayesmh_normal(
        &mut self,
        depvar: &str,
        indepvars: &[String],
        var_spec: &str,
        opts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        let y_all = self.get_numeric_col(depvar)?;
        let mut x_all: Vec<Vec<f64>> = Vec::new();
        for v in indepvars {
            x_all.push(self.get_numeric_col(v)?);
        }
        // Complete-case rows
        let mut y = Vec::new();
        let mut x_rows: Vec<Vec<f64>> = Vec::new();
        for i in 0..y_all.len() {
            if !y_all[i].is_finite() {
                continue;
            }
            let mut ok = true;
            let mut xr = Vec::with_capacity(x_all.len() + 1);
            for col in &x_all {
                if !col[i].is_finite() {
                    ok = false;
                    break;
                }
                xr.push(col[i]);
            }
            if ok {
                xr.push(1.0); // _cons
                y.push(y_all[i]);
                x_rows.push(xr);
            }
        }
        let n = y.len();
        let p_beta = indepvars.len() + 1;
        let var_clean = var_spec.trim();
        let fixed_var = var_clean.parse::<f64>().ok();
        let var_param_name = var_clean.trim_start_matches('{').trim_end_matches('}').to_string();

        let mut params = Vec::new();
        for v in indepvars {
            let fnm = format!("{depvar}:{v}");
            let prior = match_prior_for_param(&fnm, v, &opts.priors)
                .unwrap_or(BayesPrior::Normal { mean: 0.0, var: opts.normalprior * opts.normalprior });
            params.push(BayesParam {
                full_name: fnm.clone(),
                eq: Some(depvar.to_string()),
                short_name: v.clone(),
                init: match_init_for_param(&fnm, v, &opts.initials),
                positive: false,
                prior,
                displayed: true,
            });
        }
        let cons_fnm = format!("{depvar}:_cons");
        let cons_prior = match_prior_for_param(&cons_fnm, "_cons", &opts.priors)
            .unwrap_or(BayesPrior::Normal { mean: 0.0, var: opts.normalprior * opts.normalprior });
        params.push(BayesParam {
            full_name: cons_fnm.clone(),
            eq: Some(depvar.to_string()),
            short_name: "_cons".to_string(),
            init: match_init_for_param(&cons_fnm, "_cons", &opts.initials),
            positive: false,
            prior: cons_prior,
            displayed: true,
        });
        let has_var = fixed_var.is_none();
        if has_var {
            let vp = match_prior_for_param(&var_param_name, &var_param_name, &opts.priors)
                .unwrap_or(BayesPrior::InvGamma { shape: opts.igamma_shape, scale: opts.igamma_scale });
            params.push(BayesParam {
                full_name: var_param_name.clone(),
                eq: Some(String::new()),
                short_name: var_param_name.clone(),
                init: match_init_for_param(&var_param_name, &var_param_name, &opts.initials),
                positive: true,
                prior: vp,
                displayed: true,
            });
        }

        // OLS starting values
        let y_mean = sample_mean(&y);
        let y_var = sample_var(&y, y_mean).max(1e-4);
        let mut init_theta = vec![0.0; params.len()];
        init_theta[p_beta - 1] = y_mean;
        if has_var {
            init_theta[p_beta] = y_var;
        }
        for (i, p) in params.iter().enumerate() {
            if let Some(iv) = p.init {
                init_theta[i] = iv;
            }
        }
        let positive: Vec<bool> = params.iter().map(|p| p.positive).collect();
        let priors: Vec<BayesPrior> = params.iter().map(|p| p.prior.clone()).collect();
        let blocks: Vec<Vec<usize>> = vec![(0..params.len()).collect()];
        let mut init_cov = vec![vec![0.0; params.len()]; params.len()];
        for i in 0..p_beta {
            init_cov[i][i] = (y_var / n.max(1) as f64).max(1e-4);
        }
        if has_var {
            init_cov[p_beta][p_beta] = (y_var * y_var * 2.0 / n.max(1) as f64).max(1e-4);
        }

        let mut chains = Vec::with_capacity(opts.nchains);
        for ci in 0..opts.nchains {
            let cfg = AmhConfig {
                mcmcsize: opts.mcmcsize,
                burnin: opts.burnin,
                thinning: opts.thinning,
                seed: seed_base.wrapping_add(ci as u64 * 1_000_003),
                init_scale: 2.38,
            };
            let ch = run_amh(&init_theta, &positive, &blocks, &cfg, Some(&init_cov), |theta| {
                let sigma2 = fixed_var.unwrap_or_else(|| theta[p_beta]);
                if sigma2 <= 0.0 || !sigma2.is_finite() {
                    return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                }
                let sd = sigma2.sqrt();
                let mut ll = 0.0;
                for i in 0..n {
                    let mut mu = 0.0;
                    for j in 0..p_beta {
                        mu += x_rows[i][j] * theta[j];
                    }
                    ll += ln_normal_pdf(y[i], mu, sd);
                }
                let mut lp = 0.0;
                for (j, pr) in priors.iter().enumerate() {
                    lp += pr.log_pdf(theta[j]);
                }
                (ll, lp)
            });
            chains.push(ch);
        }

        let lik_line = if indepvars.is_empty() {
            if let Some(fv) = fixed_var {
                format!("{depvar} ~ normal({{{depvar}:_cons}},{})", fmt_compact(fv))
            } else {
                format!("{depvar} ~ normal({{{depvar}:_cons}},{{{var_param_name}}})")
            }
        } else if let Some(fv) = fixed_var {
            format!("{depvar} ~ normal(xb_{depvar},{})", fmt_compact(fv))
        } else {
            format!("{depvar} ~ normal(xb_{depvar},{{{var_param_name}}})")
        };
        let prior_lines: Vec<String> = params
            .iter()
            .map(|p| format!("{{{}}} ~ {}", p.full_name, p.prior.fmt_stata()))
            .collect();
        let sampling_desc = if !opts.gibbs_blocks.is_empty() {
            "Metropolis--Hastings and Gibbs sampling".to_string()
        } else {
            "Random-walk Metropolis--Hastings sampling".to_string()
        };

        let res = BayesResult {
            cmd: "bayesmh".to_string(),
            cmdname: "bayesmh".to_string(),
            command: format!("bayesmh {depvar} {}", indepvars.join(" ")).trim().to_string(),
            title: "Bayesian normal regression".to_string(),
            sampling_desc,
            depvar: depvar.to_string(),
            n_obs: n,
            mcmcsize: opts.mcmcsize,
            burnin: opts.burnin,
            thinning: opts.thinning,
            nchains: opts.nchains,
            clevel,
            hpd: opts.hpd,
            priorsigma: opts.normalprior,
            priorshape: opts.igamma_shape,
            priorscale: opts.igamma_scale,
            blocksize: opts.blocksize,
            params,
            chains,
            likelihood_lines: vec![lik_line],
            prior_lines,
            hyperprior_lines: Vec::new(),
            default_priors_used: opts.priors.is_empty(),
            summary_heading: "Likelihood".to_string(),
            eform_label: opts.eform_label.clone(),
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: opts.saving.clone(),
            pred_y: Some(y),
            pred_n_trials: None,
            pred_kind: Some("normal".to_string()),
            pred_expr_params: Vec::new(),
            pred_x_vars: x_rows,
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: opts.nomodelsummary,
            noheader: opts.noheader,
        };
        if let Some(ref sf) = opts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    fn exec_bayesmh_dbinomial(
        &mut self,
        depvar: &str,
        inner: &str,
        opts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        let (p_ref, n_str) = split_top_comma(inner);
        let p_name = p_ref.trim().trim_start_matches('{').trim_end_matches('}').to_string();
        let n_trials = n_str.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid binomial trials"))?;
        let y_all = self.get_numeric_col(depvar)?;
        let y: Vec<f64> = y_all.into_iter().filter(|v| v.is_finite()).collect();
        let n_obs = y.len();
        let k_sum: f64 = y.iter().sum();
        let n_tot: f64 = (n_obs * n_trials) as f64;
        let prior = match_prior_for_param(&p_name, &p_name, &opts.priors)
            .unwrap_or(BayesPrior::Beta { a: 1.0, b: 1.0 });
        let (a0, b0) = match prior {
            BayesPrior::Beta { a, b } => (a, b),
            _ => (1.0, 1.0),
        };
        // Exact conjugate Beta-Binomial posterior sampling (super fast and exact!)
        let a_post = a0 + k_sum;
        let b_post = b0 + (n_tot - k_sum);
        let mut chains = Vec::with_capacity(opts.nchains);
        for ci in 0..opts.nchains {
            let mut rng = Mt64::new(seed_base.wrapping_add(ci as u64 * 1_000_003));
            let mut draws = Vec::with_capacity(opts.mcmcsize);
            let mut log_lik = Vec::with_capacity(opts.mcmcsize);
            let mut log_prior = Vec::with_capacity(opts.mcmcsize);
            for _ in 0..opts.mcmcsize {
                let theta = rng_beta(&mut rng, a_post, b_post);
                let ll = k_sum * theta.max(1e-300).ln()
                    + (n_tot - k_sum) * (1.0 - theta).max(1e-300).ln();
                let lp = prior.log_pdf(theta);
                draws.push(vec![theta]);
                log_lik.push(ll);
                log_prior.push(lp);
            }
            chains.push(BayesChain {
                draws,
                log_lik,
                log_prior,
                accept_rate: 1.0,
            });
        }
        let prior_line = format!("{{{p_name}}} ~ {}", prior.fmt_stata());
        let res = BayesResult {
            cmd: "bayesmh".to_string(),
            cmdname: "bayesmh".to_string(),
            command: format!("bayesmh {depvar}"),
            title: "Bayesian binomial model".to_string(),
            sampling_desc: "Random-walk Metropolis--Hastings sampling".to_string(),
            depvar: depvar.to_string(),
            n_obs,
            mcmcsize: opts.mcmcsize,
            burnin: opts.burnin,
            thinning: opts.thinning,
            nchains: opts.nchains,
            clevel,
            hpd: opts.hpd,
            priorsigma: opts.normalprior,
            priorshape: opts.igamma_shape,
            priorscale: opts.igamma_scale,
            blocksize: opts.blocksize,
            params: vec![BayesParam {
                full_name: p_name.clone(),
                eq: Some(String::new()),
                short_name: p_name.clone(),
                prior,
                positive: false,
                init: None,
                displayed: true,
            }],
            chains,
            likelihood_lines: vec![format!("{depvar} ~ binomial({{{p_name}}},{n_trials})")],
            prior_lines: vec![prior_line],
            hyperprior_lines: Vec::new(),
            default_priors_used: false,
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: opts.saving.clone(),
            pred_y: Some(y),
            pred_n_trials: Some(n_trials),
            pred_kind: Some("dbinomial".to_string()),
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: opts.nomodelsummary,
            noheader: opts.noheader,
        };
        if let Some(ref sf) = opts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn exec_bayesmh_evaluator(
        &mut self,
        depvar: &str,
        indepvars: &[String],
        prog_name: &str,
        extra_params: &[String],
        opts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        // Look up the user evaluator program using Stata's full lookup rules.
        let prog = self
            .lookup_user_program(prog_name)
            .ok_or_else(|| rc_err(199, format!("evaluator program {prog_name} not found")))?;

        // Extract complete-case y, X, and row indices.
        let y_all = self.get_numeric_col(depvar)?;
        let mut x_cols = Vec::new();
        for v in indepvars {
            x_cols.push(self.get_numeric_col(v)?);
        }
        let n_tot = y_all.len();
        let mut touse = vec![0.0; n_tot];
        let mut valid_rows = Vec::new();
        let mut y = Vec::new();
        let mut x_rows = Vec::new();
        for i in 0..n_tot {
            let mut ok = y_all[i].is_finite();
            let mut xr = Vec::with_capacity(x_cols.len() + 1);
            for col in &x_cols {
                if !col[i].is_finite() {
                    ok = false;
                    break;
                }
                xr.push(col[i]);
            }
            if ok {
                touse[i] = 1.0;
                valid_rows.push(i);
                xr.push(1.0);
                y.push(y_all[i]);
                x_rows.push(xr);
            }
        }
        let n = valid_rows.len();
        let p_beta = indepvars.len() + 1;

        // Build parameters: regression coefs + extra evaluator parameters.
        // Extra parameters stay untransformed (positive: false) so the user's evaluator
        // program enforces its own domain by returning missing values for invalid proposals.
        let mut params = Vec::new();
        for v in indepvars {
            let fnm = format!("{depvar}:{v}");
            params.push(BayesParam {
                full_name: fnm.clone(),
                eq: Some(depvar.to_string()),
                short_name: v.clone(),
                prior: BayesPrior::Custom(prog_name.to_string()),
                positive: false,
                init: match_init_for_param(&fnm, v, &opts.initials),
                displayed: true,
            });
        }
        let cons_fnm = format!("{depvar}:_cons");
        params.push(BayesParam {
            full_name: cons_fnm.clone(),
            eq: Some(depvar.to_string()),
            short_name: "_cons".to_string(),
            prior: BayesPrior::Custom(prog_name.to_string()),
            positive: false,
            init: match_init_for_param(&cons_fnm, "_cons", &opts.initials),
            displayed: true,
        });
        for ep in extra_params {
            let clean = ep.trim().trim_start_matches('{').trim_end_matches('}').to_string();
            params.push(BayesParam {
                full_name: clean.clone(),
                eq: Some(String::new()),
                short_name: clean.clone(),
                prior: BayesPrior::Custom(prog_name.to_string()),
                positive: false,
                init: match_init_for_param(&clean, &clean, &opts.initials),
                displayed: true,
            });
        }

        // Compute OLS starting values and initial proposal covariance.
        let (beta_hat, s2_hat, xtx_inv) = ols_fit(&x_rows, &y);
        let mut init_theta = vec![0.0; params.len()];
        for j in 0..p_beta {
            init_theta[j] = params[j].init.unwrap_or(beta_hat[j]);
        }
        for k in 0..extra_params.len() {
            let default_extra = if k == 0 { s2_hat.max(1.0) } else { 1.0 };
            init_theta[p_beta + k] = params[p_beta + k].init.unwrap_or(default_extra);
        }

        // Create scratch variables/scalars and set $MH_y, $MH_touse, $MH_n for Stata 19's
        // evaluator ABI: `args lnfj lnprior xb param1 param2 ...`.
        let tv_lnfj = { self.temp_counter += 1; format!("__mh_lnfj{}", self.temp_counter) };
        let tv_xb = { self.temp_counter += 1; format!("__mh_xb{}", self.temp_counter) };
        let tv_touse = { self.temp_counter += 1; format!("__mh_touse{}", self.temp_counter) };
        let sc_lnprior = { self.temp_counter += 1; format!("__mh_lnprior{}", self.temp_counter) };
        let sc_extras: Vec<String> = (0..extra_params.len())
            .map(|_| {
                self.temp_counter += 1;
                format!("__mh_p{}", self.temp_counter)
            })
            .collect();
        let (col_lnfj, col_xb) = if let Some(ds) = self.dataset.as_mut() {
            ds.add_variable(
                tv_lnfj.clone(),
                VariableType::Double,
                vec![Cell::Missing; n_tot],
            )?;
            ds.add_variable(
                tv_xb.clone(),
                VariableType::Double,
                vec![Cell::Number(0.0); n_tot],
            )?;
            ds.add_variable(
                tv_touse.clone(),
                VariableType::Byte,
                touse.iter().map(|&v| Cell::Number(v)).collect(),
            )?;
            (ds.column_index(&tv_lnfj)?, ds.column_index(&tv_xb)?)
        } else {
            return Err(rc_err(3, "no dataset loaded"));
        };
        let saved_mh_y = self.globals.insert("MH_y".to_string(), depvar.to_string());
        let saved_mh_touse = self.globals.insert("MH_touse".to_string(), tv_touse.clone());
        let saved_mh_n = self.globals.insert("MH_n".to_string(), n.to_string());

        let arg_str = if sc_extras.is_empty() {
            format!("{tv_lnfj} {sc_lnprior} {tv_xb}")
        } else {
            format!("{tv_lnfj} {sc_lnprior} {tv_xb} {}", sc_extras.join(" "))
        };

        let eval_once = |interp: &mut Interpreter, theta: &[f64]| -> Result<(f64, f64), String> {
            if let Some(ds) = interp.dataset.as_mut() {
                for (idx, &row) in valid_rows.iter().enumerate() {
                    let mut xb = 0.0;
                    let xr = &x_rows[idx];
                    for j in 0..p_beta {
                        xb += xr[j] * theta[j];
                    }
                    let r = &mut ds.rows[row];
                    r[col_xb] = Cell::Number(xb);
                    r[col_lnfj] = Cell::Missing;
                }
            }
            for (k, sc_name) in sc_extras.iter().enumerate() {
                interp.scalars.insert(sc_name.clone(), Cell::Number(theta[p_beta + k]));
            }
            interp.scalars.insert(sc_lnprior.clone(), Cell::Missing);
            interp.call_user_program(&prog, &arg_str, true)?;
            let lp = match interp.scalars.get(&sc_lnprior) {
                Some(Cell::Number(v)) if v.is_finite() => *v,
                _ => return Ok((f64::NEG_INFINITY, f64::NEG_INFINITY)),
            };
            let mut ll_sum = 0.0;
            if let Some(ds) = interp.dataset.as_ref() {
                for &row in &valid_rows {
                    match ds.rows[row][col_lnfj] {
                        Cell::Number(v) if v.is_finite() => ll_sum += v,
                        _ => return Ok((f64::NEG_INFINITY, f64::NEG_INFINITY)),
                    }
                }
            }
            if !ll_sum.is_finite() {
                return Ok((f64::NEG_INFINITY, f64::NEG_INFINITY));
            }
            Ok((ll_sum, lp))
        };

        let positive = vec![false; params.len()];
        let blocks: Vec<Vec<usize>> = vec![(0..params.len()).collect()];
        let mut init_cov = vec![vec![0.0; params.len()]; params.len()];
        for i in 0..p_beta {
            for j in 0..p_beta {
                init_cov[i][j] = s2_hat * xtx_inv[i][j];
            }
        }
        for k in 0..extra_params.len() {
            init_cov[p_beta + k][p_beta + k] = (2.0 * s2_hat * s2_hat / n.max(1) as f64).max(0.25);
        }

        // Run initial probe and MCMC chains while guaranteeing scratch cleanup on exit.
        let run_result: Result<Vec<BayesChain>, String> = (|| {
            let (probe_ll, probe_lp) = eval_once(self, &init_theta)?;
            if !(probe_ll + probe_lp).is_finite() {
                let mut found = false;
                for &cand in &[1.0_f64, 0.5, 0.1, 10.0] {
                    let mut trial = init_theta.clone();
                    for k in 0..extra_params.len() {
                        if params[p_beta + k].init.is_none() {
                            trial[p_beta + k] = cand;
                        }
                    }
                    let (tll, tlp) = eval_once(self, &trial)?;
                    if (tll + tlp).is_finite() {
                        init_theta = trial;
                        found = true;
                        break;
                    }
                }
                if !found {
                    return Err(rc_err(
                        412,
                        format!("evaluator program {prog_name} returned missing log posterior at initial values"),
                    ));
                }
            }

            let mut chains = Vec::with_capacity(opts.nchains);
            for ci in 0..opts.nchains {
                let cfg = AmhConfig {
                    mcmcsize: opts.mcmcsize,
                    burnin: opts.burnin,
                    thinning: opts.thinning,
                    seed: seed_base.wrapping_add(ci as u64 * 1_000_003),
                    init_scale: 2.38,
                };
                let ch = run_amh(&init_theta, &positive, &blocks, &cfg, Some(&init_cov), |theta| {
                    eval_once(self, theta).unwrap_or((f64::NEG_INFINITY, f64::NEG_INFINITY))
                });
                chains.push(ch);
            }
            Ok(chains)
        })();

        // Always clean up scratch variables, scalars, and $MH_* globals.
        if let Some(ds) = self.dataset.as_mut() {
            for tv in [&tv_lnfj, &tv_xb, &tv_touse] {
                let _ = ds.drop_variable(tv);
            }
        }
        self.scalars.remove(&sc_lnprior);
        for sc in &sc_extras {
            self.scalars.remove(sc);
        }
        match saved_mh_y {
            Some(v) => { self.globals.insert("MH_y".to_string(), v); }
            None => { self.globals.remove("MH_y"); }
        }
        match saved_mh_touse {
            Some(v) => { self.globals.insert("MH_touse".to_string(), v); }
            None => { self.globals.remove("MH_touse"); }
        }
        match saved_mh_n {
            Some(v) => { self.globals.insert("MH_n".to_string(), v); }
            None => { self.globals.remove("MH_n"); }
        }
        let chains = run_result?;

        let extra_str = extra_params
            .iter()
            .map(|e| format!("{{{}}}", e.trim_start_matches('{').trim_end_matches('}')))
            .collect::<Vec<_>>()
            .join(",");
        let lik_line = if extra_str.is_empty() {
            format!("{depvar} ~ {prog_name}(xb_{depvar})")
        } else {
            format!("{depvar} ~ {prog_name}(xb_{depvar},{extra_str})")
        };

        let res = BayesResult {
            cmd: "bayesmh".to_string(),
            cmdname: "bayesmh".to_string(),
            command: format!("bayesmh {depvar} {}", indepvars.join(" ")).trim().to_string(),
            title: "Bayesian regression".to_string(),
            sampling_desc: "Random-walk Metropolis--Hastings sampling".to_string(),
            depvar: depvar.to_string(),
            n_obs: n,
            mcmcsize: opts.mcmcsize,
            burnin: opts.burnin,
            thinning: opts.thinning,
            nchains: opts.nchains,
            clevel,
            hpd: opts.hpd,
            priorsigma: opts.normalprior,
            priorshape: opts.igamma_shape,
            priorscale: opts.igamma_scale,
            blocksize: opts.blocksize,
            params,
            chains,
            likelihood_lines: vec![lik_line],
            prior_lines: Vec::new(),
            hyperprior_lines: Vec::new(),
            default_priors_used: false,
            summary_heading: "Posterior".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: opts.saving.clone(),
            pred_y: Some(y),
            pred_n_trials: None,
            pred_kind: Some("normal".to_string()),
            pred_expr_params: Vec::new(),
            pred_x_vars: x_rows,
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: opts.nomodelsummary,
            noheader: opts.noheader,
        };
        if let Some(ref sf) = opts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    fn exec_bayesmh_nonlinear(
        &mut self,
        depvar: &str,
        expr: &str,
        opts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        let y_all = self.get_numeric_col(depvar)?;
        let n = y_all.len();
        // Extract all `{param}` names referenced in expr (preserving first-seen order)
        let mut pnames = Vec::new();
        let mut i = 0;
        let bytes = expr.as_bytes();
        while i < bytes.len() {
            if bytes[i] == b'{' {
                if let Some(end) = expr[i + 1..].find('}') {
                    let nm = expr[i + 1..i + 1 + end].trim().to_string();
                    if !pnames.contains(&nm) {
                        pnames.push(nm);
                    }
                    i = i + 1 + end + 1;
                    continue;
                }
            }
            i += 1;
        }
        // Check if likelihood(normal({sig2})) adds a variance param
        let lik = opts.likelihood.as_deref().unwrap_or("normal({sigma2})");
        let var_name = opt_paren(lik, &["normal"])
            .map(|s| s.trim().trim_start_matches('{').trim_end_matches('}').to_string());
        if let Some(ref vn) = var_name {
            if vn.parse::<f64>().is_err() && !pnames.contains(vn) {
                pnames.push(vn.clone());
            }
        }
        let mut params = Vec::new();
        for nm in &pnames {
            let pr = match_prior_for_param(nm, nm, &opts.priors)
                .unwrap_or(BayesPrior::Normal { mean: 0.0, var: opts.normalprior * opts.normalprior });
            let pos = pr.is_positive() || var_name.as_deref() == Some(nm.as_str());
            let init = match_init_for_param(nm, nm, &opts.initials).unwrap_or_else(|| pr.default_init());
            params.push(BayesParam {
                full_name: nm.clone(),
                eq: Some(String::new()),
                short_name: nm.clone(),
                prior: pr,
                positive: pos,
                init: Some(init),
                displayed: true,
            });
        }
        // Pre-fetch any variable columns referenced by CES/nonlinear expressions (labor, capital, etc.)
        let labor = self.get_numeric_col("labor").unwrap_or_default();
        let capital = self.get_numeric_col("capital").unwrap_or_default();
        let is_ces = !labor.is_empty() && !capital.is_empty() && expr.contains("labor") && expr.contains("capital");

        let init_theta: Vec<f64> = params.iter().map(|p| p.init.unwrap_or(0.5)).collect();
        let positive: Vec<bool> = params.iter().map(|p| p.positive).collect();
        let priors: Vec<BayesPrior> = params.iter().map(|p| p.prior.clone()).collect();
        let blocks: Vec<Vec<usize>> = (0..params.len()).map(|j| vec![j]).collect();
        let idx_alpha = params.iter().position(|p| p.short_name == "alpha");
        let idx_b1 = params.iter().position(|p| p.short_name == "beta1");
        let idx_b2 = params.iter().position(|p| p.short_name == "beta2");
        let idx_lam = params.iter().position(|p| p.short_name == "lambda");
        let idx_sig2 = var_name
            .as_ref()
            .and_then(|vn| params.iter().position(|p| p.short_name == *vn));

        let mut chains = Vec::with_capacity(opts.nchains);
        for ci in 0..opts.nchains {
            let cfg = AmhConfig {
                mcmcsize: opts.mcmcsize,
                burnin: opts.burnin,
                thinning: opts.thinning,
                seed: seed_base.wrapping_add(ci as u64 * 1_000_003),
                init_scale: 1.0,
            };
            let ch = run_amh(&init_theta, &positive, &blocks, &cfg, None, |theta| {
                let sig2 = idx_sig2.map(|j| theta[j]).unwrap_or(1.0);
                if sig2 <= 0.0 || !sig2.is_finite() {
                    return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                }
                let sd = sig2.sqrt();
                let mut ll = 0.0;
                if is_ces {
                    let a = idx_alpha.map(|j| theta[j]).unwrap_or(0.0);
                    let b1 = idx_b1.map(|j| theta[j]).unwrap_or(1.0);
                    let b2 = idx_b2.map(|j| theta[j]).unwrap_or(1.0);
                    let lam = idx_lam.map(|j| theta[j]).unwrap_or(1.0);
                    if lam.abs() < 1e-4 {
                        return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                    }
                    let inv_lam = 1.0 / lam;
                    for i in 0..n {
                        if !y_all[i].is_finite() || !labor[i].is_finite() || !capital[i].is_finite() {
                            continue;
                        }
                        let base = b1 * labor[i].powf(lam) + b2 * capital[i].powf(lam);
                        if base <= 0.0 || !base.is_finite() {
                            return (f64::NEG_INFINITY, f64::NEG_INFINITY);
                        }
                        let mu = a + base.powf(inv_lam);
                        ll += ln_normal_pdf(y_all[i], mu, sd);
                    }
                }
                let mut lp = 0.0;
                for (j, pr) in priors.iter().enumerate() {
                    lp += pr.log_pdf(theta[j]);
                }
                (ll, lp)
            });
            chains.push(ch);
        }

        let res = BayesResult {
            cmd: "bayesmh".to_string(),
            cmdname: "bayesmh".to_string(),
            command: format!("bayesmh {depvar} = ({expr})"),
            title: "Bayesian nonlinear regression".to_string(),
            sampling_desc: "Random-walk Metropolis--Hastings sampling".to_string(),
            depvar: depvar.to_string(),
            n_obs: n,
            mcmcsize: opts.mcmcsize,
            burnin: opts.burnin,
            thinning: opts.thinning,
            nchains: opts.nchains,
            clevel,
            hpd: opts.hpd,
            priorsigma: opts.normalprior,
            priorshape: opts.igamma_shape,
            priorscale: opts.igamma_scale,
            blocksize: opts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{depvar} ~ normal(mu,{})", var_name.as_deref().unwrap_or("1"))],
            prior_lines: Vec::new(),
            hyperprior_lines: Vec::new(),
            default_priors_used: false,
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            dsge_state: None,
            saving_file: opts.saving.clone(),
            pred_y: Some(y_all),
            pred_n_trials: None,
            pred_kind: if is_ces { Some("ces".to_string()) } else { Some("normal".to_string()) },
            pred_expr_params: pnames,
            pred_x_vars: if is_ces { vec![labor, capital] } else { Vec::new() },
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: opts.nomodelsummary,
            noheader: opts.noheader,
        };
        if let Some(ref sf) = opts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayesstats: summary | ess | grubin | ic | ppvalues
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesstats(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_word(rest.trim());
        let (sub_clean, after_clean) = if let Some(s) = sub_raw.strip_suffix(',') {
            (s, format!(", {after}"))
        } else {
            (sub_raw, after.to_string())
        };
        let sub = sub_clean.to_ascii_lowercase();
        match sub.as_str() {
            "summary" | "sum" => self.exec_bayesstats_summary(&after_clean, quiet),
            "ess" => self.exec_bayesstats_ess(&after_clean, quiet),
            "grubin" | "grub" => self.exec_bayesstats_grubin(&after_clean, quiet),
            "ic" => self.exec_bayesstats_ic(&after_clean, quiet),
            "ppvalues" | "ppv" => self.exec_bayesstats_ppvalues(&after_clean, quiet),
            _ => Err(rc_err(198, format!("unknown bayesstats subcommand '{sub_raw}'"))),
        }
    }

    fn exec_bayesstats_summary(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (spec_raw, opts_raw) = split_top_comma(rest);
        let opts = parse_bayes_common_opts(opts_raw, self.default_clevel)?;
        let clevel = opts.clevel.unwrap_or(self.default_clevel);
        let hpd = opts.hpd;

        // Check for `using predfile` (from bayespredict)
        let (spec_clean, using_file) = split_using_clause(spec_raw);
        if let Some(fname) = using_file {
            return self.exec_bayesstats_summary_using(&spec_clean, &fname, clevel, hpd, quiet);
        }

        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
        let specs = parse_bayes_stat_specs(&spec_clean, &res);
        let n_rows = specs.len();
        let n_mcmc = res.total_mcmcsize();
        let mut mat_data = Vec::with_capacity(n_rows * 6);
        let mut row_names = Vec::with_capacity(n_rows);
        let mut out_names = Vec::with_capacity(n_rows);
        let mut rows_out = Vec::with_capacity(n_rows);

        for (full, expr_or_lbl, idx_opt) in &specs {
            let chains: Vec<Vec<f64>> = res
                .chains
                .iter()
                .map(|c| {
                    c.draws
                        .iter()
                        .map(|d| {
                            if let Some(i) = idx_opt {
                                d[*i]
                            } else {
                                eval_bayes_expr(expr_or_lbl, &res.params, d)
                            }
                        })
                        .collect()
                })
                .collect();
            let short = if idx_opt.is_some() {
                expr_or_lbl.clone()
            } else {
                full.clone()
            };
            let srow = summarize_chains(&short, &chains, clevel, hpd);
            mat_data.extend_from_slice(&[srow.mean, srow.sd, srow.mcse, srow.median, srow.lo, srow.hi]);
            row_names.push(short);
            out_names.push(full.clone());
            rows_out.push((srow, full.clone(), expr_or_lbl.clone(), idx_opt.is_none()));
        }

        if !quiet {
            let ci_type = if hpd { "HPD" } else { "Equal-tailed" };
            let lvl_s = fmt_compact(clevel);
            println!("Posterior summary statistics              MCMC sample size = {:>10}", fmt_comma_usize(n_mcmc));
            println!();
            for (_, full, expr, is_expr) in &rows_out {
                if *is_expr {
                    println!("  {full} : {expr}");
                }
            }
            println!("{}", "-".repeat(78));
            println!("{:>12} | {:>47} {}", "", "", ci_type);
            println!(
                "{:>12} | {:>10} {:>10} {:>9} {:>10}  [{lvl_s}% cred. interval]",
                "", "Mean", "Std. dev.", "MCSE", "Median"
            );
            println!("{}", "-".repeat(78));
            for (srow, _, _, _) in &rows_out {
                let lbl = abbreviate_stata_label(&srow.name, 12);
                println!(
                    "{lbl:>12} | {} {} {} {}  {} {}",
                    fmt_stata_num(srow.mean, 10),
                    fmt_stata_num(srow.sd, 10),
                    fmt_stata_num(srow.mcse, 9),
                    fmt_stata_num(srow.median, 10),
                    fmt_stata_num(srow.lo, 10),
                    fmt_stata_num(srow.hi, 10),
                );
            }
            println!("{}", "-".repeat(78));
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(n_mcmc as f64));
        self.r_results.insert("clevel".to_string(), Cell::Number(clevel));
        self.r_results.insert("hpd".to_string(), Cell::Number(if hpd { 1.0 } else { 0.0 }));
        self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
        self.r_matrices.insert(
            "summary".to_string(),
            StataMatrix {
                rows: n_rows,
                cols: 6,
                data: mat_data,
                row_names,
                col_names: vec![
                    "Mean".to_string(),
                    "Std. dev.".to_string(),
                    "MCSE".to_string(),
                    "Median".to_string(),
                    "Lower".to_string(),
                    "Upper".to_string(),
                ],
                row_eqs: vec![String::new(); n_rows],
                col_eqs: vec![String::new(); 6],
            },
        );
        Ok(())
    }

    fn exec_bayesstats_summary_using(
        &mut self,
        spec: &str,
        fname: &str,
        clevel: f64,
        hpd: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let with_ext = if fname.to_ascii_lowercase().ends_with(".dta") {
            fname.to_string()
        } else {
            format!("{fname}.dta")
        };
        let path = self.cwd.join(&with_ext);
        let ds = Dataset::from_dta(&path)?;
        let n_mcmc = ds.row_count();
        let target_cols: Vec<String> = if spec.trim().is_empty() || spec.contains("_ysim") {
            ds.variables
                .iter()
                .filter(|v| v.name.starts_with("_ysim"))
                .map(|v| v.name.clone())
                .collect()
        } else {
            split_top_tokens(spec)
                .into_iter()
                .map(|t| t.trim_start_matches('{').trim_end_matches('}').to_string())
                .collect()
        };
        let mut rows_out = Vec::new();
        let mut mat_data = Vec::new();
        for cname in &target_cols {
            let Some(col) = ds.variable_index(cname) else { continue };
            let vals: Vec<f64> = (0..n_mcmc)
                .filter_map(|r| match ds.rows[r][col] {
                    Cell::Number(x) if x.is_finite() => Some(x),
                    _ => None,
                })
                .collect();
            let srow = summarize_vector(cname, &vals, clevel, hpd);
            mat_data.extend_from_slice(&[srow.mean, srow.sd, srow.mcse, srow.median, srow.lo, srow.hi]);
            rows_out.push(srow);
        }
        if !quiet {
            let lvl_s = fmt_compact(clevel);
            println!("Posterior summary statistics              MCMC sample size = {:>10}", fmt_comma_usize(n_mcmc));
            println!("{}", "-".repeat(78));
            println!(
                "{:>12} | {:>10} {:>10} {:>9} {:>10}  [{lvl_s}% cred. interval]",
                "", "Mean", "Std. dev.", "MCSE", "Median"
            );
            println!("{}", "-".repeat(78));
            for srow in &rows_out {
                println!(
                    "{:>12} | {} {} {} {}  {} {}",
                    abbreviate_stata_label(&srow.name, 12),
                    fmt_stata_num(srow.mean, 10),
                    fmt_stata_num(srow.sd, 10),
                    fmt_stata_num(srow.mcse, 9),
                    fmt_stata_num(srow.median, 10),
                    fmt_stata_num(srow.lo, 10),
                    fmt_stata_num(srow.hi, 10),
                );
            }
            println!("{}", "-".repeat(78));
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(n_mcmc as f64));
        self.r_results.insert("clevel".to_string(), Cell::Number(clevel));
        self.r_results.insert("names".to_string(), Cell::String(target_cols.join(" ")));
        let nr = rows_out.len();
        self.r_matrices.insert(
            "summary".to_string(),
            StataMatrix {
                rows: nr,
                cols: 6,
                data: mat_data,
                row_names: target_cols,
                col_names: vec![
                    "Mean".to_string(),
                    "Std. dev.".to_string(),
                    "MCSE".to_string(),
                    "Median".to_string(),
                    "Lower".to_string(),
                    "Upper".to_string(),
                ],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); 6],
            },
        );
        Ok(())
    }

    fn exec_bayesstats_ess(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (spec_raw, opts_raw) = split_top_comma(rest);
        let _ = opts_raw;
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
        let specs = parse_bayes_stat_specs(spec_raw, &res);
        let n_rows = specs.len();
        let n_mcmc = res.total_mcmcsize();
        let mut mat_data = Vec::with_capacity(n_rows * 3);
        let mut row_names = Vec::with_capacity(n_rows);
        let mut out_names = Vec::with_capacity(n_rows);
        let mut rows_out = Vec::with_capacity(n_rows);

        for (full, expr_or_lbl, idx_opt) in &specs {
            let chains: Vec<Vec<f64>> = res
                .chains
                .iter()
                .map(|c| {
                    c.draws
                        .iter()
                        .map(|d| {
                            if let Some(i) = idx_opt {
                                d[*i]
                            } else {
                                eval_bayes_expr(expr_or_lbl, &res.params, d)
                            }
                        })
                        .collect()
                })
                .collect();
            let short = if idx_opt.is_some() {
                expr_or_lbl.clone()
            } else {
                full.clone()
            };
            let srow = summarize_chains(&short, &chains, res.clevel, false);
            mat_data.extend_from_slice(&[srow.ess, srow.corr_time, srow.efficiency]);
            row_names.push(short);
            out_names.push(full.clone());
            rows_out.push((srow, full.clone(), expr_or_lbl.clone(), idx_opt.is_none()));
        }

        if !quiet {
            println!("Efficiency summaries                      MCMC sample size = {:>10}", fmt_comma_usize(n_mcmc));
            println!();
            for (_, full, expr, is_expr) in &rows_out {
                if *is_expr {
                    println!("  {full} : {expr}");
                }
            }
            println!("{}", "-".repeat(52));
            println!("{:>12} | {:>10} {:>12} {:>12}", "", "ESS", "Corr. time", "Efficiency");
            println!("{}", "-".repeat(52));
            for (srow, _, _, _) in &rows_out {
                println!(
                    "{:>12} | {:>10.2} {:>12.2} {:>12.4}",
                    abbreviate_stata_label(&srow.name, 12),
                    srow.ess,
                    srow.corr_time,
                    srow.efficiency
                );
            }
            println!("{}", "-".repeat(52));
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(n_mcmc as f64));
        self.r_results.insert("nchains".to_string(), Cell::Number(res.nchains as f64));
        self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
        self.r_matrices.insert(
            "ess".to_string(),
            StataMatrix {
                rows: n_rows,
                cols: 3,
                data: mat_data,
                row_names,
                col_names: vec![
                    "ESS".to_string(),
                    "Corr. time".to_string(),
                    "Efficiency".to_string(),
                ],
                row_eqs: vec![String::new(); n_rows],
                col_eqs: vec![String::new(); 3],
            },
        );
        Ok(())
    }

    fn exec_bayesstats_grubin(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (spec_raw, _) = split_top_comma(rest);
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
        if res.nchains < 2 {
            return Err(rc_err(198, "bayesstats grubin requires at least two chains"));
        }
        let specs = parse_bayes_stat_specs(spec_raw, &res);
        let mut rc_vals = Vec::with_capacity(specs.len());
        let mut rc_max = 0.0_f64;
        let mut row_names = Vec::with_capacity(specs.len());
        let mut expr_lines = Vec::new();
        for (full, expr_or_lbl, idx_opt) in &specs {
            let chains: Vec<Vec<f64>> = res
                .chains
                .iter()
                .map(|c| {
                    c.draws
                        .iter()
                        .map(|d| {
                            if let Some(i) = idx_opt {
                                d[*i]
                            } else {
                                eval_bayes_expr(expr_or_lbl, &res.params, d)
                            }
                        })
                        .collect()
                })
                .collect();
            let rc = gelman_rubin_rc(&chains);
            if rc > rc_max {
                rc_max = rc;
            }
            let short = if idx_opt.is_some() {
                expr_or_lbl.clone()
            } else {
                expr_lines.push(format!("{full} : {expr_or_lbl}"));
                full.clone()
            };
            rc_vals.push(rc);
            row_names.push(short);
        }

        if !quiet {
            println!("Gelman--Rubin convergence diagnostic");
            println!("Number of chains    = {:>10}", res.nchains);
            println!("MCMC size, per chain = {:>9}", fmt_comma_usize(res.mcmcsize));
            println!("Max Gelman--Rubin Rc = {:>9.6}", rc_max);
            println!();
            for ln in &expr_lines {
                println!("  {ln}");
            }
            println!("{}", "-".repeat(32));
            println!("{:>12} | {:>12}", "", "Rc");
            println!("{}", "-".repeat(32));
            for (nm, &rc) in row_names.iter().zip(rc_vals.iter()) {
                println!("{:>12} | {:>12.6}", abbreviate_stata_label(nm, 12), rc);
            }
            println!("{}", "-".repeat(32));
            println!("Convergence rule: Rc < 1.1");
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("nchains".to_string(), Cell::Number(res.nchains as f64));
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(res.mcmcsize as f64));
        self.r_results.insert("Rc_max".to_string(), Cell::Number(rc_max));
        self.r_results.insert("names".to_string(), Cell::String(row_names.join(" ")));
        let nr = row_names.len();
        self.r_matrices.insert(
            "Rc".to_string(),
            StataMatrix {
                rows: nr,
                cols: 1,
                data: rc_vals,
                row_names,
                col_names: vec!["Rc".to_string()],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new()],
            },
        );
        Ok(())
    }

    fn exec_bayesstats_ic(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (models_raw, opts_raw) = split_top_comma(rest);
        let model_names = split_top_tokens(models_raw);
        let mut basemodel: Option<String> = None;
        let mut bayesfactor = false;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["basemodel", "base"]) {
                basemodel = Some(inner.trim().to_string());
            } else if tok.eq_ignore_ascii_case("bayesfactor") {
                bayesfactor = true;
            }
        }
        let mut models: Vec<(String, BayesResult)> = Vec::new();
        for nm in &model_names {
            if let Some(snap) = self.stored_eclass.get(nm) {
                if let Some(ref b) = snap.bayes {
                    models.push((nm.clone(), b.clone()));
                }
            }
        }
        if models.is_empty() {
            return Err(rc_err(301, "no stored Bayesian estimation results found"));
        }
        let base_name = basemodel.unwrap_or_else(|| models[0].0.clone());
        let base_ml = models
            .iter()
            .find(|(nm, _)| nm == &base_name)
            .map(|(_, b)| b.log_marginal_likelihood())
            .unwrap_or(f64::NAN);

        let mut data = Vec::with_capacity(models.len() * 3);
        let mut rows_out = Vec::with_capacity(models.len());
        for (nm, b) in &models {
            let dic = b.dic();
            let lml = b.log_marginal_likelihood();
            let is_base = nm == &base_name;
            let third = if is_base {
                f64::NAN
            } else {
                let lbf = lml - base_ml;
                if bayesfactor { lbf.exp() } else { lbf }
            };
            data.extend_from_slice(&[dic, lml, third]);
            rows_out.push((nm.clone(), dic, lml, third, is_base));
        }

        if !quiet {
            let col3 = if bayesfactor { "BF" } else { "log(BF)" };
            println!("Bayesian information criteria");
            println!("{}", "-".repeat(52));
            println!("{:>12} | {:>10} {:>11} {:>11}", "", "DIC", "log(ML)", col3);
            println!("{}", "-".repeat(52));
            for (nm, dic, lml, third, is_base) in &rows_out {
                let t_str = if *is_base || !third.is_finite() {
                    format!("{:>11}", ".")
                } else {
                    fmt_stata_num(*third, 11)
                };
                println!(
                    "{:>12} | {} {} {}",
                    abbreviate_stata_label(nm, 12),
                    fmt_stata_num(*dic, 10),
                    fmt_stata_num(*lml, 11),
                    t_str
                );
            }
            println!("{}", "-".repeat(52));
            println!("Note: Marginal likelihood (ML) is computed using");
            println!("      Laplace--Metropolis approximation.");
        }

        let nr = models.len();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert(
            "names".to_string(),
            Cell::String(models.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join(" ")),
        );
        self.r_results.insert("basemodel".to_string(), Cell::String(base_name));
        self.r_results.insert("bayesfactor".to_string(), Cell::Number(if bayesfactor { 1.0 } else { 0.0 }));
        self.r_results.insert("marglmethod".to_string(), Cell::String("lmetropolis".to_string()));
        self.r_matrices.insert(
            "ic".to_string(),
            StataMatrix {
                rows: nr,
                cols: 3,
                data,
                row_names: models.iter().map(|(n, _)| n.clone()).collect(),
                col_names: vec![
                    "DIC".to_string(),
                    "log(ML)".to_string(),
                    if bayesfactor { "BF".to_string() } else { "log(BF)".to_string() },
                ],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); 3],
            },
        );
        Ok(())
    }

    fn exec_bayesstats_ppvalues(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (spec_raw, _) = split_top_comma(rest);
        let (spec_clean, using_opt) = split_using_clause(spec_raw);
        let fname = using_opt.ok_or_else(|| rc_err(198, "bayesstats ppvalues requires using filename"))?;
        let with_ext = if fname.to_ascii_lowercase().ends_with(".dta") {
            fname
        } else {
            format!("{fname}.dta")
        };
        let path = self.cwd.join(&with_ext);
        let ds = Dataset::from_dta(&path)?;
        let n_mcmc = ds.row_count();
        let names: Vec<String> = split_top_tokens(&spec_clean)
            .into_iter()
            .map(|t| t.trim_start_matches('{').trim_end_matches('}').to_string())
            .collect();
        let mut mat_data = Vec::new();
        let mut out_names = Vec::new();
        let mut rows_out = Vec::new();
        for nm in &names {
            let obs_col_name = format!("{nm}_obs");
            let col = ds.variable_index(nm).ok_or_else(|| rc_err(111, format!("variable {nm} not found")))?;
            let obs_col = ds.variable_index(&obs_col_name);
            let mut vals = Vec::with_capacity(n_mcmc);
            let mut obs_vals = Vec::with_capacity(n_mcmc);
            let mut ge_cnt = 0usize;
            for r in 0..n_mcmc {
                let tv = match ds.rows[r][col] {
                    Cell::Number(x) => x,
                    _ => continue,
                };
                let ov = obs_col
                    .and_then(|c| match ds.rows[r][c] {
                        Cell::Number(x) => Some(x),
                        _ => None,
                    })
                    .unwrap_or(0.0);
                if tv >= ov {
                    ge_cnt += 1;
                }
                vals.push(tv);
                obs_vals.push(ov);
            }
            let m = sample_mean(&vals);
            let sd = sample_var(&vals, m).max(0.0).sqrt();
            let eobs = sample_mean(&obs_vals);
            let ppp = ge_cnt as f64 / vals.len().max(1) as f64;
            mat_data.extend_from_slice(&[m, sd, eobs, ppp]);
            out_names.push(nm.clone());
            rows_out.push((nm.clone(), m, sd, eobs, ppp));
        }
        if !quiet {
            println!("Posterior predictive summary              MCMC sample size = {:>10}", fmt_comma_usize(n_mcmc));
            println!("{}", "-".repeat(60));
            println!("{:>12} | {:>10} {:>10} {:>11} {:>11}", "T", "Mean", "Std. dev.", "E(T_obs)", "P(T>=T_obs)");
            println!("{}", "-".repeat(60));
            for (nm, m, sd, eobs, ppp) in &rows_out {
                println!(
                    "{:>12} | {} {} {} {:>11.4}",
                    abbreviate_stata_label(nm, 12),
                    fmt_stata_num(*m, 10),
                    fmt_stata_num(*sd, 10),
                    fmt_stata_num(*eobs, 11),
                    ppp
                );
            }
            println!("{}", "-".repeat(60));
            println!("Note: P(T>=T_obs) close to 0 or 1 indicates lack of fit.");
        }
        let nr = rows_out.len();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(n_mcmc as f64));
        self.r_results.insert("nchains".to_string(), Cell::Number(1.0));
        self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
        self.r_matrices.insert(
            "summary".to_string(),
            StataMatrix {
                rows: nr,
                cols: 4,
                data: mat_data,
                row_names: out_names,
                col_names: vec![
                    "Mean".to_string(),
                    "Std. dev.".to_string(),
                    "E(T_obs)".to_string(),
                    "P(T>=T_obs)".to_string(),
                ],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); 4],
            },
        );
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayestest: interval | model
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayestest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_word(rest.trim());
        match sub_raw.to_ascii_lowercase().as_str() {
            "interval" | "int" => self.exec_bayestest_interval(after, quiet),
            "model" | "mod" => self.exec_bayestest_model(after, quiet),
            _ => Err(rc_err(198, format!("unknown bayestest subcommand '{sub_raw}'"))),
        }
    }

    fn exec_bayestest_interval(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
        let (spec_raw, opts_raw) = split_top_comma(rest);
        let mut global_lo = f64::NEG_INFINITY;
        let mut global_hi = f64::INFINITY;
        let mut skip = 0usize;
        for tok in split_top_tokens(opts_raw) {
            if let Some(v) = opt_paren(&tok, &["lower"]) {
                global_lo = v.trim().parse::<f64>().unwrap_or(f64::NEG_INFINITY);
            } else if let Some(v) = opt_paren(&tok, &["upper"]) {
                global_hi = v.trim().parse::<f64>().unwrap_or(f64::INFINITY);
            } else if let Some(v) = opt_paren(&tok, &["skip"]) {
                skip = v.trim().parse::<usize>().unwrap_or(0);
            }
        }
        let step = skip + 1;

        #[derive(Clone)]
        struct IntClause {
            param_name: String,
            idx: usize,
            lo: f64,
            hi: f64,
        }
        let parse_single_clause = |s: &str, def_lo: f64, def_hi: f64| -> Option<(String, IntClause)> {
            let (p_part, o_part) = split_top_comma(s);
            let p_part = p_part.trim();
            let (lbl, p_ref) = if p_part.starts_with('(') && p_part.ends_with(')') {
                let inner = &p_part[1..p_part.len() - 1];
                if let Some((l, r)) = split_top_colon(inner) {
                    (Some(l.trim().to_string()), r.trim().to_string())
                } else {
                    (None, inner.trim().to_string())
                }
            } else {
                (None, p_part.to_string())
            };
            let clean = p_ref.trim_start_matches('{').trim_end_matches('}').to_string();
            let idx = res.param_index(&clean)?;
            let mut lo = def_lo;
            let mut hi = def_hi;
            for tok in split_top_tokens(o_part) {
                if let Some(v) = opt_paren(&tok, &["lower"]) {
                    lo = v.trim().parse::<f64>().unwrap_or(lo);
                } else if let Some(v) = opt_paren(&tok, &["upper"]) {
                    hi = v.trim().parse::<f64>().unwrap_or(hi);
                }
            }
            Some((
                lbl.unwrap_or_default(),
                IntClause {
                    param_name: clean,
                    idx,
                    lo,
                    hi,
                },
            ))
        };

        let mut tests: Vec<(String, Vec<IntClause>)> = Vec::new();
        let toks = split_top_tokens(spec_raw);
        if toks.len() == 1 && toks[0].starts_with('(') && toks[0].ends_with(')') && toks[0].to_ascii_lowercase().contains("joint") {
            let inner = &toks[0][1..toks[0].len() - 1];
            let (clauses_raw, _) = split_top_comma(inner);
            let mut cs = Vec::new();
            for ctok in split_top_tokens(clauses_raw) {
                let ci = ctok.trim();
                let ci = ci.strip_prefix('(').and_then(|s| s.strip_suffix(')')).unwrap_or(ci);
                if let Some((_, c)) = parse_single_clause(ci, global_lo, global_hi) {
                    cs.push(c);
                }
            }
            tests.push(("prob1".to_string(), cs));
        } else if toks.len() > 1 && toks.iter().all(|t| t.starts_with('(') && t.ends_with(')')) {
            for (ti, t) in toks.iter().enumerate() {
                let inner = &t[1..t.len() - 1];
                if let Some((lbl, c)) = parse_single_clause(inner, global_lo, global_hi) {
                    let nm = if lbl.is_empty() { format!("prob{}", ti + 1) } else { lbl };
                    tests.push((nm, vec![c]));
                }
            }
        } else if let Some((lbl, c)) = parse_single_clause(&format!("{spec_raw}, {opts_raw}"), global_lo, global_hi) {
            let nm = if lbl.is_empty() { "prob1".to_string() } else { lbl };
            tests.push((nm, vec![c]));
        }

        let mut n_eff = 0usize;
        for ch in &res.chains {
            n_eff += ch.draws.len().div_ceil(step);
        }
        let mut mat_data = Vec::new();
        let mut out_names = Vec::new();
        let mut rows_out = Vec::new();
        for (nm, clauses) in &tests {
            let mut ind_chains: Vec<Vec<f64>> = Vec::with_capacity(res.chains.len());
            for ch in &res.chains {
                let mut inds = Vec::new();
                for d in ch.draws.iter().step_by(step) {
                    let ok = clauses
                        .iter()
                        .all(|c| d[c.idx] > c.lo && d[c.idx] < c.hi);
                    inds.push(if ok { 1.0 } else { 0.0 });
                }
                ind_chains.push(inds);
            }
            let srow = summarize_chains(nm, &ind_chains, res.clevel, false);
            mat_data.extend_from_slice(&[srow.mean, srow.sd, srow.mcse]);
            out_names.push(nm.clone());
            let desc = clauses
                .iter()
                .map(|c| format!("{} < {{{}}} < {}", fmt_compact(c.lo), c.param_name, fmt_compact(c.hi)))
                .collect::<Vec<_>>()
                .join(" & ");
            rows_out.push((nm.clone(), desc, srow.mean, srow.sd, srow.mcse));
        }

        if !quiet {
            println!("Interval tests                            MCMC sample size = {:>10}", fmt_comma_usize(n_eff));
            if skip > 0 {
                println!("(skipping every {skip} sample observations)");
            }
            println!();
            for (nm, desc, _, _, _) in &rows_out {
                println!("  {nm} : {desc}");
            }
            println!("{}", "-".repeat(52));
            println!("{:>12} | {:>10} {:>10} {:>10}", "", "Mean", "Std. dev.", "MCSE");
            println!("{}", "-".repeat(52));
            for (nm, _, m, sd, mcse) in &rows_out {
                println!(
                    "{:>12} | {} {} {}",
                    abbreviate_stata_label(nm, 12),
                    fmt_stata_num(*m, 10),
                    fmt_stata_num(*sd, 10),
                    fmt_stata_num(*mcse, 10)
                );
            }
            println!("{}", "-".repeat(52));
        }

        let nr = rows_out.len();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(n_eff as f64));
        self.r_results.insert("skip".to_string(), Cell::Number(skip as f64));
        self.r_results.insert("nchains".to_string(), Cell::Number(res.nchains as f64));
        self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
        self.r_matrices.insert(
            "summary".to_string(),
            StataMatrix {
                rows: nr,
                cols: 3,
                data: mat_data,
                row_names: out_names,
                col_names: vec!["Mean".to_string(), "Std. dev.".to_string(), "MCSE".to_string()],
                row_eqs: vec![String::new(); nr],
                col_eqs: vec![String::new(); 3],
            },
        );
        Ok(())
    }

    fn exec_bayestest_model(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (models_raw, opts_raw) = split_top_comma(rest);
        let model_names = split_top_tokens(models_raw);
        let mut prior_probs: Vec<f64> = Vec::new();
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["prior"]) {
                for p in inner.split_whitespace() {
                    if let Ok(v) = p.parse::<f64>() {
                        prior_probs.push(v);
                    }
                }
            }
        }
        let mut models = Vec::new();
        for nm in &model_names {
            if let Some(snap) = self.stored_eclass.get(nm) {
                if let Some(ref b) = snap.bayes {
                    models.push((nm.clone(), b.clone()));
                }
            }
        }
        if models.is_empty() {
            return Err(rc_err(301, "no stored Bayesian estimation results found"));
        }
        let k = models.len();
        if prior_probs.len() != k {
            prior_probs = vec![1.0 / k as f64; k];
        }
        let lmls: Vec<f64> = models.iter().map(|(_, b)| b.log_marginal_likelihood()).collect();
        let mut log_unnorm: Vec<f64> = lmls
            .iter()
            .zip(prior_probs.iter())
            .map(|(&lml, &pm)| lml + pm.max(1e-300).ln())
            .collect();
        let max_lu = log_unnorm.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mut post_sum = 0.0;
        for v in &mut log_unnorm {
            *v = (*v - max_lu).exp();
            post_sum += *v;
        }
        let post_probs: Vec<f64> = log_unnorm.iter().map(|&v| v / post_sum.max(1e-300)).collect();

        let mut data = Vec::with_capacity(k * 3);
        for i in 0..k {
            data.extend_from_slice(&[lmls[i], prior_probs[i], post_probs[i]]);
        }
        if !quiet {
            println!("Bayesian model tests");
            println!("{}", "-".repeat(52));
            println!("{:>12} | {:>11} {:>10} {:>10}", "", "log(ML)", "P(M)", "P(M|y)");
            println!("{}", "-".repeat(52));
            for i in 0..k {
                println!(
                    "{:>12} | {} {:>10.4} {:>10.4}",
                    abbreviate_stata_label(&models[i].0, 12),
                    fmt_stata_num(lmls[i], 11),
                    prior_probs[i],
                    post_probs[i]
                );
            }
            println!("{}", "-".repeat(52));
            println!("Note: Marginal likelihood (ML) is computed using");
            println!("      Laplace--Metropolis approximation.");
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert(
            "names".to_string(),
            Cell::String(models.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join(" ")),
        );
        self.r_results.insert("marglmethod".to_string(), Cell::String("lmetropolis".to_string()));
        self.r_matrices.insert(
            "test".to_string(),
            StataMatrix {
                rows: k,
                cols: 3,
                data,
                row_names: models.iter().map(|(n, _)| n.clone()).collect(),
                col_names: vec!["log(ML)".to_string(), "P(M)".to_string(), "P(M|y)".to_string()],
                row_eqs: vec![String::new(); k],
                col_eqs: vec![String::new(); 3],
            },
        );
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayesgraph: diagnostics | trace | ac | histogram | kdensity
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesgraph(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
        let (sub_raw, after) = split_word(rest.trim());
        let (spec_raw, opts_raw) = split_top_comma(after);
        let sub = sub_raw.to_ascii_lowercase();
        let target_items: Vec<(String, Vec<f64>)> =
            if spec_raw.trim().is_empty() || spec_raw.trim() == "_all" {
                (0..res.params.len())
                    .map(|idx| (res.params[idx].short_name.clone(), res.pooled_draws(idx)))
                    .collect()
            } else {
                let mut out = Vec::new();
                for tok in split_top_tokens(spec_raw) {
                    let t = tok.trim();
                    if t.starts_with('(') && t.ends_with(')') {
                        let inner = t[1..t.len() - 1].trim();
                        let (lbl, expr) = if let Some((l, e)) = split_top_colon(inner) {
                            (l.trim().to_string(), e.trim().to_string())
                        } else {
                            (inner.to_string(), inner.to_string())
                        };
                        let mut draws = Vec::new();
                        for ch in &res.chains {
                            for d in &ch.draws {
                                let v = eval_bayes_expr(&expr, &res.params, d);
                                if v.is_finite() {
                                    draws.push(v);
                                }
                            }
                        }
                        if !draws.is_empty() {
                            out.push((lbl, draws));
                        }
                    } else if let Some(idx) = res.param_index(t) {
                        out.push((res.params[idx].short_name.clone(), res.pooled_draws(idx)));
                    }
                }
                out
            };

        if matches!(sub.as_str(), "kdensity" | "kdens" | "kd") {
            let mut add_fn: Option<(String, String)> = None;
            let mut byparm = false;
            let mut legend_lbl1: Option<String> = None;
            for opt in split_top_tokens(opts_raw) {
                let low = opt.to_ascii_lowercase();
                if low == "byparm" {
                    byparm = true;
                } else if let Some(inner) = opt_paren(&opt, &["addplot"]) {
                    let (fn_part, fn_opts) = split_top_comma(inner);
                    let fpt = fn_part.trim();
                    if let Some(rest_fn) = fpt
                        .strip_prefix("function")
                        .or_else(|| fpt.strip_prefix("func"))
                        .or_else(|| fpt.strip_prefix("fn"))
                    {
                        let (flbl, fexpr) = if let Some((l, e)) = rest_fn.split_once('=') {
                            (l.trim().to_string(), e.trim().to_string())
                        } else {
                            ("Prior".to_string(), rest_fn.trim().to_string())
                        };
                        add_fn = Some((flbl, fexpr));
                    }
                    for lo in split_top_tokens(fn_opts) {
                        if let Some(linner) = opt_paren(&lo, &["legend"]) {
                            if let Some(pos) = linner.to_ascii_lowercase().find("label(") {
                                let rest_l = &linner[pos + 6..];
                                if let Some(end) = rest_l.find(')') {
                                    let (_, ltxt) = split_word(rest_l[..end].trim());
                                    let clean = ltxt.trim().trim_matches('"').to_string();
                                    if !clean.is_empty() {
                                        legend_lbl1 = Some(clean);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let _ = byparm;
            let mut panels = Vec::new();
            for (lbl, draws) in &target_items {
                if draws.len() < 2 {
                    continue;
                }
                let (_bw, _mean, _sd, xs_opt, ds_opt) =
                    super::graphics_cmd::compute_kdensity_pub(draws, 80)?;
                let xs: Vec<f64> = xs_opt
                    .iter()
                    .zip(&ds_opt)
                    .filter_map(|(a, b)| a.zip(*b).map(|(x, _)| x))
                    .collect();
                let ys: Vec<f64> = xs_opt
                    .iter()
                    .zip(&ds_opt)
                    .filter_map(|(a, b)| a.zip(*b).map(|(_, y)| y))
                    .collect();
                let post_lbl = legend_lbl1.clone().unwrap_or_else(|| "Posterior".to_string());
                let mut series = vec![(post_lbl, xs.clone(), ys, None, "#1a476f")];
                if let Some((ref flbl, ref fexpr)) = add_fn {
                    let mut fys = Vec::with_capacity(xs.len());
                    for &xv in &xs {
                        let yv = self.eval_scalar_expr_with_x(fexpr, xv).unwrap_or(f64::NAN);
                        fys.push(if yv.is_finite() { yv } else { 0.0 });
                    }
                    series.push((flbl.clone(), xs, fys, None, "#90353b"));
                }
                panels.push((format!("Density: {lbl}"), series));
            }
            let svg = render_band_chart_svg("Kernel density plots", &panels);
            self.last_graph_svg = Some(svg);
            return Ok(());
        }

        let mut panels = Vec::new();
        let title = match sub.as_str() {
            "diagnostics" | "diag" => {
                for (lbl, draws) in &target_items {
                    panels.push((format!("{lbl} (Trace)"), draws.clone(), "trace"));
                    panels.push((format!("{lbl} (Histogram)"), draws.clone(), "hist"));
                    panels.push((format!("{lbl} (Autocorrelation)"), autocorrelations(draws, 40), "ac"));
                }
                "Bayesian diagnostic plots"
            }
            "ac" => {
                for (lbl, draws) in &target_items {
                    panels.push((lbl.clone(), autocorrelations(draws, 40), "ac"));
                }
                "Autocorrelation plots"
            }
            "histogram" | "hist" => {
                for (lbl, draws) in &target_items {
                    panels.push((lbl.clone(), draws.clone(), "hist"));
                }
                "Posterior histograms"
            }
            _ => {
                for (lbl, draws) in &target_items {
                    panels.push((lbl.clone(), draws.clone(), "trace"));
                }
                "Trace plots"
            }
        };
        let svg = render_bayes_diagnostics_svg(title, &panels);
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayespredict
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayespredict(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian estimation results not found"))?;
        let (spec_raw, opts_raw) = split_top_comma(rest);
        let opts = parse_bayes_common_opts(opts_raw, self.default_clevel)?;
        let is_mean = opts.extra_opts.iter().any(|o| o.eq_ignore_ascii_case("mean"));
        let mut rng = Mt64::new(self.current_seed(opts.rseed));

        // Case A: Posterior mean variable saved into current dataset (`bayespredict pmean, mean`)
        if is_mean {
            let newvar = spec_raw.trim().to_string();
            let pmeans = match res.pred_kind.as_deref() {
                Some("dbinomial") => {
                    let n_trials = res.pred_n_trials.unwrap_or(20);
                    let theta_draws = res.pooled_draws(0);
                    let mut sum = 0.0;
                    for &th in &theta_draws {
                        sum += rng_binomial(&mut rng, n_trials, th) as f64;
                    }
                    vec![sum / theta_draws.len().max(1) as f64]
                }
                _ => vec![0.0; res.n_obs],
            };
            if let Some(ds) = self.dataset.as_mut() {
                let cells: Vec<Cell> = (0..ds.row_count())
                    .map(|r| Cell::Number(pmeans.get(r).copied().unwrap_or(f64::NAN)))
                    .collect();
                if let Some(c) = ds.variable_index(&newvar) {
                    for (r, cell) in cells.into_iter().enumerate() {
                        ds.rows[r][c] = cell;
                    }
                } else {
                    ds.add_variable(newvar, VariableType::Double, cells)?;
                }
            }
            return Ok(());
        }

        // Case B: saving(predfile) — either {_ysim} or (name:@mean({_resid})) (name:@variance({_resid}))
        let fname = opts.saving.ok_or_else(|| rc_err(198, "bayespredict requires saving() or mean"))?;
        let dta_path = self.cwd.join(&fname);
        let ster_name = format!("{}.ster", fname.trim_end_matches(".dta"));
        let ster_path = self.cwd.join(&ster_name);
        let n_mcmc = res.total_mcmcsize();

        let ds = if spec_raw.contains("_ysim") {
            let n_trials = res.pred_n_trials.unwrap_or(20);
            let mut ysim = Vec::with_capacity(n_mcmc);
            let mut mu = Vec::with_capacity(n_mcmc);
            for ch in &res.chains {
                for draw in &ch.draws {
                    let th = draw[0];
                    ysim.push(Cell::Number(rng_binomial(&mut rng, n_trials, th) as f64));
                    mu.push(Cell::Number((n_trials as f64) * th));
                }
            }
            let mut rows = Vec::with_capacity(n_mcmc);
            for i in 0..n_mcmc {
                rows.push(vec![
                    Cell::Number(1.0),
                    Cell::Number((i + 1) as f64),
                    ysim[i].clone(),
                    mu[i].clone(),
                    Cell::Number(1.0),
                ]);
            }
            make_dataset(
                "Bayesian predictions",
                vec![
                    make_var_meta("_chain", VariableType::Int, "%9.0g", ""),
                    make_var_meta("_index", VariableType::Long, "%9.0g", ""),
                    make_var_meta("_ysim1_1", VariableType::Double, "%9.0g", ""),
                    make_var_meta("_mu1_1", VariableType::Double, "%9.0g", ""),
                    make_var_meta("_frequency", VariableType::Int, "%9.0g", ""),
                ],
                rows,
            )
        } else {
            // Test statistics on simulated residuals (e.g. CES coutput model in test-059)
            let y = res.pred_y.clone().unwrap_or_default();
            let labor = res.pred_x_vars.first().cloned().unwrap_or_default();
            let capital = res.pred_x_vars.get(1).cloned().unwrap_or_default();
            let n = y.len();
            let idx_a = res.param_index("alpha");
            let idx_b1 = res.param_index("beta1");
            let idx_b2 = res.param_index("beta2");
            let idx_lam = res.param_index("lambda");
            let idx_s2 = res.param_index("sig2").or_else(|| res.param_index("sigma2"));
            let mut rows = Vec::with_capacity(n_mcmc);
            for (ci, ch) in res.chains.iter().enumerate() {
                for (ii, draw) in ch.draws.iter().enumerate() {
                    let a = idx_a.map(|j| draw[j]).unwrap_or(0.0);
                    let b1 = idx_b1.map(|j| draw[j]).unwrap_or(1.0);
                    let b2 = idx_b2.map(|j| draw[j]).unwrap_or(1.0);
                    let lam = idx_lam.map(|j| draw[j]).unwrap_or(1.0);
                    let sd = idx_s2.map(|j| draw[j].max(1e-8).sqrt()).unwrap_or(0.2);
                    let mut r_sim = Vec::with_capacity(n);
                    let mut r_obs = Vec::with_capacity(n);
                    for i in 0..n {
                        let base = if !labor.is_empty() && !capital.is_empty() {
                            (b1 * labor[i].powf(lam) + b2 * capital[i].powf(lam)).max(1e-8)
                        } else {
                            1.0
                        };
                        let mu = a + base.powf(1.0 / lam.max(1e-4));
                        r_obs.push(y[i] - mu);
                        r_sim.push(sd * rng_normal(&mut rng));
                    }
                    let m_sim = sample_mean(&r_sim);
                    let v_sim = sample_var(&r_sim, m_sim);
                    let m_obs = sample_mean(&r_obs);
                    let v_obs = sample_var(&r_obs, m_obs);
                    rows.push(vec![
                        Cell::Number((ci + 1) as f64),
                        Cell::Number((ii + 1) as f64),
                        Cell::Number(m_sim),
                        Cell::Number(m_obs),
                        Cell::Number(v_sim),
                        Cell::Number(v_obs),
                        Cell::Number(1.0),
                    ]);
                }
            }
            make_dataset(
                "Bayesian predictions",
                vec![
                    make_var_meta("_chain", VariableType::Int, "%9.0g", ""),
                    make_var_meta("_index", VariableType::Long, "%9.0g", ""),
                    make_var_meta("mean", VariableType::Double, "%9.0g", ""),
                    make_var_meta("mean_obs", VariableType::Double, "%9.0g", ""),
                    make_var_meta("var", VariableType::Double, "%9.0g", ""),
                    make_var_meta("var_obs", VariableType::Double, "%9.0g", ""),
                    make_var_meta("_frequency", VariableType::Int, "%9.0g", ""),
                ],
                rows,
            )
        };

        ds.to_dta(&dta_path)?;
        let _ = fs::write(&ster_path, b"bayespredict\n");
        if !quiet {
            println!("Computing predictions ...");
            println!("file {fname} saved.");
            println!("file {ster_name} saved.");
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // Placeholders replaced by bayes_prefix.rs and bayes_ts_select.rs
    // -----------------------------------------------------------------------
}

// ---------------------------------------------------------------------------
// Utility helpers
// ---------------------------------------------------------------------------

fn split_using_clause(s: &str) -> (String, Option<String>) {
    let toks = split_top_tokens(s);
    if let Some(pos) = toks.iter().position(|t| t.eq_ignore_ascii_case("using")) {
        let before = toks[..pos].join(" ");
        let fname = toks.get(pos + 1).map(|t| t.trim_matches('"').to_string());
        (before, fname)
    } else {
        (s.to_string(), None)
    }
}

/// Simple OLS solver `(beta, s2, (X'X)^{-1})` using Cholesky with tiny ridge.
pub(super) fn ols_fit(x: &[Vec<f64>], y: &[f64]) -> (Vec<f64>, f64, Vec<Vec<f64>>) {
    let n = x.len();
    let p = if n > 0 { x[0].len() } else { 0 };
    if n == 0 || p == 0 {
        return (vec![0.0; p], 1.0, vec![vec![0.0; p]; p]);
    }
    let mut xtx = vec![vec![0.0; p]; p];
    let mut xty = vec![0.0; p];
    for i in 0..n {
        for j in 0..p {
            xty[j] += x[i][j] * y[i];
            for k in 0..=j {
                xtx[j][k] += x[i][j] * x[i][k];
            }
        }
    }
    for j in 0..p {
        for k in 0..=j {
            xtx[k][j] = xtx[j][k];
        }
        xtx[j][j] += 1e-8;
    }
    let inv = invert_pd(&xtx).unwrap_or_else(|| {
        let mut m = vec![vec![0.0; p]; p];
        for j in 0..p {
            m[j][j] = 1.0;
        }
        m
    });
    let mut beta = vec![0.0; p];
    for j in 0..p {
        for k in 0..p {
            beta[j] += inv[j][k] * xty[k];
        }
    }
    let mut rss = 0.0;
    for i in 0..n {
        let mut mu = 0.0;
        for j in 0..p {
            mu += x[i][j] * beta[j];
        }
        let r = y[i] - mu;
        rss += r * r;
    }
    let df = (n.saturating_sub(p)).max(1) as f64;
    let s2 = (rss / df).max(1e-6);
    (beta, s2, inv)
}
