//! Parser for Stata 19 `[ME]` multi-equation `||` syntax.

use crate::errors::rc_err;
use crate::interpreter::{parse_paren_option, split_comma, split_option_tokens, Qualifiers};

use super::{
    DfMethod, IntMethod, MeCommand, MeFamily, MeLink, MeSurvDist, MeVce, PwScale, ReCovType,
    ReLevelSpec, ResidualCovSpec, ResidualCovType, SpatialMetric,
};

#[derive(Debug, Clone)]
pub struct ParsedMeCommand {
    pub cmd: MeCommand,
    pub fe_varlist: String,
    pub fe_if: Option<String>,
    pub fe_in: Option<String>,
    pub fe_weight: Option<(String, String)>,
    pub fe_noconstant: bool,
    pub offset_var: Option<String>,
    pub exposure_var: Option<String>,
    pub asis: bool,
    pub re_levels: Vec<ReLevelSpec>,
    // Model options
    pub reml: bool,
    pub family: MeFamily,
    pub link: MeLink,
    pub has_link: bool,
    pub binomial: Option<String>,
    pub surv_dist: Option<MeSurvDist>,
    pub surv_aft: bool,
    pub ll_opt: Option<String>,
    pub ul_opt: Option<String>,
    pub residual_cov: ResidualCovSpec,
    pub df_method: Option<DfMethod>,
    pub dftable: Option<String>,
    pub small: bool,
    pub vce: MeVce,
    pub vce_explicit: bool,
    pub clustvar: Option<String>,
    pub int_method: Option<IntMethod>,
    pub int_points: usize,
    pub pwscale: Option<PwScale>,
    pub constraints: Option<String>,
    pub startvalues: Option<String>,
    pub iterate: Option<usize>,
    pub tolerance: Option<f64>,
    pub ltolerance: Option<f64>,
    pub nrtolerance: Option<f64>,
    pub is_replay: bool,
    // Display options
    pub level: f64,
    pub show_variance: bool,
    pub show_variance_explicit: Option<bool>,
    pub show_eform: bool,
    pub show_eform_explicit: Option<bool>,
    pub eform_label: Option<String>,
    pub nohr: bool,
    pub nofvlabel: bool,
    pub nogroup: bool,
    pub noheader: bool,
    pub notable: bool,
    pub nofetable: bool,
    pub noretable: bool,
    pub nolog: bool,
    pub coeflegend: bool,
    pub estmetric: bool,
    pub noci: bool,
    pub nopvalues: bool,
}

/// Split command string on top-level `||` separators (ignoring parentheses/quotes).
pub fn split_double_bars(input: &str) -> Vec<String> {
    let bytes = input.as_bytes();
    let mut parts = Vec::new();
    let mut start = 0usize;
    let mut depth = 0i32;
    let mut in_quote = false;
    let mut i = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'"' {
            in_quote = !in_quote;
            i += 1;
            continue;
        }
        if !in_quote {
            if b == b'(' {
                depth += 1;
            } else if b == b')' {
                depth -= 1;
            } else if depth == 0 && b == b'|' && i + 1 < bytes.len() && bytes[i + 1] == b'|' {
                parts.push(input[start..i].trim().to_string());
                i += 2;
                start = i;
                continue;
            }
        }
        i += 1;
    }
    parts.push(input[start..].trim().to_string());
    parts
}

/// Split a `mixed`/ME equation part into `(before_comma, after_comma)` at top-level comma.
fn split_top_comma(s: &str) -> (&str, &str) {
    split_comma(s)
}

/// Separate trailing global options from an RE equation's option list.
/// In Stata, after the last `||`, options for that RE equation and global model options
/// are all listed together after a single comma: `|| id: x, cov(un) reml dfmethod(kroger)`.
fn is_re_only_option(opt: &str) -> bool {
    let low = opt.trim().to_ascii_lowercase();
    parse_paren_option(opt, &["cov", "covariance"]).is_some()
        || parse_paren_option(opt, &["fw", "fweight", "fweights"]).is_some()
        || parse_paren_option(opt, &["iw", "iweight", "iweights"]).is_some()
        || parse_paren_option(opt, &["pw", "pweight", "pweights"]).is_some()
        || low == "collinear"
        || low == "col"
}

fn is_nocons_opt(opt: &str) -> bool {
    let low = opt.trim().to_ascii_lowercase();
    matches!(
        low.as_str(),
        "nocons" | "noconst" | "noconsta" | "noconstan" | "noconstant" | "noc" | "noco" | "nocon"
    )
}

pub fn parse_re_cov(spec: &str) -> Result<ReCovType, String> {
    let trimmed = spec.trim();
    let low = trimmed.to_ascii_lowercase();
    if low == "ind" || low == "inde" || low == "indep" || low == "independ" || low == "independent" {
        Ok(ReCovType::Independent)
    } else if low == "ex" || low == "exc" || low == "exch" || low == "exchangeable" {
        Ok(ReCovType::Exchangeable)
    } else if low == "id" || low == "ide" || low == "iden" || low == "ident" || low == "identity" {
        Ok(ReCovType::Identity)
    } else if low == "un" || low == "uns" || low == "unst" || low == "unstr" || low == "unstructured" {
        Ok(ReCovType::Unstructured)
    } else if let Some(inner) = parse_paren_option(trimmed, &["fixed"]) {
        Ok(ReCovType::Fixed(inner.trim().to_string()))
    } else if let Some(inner) = parse_paren_option(trimmed, &["pattern"]) {
        Ok(ReCovType::Pattern(inner.trim().to_string()))
    } else {
        Err(rc_err(198, format!("covariance({trimmed}) not allowed")))
    }
}

pub fn parse_residuals_opt(spec: &str) -> Result<ResidualCovSpec, String> {
    let (main, opts) = split_top_comma(spec.trim());
    let mut parts = main.split_whitespace();
    let head = parts.next().unwrap_or("independent").to_ascii_lowercase();
    let order_tok = parts.next();
    if parts.next().is_some() {
        return Err(rc_err(198, format!("invalid residuals({main}) specification")));
    }
    let parse_order = |min_order: usize, name: &str| -> Result<usize, String> {
        let Some(tok) = order_tok else {
            return Ok(1.max(min_order));
        };
        let ord = tok
            .parse::<usize>()
            .map_err(|_| rc_err(198, format!("invalid {name} order '{tok}'")))?;
        if ord < min_order {
            return Err(rc_err(198, format!("{name} order must be at least {min_order}")));
        }
        Ok(ord)
    };

    let cov_type = match head.as_str() {
        "ind" | "inde" | "indep" | "independent" => {
            if order_tok.is_some() {
                return Err(rc_err(198, format!("invalid residuals({main}) specification")));
            }
            ResidualCovType::Independent
        }
        "ex" | "exc" | "exch" | "exchangeable" => {
            if order_tok.is_some() {
                return Err(rc_err(198, format!("invalid residuals({main}) specification")));
            }
            ResidualCovType::Exchangeable
        }
        "ar" => ResidualCovType::Ar(parse_order(1, "ar")?),
        "ma" => ResidualCovType::Ma(parse_order(1, "ma")?),
        "un" | "uns" | "unst" | "unstructured" => {
            if order_tok.is_some() {
                return Err(rc_err(198, format!("invalid residuals({main}) specification")));
            }
            ResidualCovType::Unstructured
        }
        "ba" | "ban" | "band" | "banded" => ResidualCovType::Banded(match order_tok {
            None => None,
            Some(tok) => {
                let ord = tok
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid banded order '{tok}'")))?;
                Some(ord)
            }
        }),
        "to" | "toe" | "toep" | "toeplitz" => ResidualCovType::Toeplitz(match order_tok {
            None => None,
            Some(tok) => {
                let ord = tok
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid toeplitz order '{tok}'")))?;
                if ord < 1 {
                    return Err(rc_err(198, "toeplitz order must be at least 1"));
                }
                Some(ord)
            }
        }),
        "exp" | "expo" | "exponential" => ResidualCovType::Exponential,
        "spexp" | "spexponential" | "sp_exponential" => ResidualCovType::SpExponential,
        "sppow" | "sppower" | "sp_power" => ResidualCovType::SpPower,
        "spgau" | "spgaussian" | "sp_gaussian" => ResidualCovType::SpGaussian,
        "spsph" | "spspherical" | "sp_spherical" => ResidualCovType::SpSpherical,
        other if other.starts_with("ar") && order_tok.is_none() && other[2..].parse::<usize>().is_ok() => {
            let ord = other[2..].parse::<usize>().unwrap();
            if ord == 0 {
                return Err(rc_err(198, "ar order must be at least 1"));
            }
            ResidualCovType::Ar(ord)
        }
        other if other.starts_with("ma") && order_tok.is_none() && other[2..].parse::<usize>().is_ok() => {
            let ord = other[2..].parse::<usize>().unwrap();
            if ord == 0 {
                return Err(rc_err(198, "ma order must be at least 1"));
            }
            ResidualCovType::Ma(ord)
        }
        other => {
            return Err(rc_err(
                198,
                format!("residuals({other}) covariance structure not allowed"),
            ));
        }
    };

    let parse_num = |v: &str, name: &str| -> Result<f64, String> {
        let num = v
            .trim()
            .parse::<f64>()
            .map_err(|_| rc_err(198, format!("invalid {name}({v})")))?;
        if !num.is_finite() {
            return Err(rc_err(198, format!("invalid {name}({v})")));
        }
        Ok(num)
    };

    let mut out = ResidualCovSpec {
        cov_type,
        ..ResidualCovSpec::default()
    };
    for opt in split_option_tokens(opts) {
        let low = opt.trim().to_ascii_lowercase();
        if let Some(v) = parse_paren_option(&opt, &["t", "time"]) {
            out.t_var = Some(v.trim().to_string());
        } else if let Some(v) = parse_paren_option(&opt, &["by"]) {
            out.by_var = Some(v.trim().to_string());
        } else if let Some(v) = parse_paren_option(&opt, &["coordinates", "coord", "coords"]) {
            out.coordinates = v.split_whitespace().map(|s| s.to_string()).collect();
        } else if low == "nugget" || low == "nug" {
            out.nugget = true;
        } else if let Some(v) = parse_paren_option(&opt, &["metric"]) {
            let m = v.trim().to_ascii_lowercase();
            out.metric = match m.as_str() {
                "euclidean" | "eucl" | "l2" => SpatialMetric::Euclidean,
                "euclideansquared" | "l2squared" => SpatialMetric::EuclideanSquared,
                "l1" | "manhattan" => SpatialMetric::L1,
                "greatcircle" | "gc" | "geodesic" => SpatialMetric::GreatCircle,
                "maximum" | "max" | "linf" | "chebyshev" => SpatialMetric::Maximum,
                other => return Err(rc_err(198, format!("metric({other}) not allowed"))),
            };
        } else if let Some(v) = parse_paren_option(&opt, &["initrange"]) {
            out.init_range = Some(parse_num(&v, "initrange")?);
        } else if let Some(v) = parse_paren_option(&opt, &["initnugget"]) {
            out.init_nugget = Some(parse_num(&v, "initnugget")?);
        } else if let Some(v) = parse_paren_option(&opt, &["phi0"]) {
            out.phi0 = Some(parse_num(&v, "phi0")?);
        } else if let Some(v) = parse_paren_option(&opt, &["distptile0"]) {
            out.distptile0 = Some(parse_num(&v, "distptile0")?);
        } else if let Some(v) = parse_paren_option(&opt, &["nugget0"]) {
            out.nugget0 = Some(parse_num(&v, "nugget0")?);
        } else if let Some(v) = parse_paren_option(&opt, &["init"]) {
            // generic spatial init fallback
            let mut nums = Vec::new();
            for t in v.split_whitespace() {
                nums.push(parse_num(t, "init")?);
            }
            if let Some(&r) = nums.first() {
                out.init_range = Some(r);
            }
            if let Some(&n) = nums.get(1) {
                out.init_nugget = Some(n);
            }
        } else if !low.is_empty() {
            return Err(rc_err(198, format!("option {opt} not allowed in residuals()")));
        }
    }
    Ok(out)
}

pub fn default_link_for_family(fam: MeFamily) -> MeLink {
    match fam {
        MeFamily::Gaussian | MeFamily::Tobit | MeFamily::Intreg => MeLink::Identity,
        MeFamily::Bernoulli | MeFamily::Binomial | MeFamily::Ordinal => MeLink::Logit,
        MeFamily::Poisson | MeFamily::NbinomialMean | MeFamily::NbinomialConstant | MeFamily::Gamma | MeFamily::Survival => MeLink::Log,
    }
}

pub fn is_valid_family_link(fam: MeFamily, link: MeLink) -> bool {
    match fam {
        MeFamily::Gaussian => matches!(link, MeLink::Identity | MeLink::Log),
        MeFamily::Bernoulli | MeFamily::Binomial | MeFamily::Ordinal => {
            matches!(link, MeLink::Logit | MeLink::Probit | MeLink::Cloglog)
        }
        MeFamily::Poisson | MeFamily::NbinomialMean | MeFamily::NbinomialConstant => {
            matches!(link, MeLink::Log)
        }
        MeFamily::Gamma => matches!(link, MeLink::Log | MeLink::Identity),
        MeFamily::Tobit | MeFamily::Intreg => matches!(link, MeLink::Identity),
        MeFamily::Survival => matches!(link, MeLink::Log | MeLink::Identity),
    }
}

pub fn default_family_link(cmd: MeCommand) -> (MeFamily, MeLink) {
    match cmd {
        MeCommand::Meglm | MeCommand::Mixed => (MeFamily::Gaussian, MeLink::Identity),
        MeCommand::Metobit => (MeFamily::Tobit, MeLink::Identity),
        MeCommand::Meintreg => (MeFamily::Intreg, MeLink::Identity),
        MeCommand::Melogit => (MeFamily::Bernoulli, MeLink::Logit),
        MeCommand::Meprobit => (MeFamily::Bernoulli, MeLink::Probit),
        MeCommand::Mecloglog => (MeFamily::Bernoulli, MeLink::Cloglog),
        MeCommand::Meologit => (MeFamily::Ordinal, MeLink::Logit),
        MeCommand::Meoprobit => (MeFamily::Ordinal, MeLink::Probit),
        MeCommand::Mepoisson => (MeFamily::Poisson, MeLink::Log),
        MeCommand::Menbreg => (MeFamily::NbinomialMean, MeLink::Log),
        MeCommand::Mestreg => (MeFamily::Survival, MeLink::Log),
        MeCommand::Menl => (MeFamily::Gaussian, MeLink::Identity),
    }
}

pub fn parse_family(spec: &str) -> Result<(MeFamily, Option<String>), String> {
    let trimmed = spec.trim();
    let low = trimmed.to_ascii_lowercase();
    if low == "gaussian" || low == "gau" || low == "normal" {
        Ok((MeFamily::Gaussian, None))
    } else if low == "bernoulli" || low == "ber" || low == "bern" {
        Ok((MeFamily::Bernoulli, None))
    } else if low == "binomial" || low == "bin" {
        Ok((MeFamily::Binomial, None))
    } else if let Some(inner) = parse_paren_option(trimmed, &["binomial", "bin"]) {
        Ok((MeFamily::Binomial, Some(inner.trim().to_string())))
    } else if low == "gamma" || low == "gam" {
        Ok((MeFamily::Gamma, None))
    } else if low == "nbinomial" || low == "nb" || low == "nbin" || low == "nbinomial mean" {
        Ok((MeFamily::NbinomialMean, None))
    } else if low == "nbinomial constant" || low == "nb constant" {
        Ok((MeFamily::NbinomialConstant, None))
    } else if let Some(inner) = parse_paren_option(trimmed, &["nbinomial", "nb", "nbin"]) {
        let il = inner.trim().to_ascii_lowercase();
        if il.starts_with("con") {
            Ok((MeFamily::NbinomialConstant, None))
        } else {
            Ok((MeFamily::NbinomialMean, None))
        }
    } else if low == "ordinal" || low == "ord" {
        Ok((MeFamily::Ordinal, None))
    } else if low == "poisson" || low == "poi" || low == "pois" {
        Ok((MeFamily::Poisson, None))
    } else {
        // Also support space-separated "binomial varname" or "nbinomial constant"
        let mut ws = trimmed.split_whitespace();
        let head = ws.next().unwrap_or("").to_ascii_lowercase();
        let arg = ws.next().map(|s| s.to_string());
        match head.as_str() {
            "binomial" | "bin" => Ok((MeFamily::Binomial, arg)),
            "nbinomial" | "nb" | "nbin" => {
                if arg.as_deref().is_some_and(|s| s.to_ascii_lowercase().starts_with("con")) {
                    Ok((MeFamily::NbinomialConstant, None))
                } else {
                    Ok((MeFamily::NbinomialMean, None))
                }
            }
            _ => Err(rc_err(198, format!("family({trimmed}) not allowed"))),
        }
    }
}

pub fn parse_link(spec: &str) -> Result<MeLink, String> {
    let low = spec.trim().to_ascii_lowercase();
    match low.as_str() {
        "identity" | "id" | "ide" => Ok(MeLink::Identity),
        "log" => Ok(MeLink::Log),
        "logit" | "logi" => Ok(MeLink::Logit),
        "probit" | "prob" => Ok(MeLink::Probit),
        "cloglog" | "clog" => Ok(MeLink::Cloglog),
        _ => Err(rc_err(198, format!("link({spec}) not allowed"))),
    }
}

pub fn parse_surv_dist(spec: &str) -> Result<MeSurvDist, String> {
    let low = spec.trim().to_ascii_lowercase();
    if "exponential".starts_with(&low) && !low.is_empty() {
        Ok(MeSurvDist::Exponential)
    } else if "weibull".starts_with(&low) && !low.is_empty() {
        Ok(MeSurvDist::Weibull)
    } else if low == "lognormal" || low == "lnormal" || low == "lnorm" || low == "logn" {
        Ok(MeSurvDist::Lognormal)
    } else if low == "loglogistic" || low == "llogistic" || low == "llog" || low == "logl" {
        Ok(MeSurvDist::Loglogistic)
    } else if "gamma".starts_with(&low) && !low.is_empty() {
        Ok(MeSurvDist::Gamma)
    } else {
        Err(rc_err(198, format!("distribution({spec}) not allowed")))
    }
}

/// Extract `[fw=wvar]` / `[pw=wvar]` / `[iw=wvar]` / `[aw=wvar]` from a varlist string.
fn extract_bracket_weight(s: &str) -> (String, Option<(String, String)>) {
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'[' {
            if let Some(rel_end) = s[i + 1..].find(']') {
                let inner = s[i + 1..i + 1 + rel_end].trim();
                if let Some((wt, wv)) = inner.split_once('=') {
                    let wt_low = wt.trim().to_ascii_lowercase();
                    let norm_wt = match wt_low.as_str() {
                        "fw" | "fweight" | "fweights" => "fweight",
                        "pw" | "pweight" | "pweights" => "pweight",
                        "iw" | "iweight" | "iweights" => "iweight",
                        "aw" | "aweight" | "aweights" => "aweight",
                        _ => "",
                    };
                    if !norm_wt.is_empty() {
                        let cleaned = format!("{} {}", s[..i].trim(), s[i + 1 + rel_end + 1..].trim())
                            .trim()
                            .to_string();
                        return (cleaned, Some((norm_wt.to_string(), wv.trim().to_string())));
                    }
                }
            }
        }
        i += 1;
    }
    (s.trim().to_string(), None)
}

pub fn parse_me_command(
    cmd: MeCommand,
    rest: &str,
    default_level: f64,
    split_qualifiers: fn(&str) -> Result<(String, Qualifiers), String>,
) -> Result<ParsedMeCommand, String> {
    let (default_fam, default_lnk) = default_family_link(cmd);
    let mut parsed = ParsedMeCommand {
        cmd,
        fe_varlist: String::new(),
        fe_if: None,
        fe_in: None,
        fe_weight: None,
        fe_noconstant: false,
        offset_var: None,
        exposure_var: None,
        asis: false,
        re_levels: Vec::new(),
        reml: false,
        family: default_fam,
        link: default_lnk,
        has_link: false,
        binomial: None,
        surv_dist: None,
        surv_aft: false,
        ll_opt: None,
        ul_opt: None,
        residual_cov: ResidualCovSpec::default(),
        df_method: None,
        dftable: None,
        small: false,
        vce: MeVce::Oim,
        vce_explicit: false,
        clustvar: None,
        int_method: None,
        int_points: 7,
        pwscale: None,
        constraints: None,
        startvalues: None,
        iterate: None,
        tolerance: None,
        ltolerance: None,
        nrtolerance: None,
        is_replay: false,
        level: default_level,
        show_variance: true,
        show_variance_explicit: None,
        show_eform: false,
        show_eform_explicit: None,
        eform_label: None,
        nohr: false,
        nofvlabel: false,
        nogroup: false,
        noheader: false,
        notable: false,
        nofetable: false,
        noretable: false,
        nolog: false,
        coeflegend: false,
        estmetric: false,
        noci: false,
        nopvalues: false,
    };

    let trimmed = rest.trim();
    if trimmed.is_empty() || trimmed.starts_with(',') {
        parsed.is_replay = true;
        let opts_str = trimmed.strip_prefix(',').unwrap_or("").trim();
        apply_global_opts(&mut parsed, opts_str)?;
        return Ok(parsed);
    }

    let segments = split_double_bars(trimmed);
    let fe_seg = &segments[0];
    let (fe_main, fe_opts) = split_top_comma(fe_seg);
    let (fe_no_w, fe_w) = extract_bracket_weight(fe_main);
    if matches!(fe_w, Some((ref wt, _)) if wt == "aweight") {
        return Err(rc_err(101, "aweights not allowed"));
    }
    parsed.fe_weight = fe_w;
    let (varlist_raw, quals) = split_qualifiers(&fe_no_w)?;
    parsed.fe_varlist = varlist_raw.trim().to_string();
    parsed.fe_if = quals.condition;
    parsed.fe_in = quals.in_range;

    // FE options (some users also place global options like `family()` or `or` on the FE side
    // in `meglm y x, family(bernoulli) link(logit) || id:`).
    apply_fe_or_global_opts(&mut parsed, fe_opts)?;

    // Parse RE equations
    let n_re = segments.len().saturating_sub(1);
    for (idx, seg) in segments.iter().skip(1).enumerate() {
        let is_last = idx + 1 == n_re;
        let (re_main, re_opts) = split_top_comma(seg);
        if is_last && re_main.trim().is_empty() {
            apply_global_opts(&mut parsed, re_opts)?;
            continue;
        }
        let Some(colon_pos) = re_main.find(':') else {
            return Err(rc_err(
                198,
                format!("random-effects equation requires 'levelvar: [varlist]', got '{re_main}'"),
            ));
        };
        let level_var = re_main[..colon_pos].trim().to_string();
        if level_var.is_empty() {
            return Err(rc_err(198, "random-effects equation requires a level variable before ':'"));
        }
        let is_all = level_var.eq_ignore_ascii_case("_all");
        let rhs_raw = re_main[colon_pos + 1..].trim();
        let rhs_tokens: Vec<String> = rhs_raw.split_whitespace().map(|s| s.to_string()).collect();

        let mut r_var: Option<String> = None;
        let mut re_vars: Vec<String> = Vec::new();
        for tok in rhs_tokens {
            if let Some(rv) = tok.strip_prefix("R.").or_else(|| tok.strip_prefix("r.")) {
                r_var = Some(rv.trim().to_string());
            } else {
                re_vars.push(tok);
            }
        }

        let mut re_nocons = r_var.is_some();
        let mut cov_type = if r_var.is_some() {
            ReCovType::Identity
        } else {
            ReCovType::Independent
        };
        let mut fw: Option<String> = None;
        let mut iw: Option<String> = None;
        let mut pw: Option<String> = None;
        let mut collinear = false;

        let mut global_tail: Vec<String> = Vec::new();
        let opt_tokens = split_option_tokens(re_opts);
        for opt in opt_tokens {
            let low = opt.trim().to_ascii_lowercase();
            if is_re_only_option(&opt) {
                if let Some(c) = parse_paren_option(&opt, &["cov", "covariance"]) {
                    cov_type = parse_re_cov(&c)?;
                } else if let Some(w) = parse_paren_option(&opt, &["fw", "fweight", "fweights"]) {
                    fw = Some(w.trim().to_string());
                } else if let Some(w) = parse_paren_option(&opt, &["iw", "iweight", "iweights"]) {
                    iw = Some(w.trim().to_string());
                } else if let Some(w) = parse_paren_option(&opt, &["pw", "pweight", "pweights"]) {
                    pw = Some(w.trim().to_string());
                } else if low == "collinear" || low == "col" {
                    collinear = true;
                }
            } else if is_nocons_opt(&opt) {
                // On an RE segment, `noconstant` applies to that RE level
                re_nocons = true;
            } else if is_last {
                global_tail.push(opt);
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed in random-effects equation")));
            }
        }

        if !global_tail.is_empty() {
            let joined = global_tail.join(" ");
            apply_global_opts(&mut parsed, &joined)?;
        }

        if r_var.is_some() && !matches!(cov_type, ReCovType::Identity | ReCovType::Exchangeable) {
            return Err(rc_err(
                198,
                "R.varname only allows covariance(identity) or covariance(exchangeable)",
            ));
        }
        parsed.re_levels.push(ReLevelSpec {
            level_var,
            is_all,
            r_var,
            re_vars,
            noconstant: re_nocons,
            cov_type,
            fweight: fw,
            iweight: iw,
            pweight: pw,
            collinear,
        });
    }

    if matches!(
        parsed.residual_cov.cov_type,
        ResidualCovType::Unstructured
            | ResidualCovType::Banded(_)
            | ResidualCovType::Ar(_)
            | ResidualCovType::Ma(_)
            | ResidualCovType::Toeplitz(_)
            | ResidualCovType::Exponential
    ) && parsed.residual_cov.t_var.is_none()
    {
        return Err(rc_err(
            198,
            "specified residuals() structure requires t(varname)",
        ));
    }
    if parsed.residual_cov.cov_type.is_spatial() && parsed.residual_cov.coordinates.is_empty() {
        return Err(rc_err(
            198,
            "spatial residuals structure requires coordinates(varlist)",
        ));
    }
    let has_resid_struct = parsed.residual_cov.cov_type != ResidualCovType::Independent
        || parsed.residual_cov.by_var.is_some();
    for sp in &parsed.re_levels {
        if sp.r_var.is_none() && sp.re_vars.is_empty() && sp.noconstant {
            if parsed.cmd != MeCommand::Mixed || !has_resid_struct {
                return Err(rc_err(
                    198,
                    "random-effects equation has no variables and noconstant was specified",
                ));
            }
            if matches!(sp.cov_type, ReCovType::Identity | ReCovType::Exchangeable) {
                return Err(rc_err(
                    198,
                    "random-effects equation has no variables and noconstant was specified",
                ));
            }
        }
    }

    // Validate family × link compatibility and eform labels on `meglm`
    if parsed.cmd == MeCommand::Meglm {
        if !is_valid_family_link(parsed.family, parsed.link) {
            return Err(rc_err(198, "link() not allowed with specified family()"));
        }
        if parsed.show_eform_explicit == Some(true) {
            if parsed.eform_label.as_deref() == Some("Odds ratio")
                && !matches!(parsed.family, MeFamily::Bernoulli | MeFamily::Binomial | MeFamily::Ordinal)
            {
                return Err(rc_err(198, "option or not allowed with this family"));
            }
            if parsed.eform_label.as_deref() == Some("IRR")
                && !matches!(
                    parsed.family,
                    MeFamily::Poisson | MeFamily::NbinomialMean | MeFamily::NbinomialConstant
                )
            {
                return Err(rc_err(198, "option irr not allowed with this family"));
            }
        }
    }

    // Validate offset() / exposure() compatibility
    if parsed.offset_var.is_some() && parsed.cmd == MeCommand::Mixed {
        return Err(rc_err(198, "option offset() not allowed"));
    }
    if parsed.exposure_var.is_some()
        && (!matches!(
            parsed.cmd,
            MeCommand::Mepoisson | MeCommand::Menbreg | MeCommand::Mestreg | MeCommand::Meglm
        ) || (parsed.cmd == MeCommand::Meglm && parsed.link != MeLink::Log))
    {
        return Err(rc_err(198, "option exposure() not allowed"));
    }
    if parsed.offset_var.is_some() && parsed.exposure_var.is_some() {
        return Err(rc_err(198, "may not specify both offset() and exposure()"));
    }

    // Default `show_eform` adjustments and distribution check for `mestreg`
    if parsed.cmd == MeCommand::Mestreg {
        let d = parsed
            .surv_dist
            .ok_or_else(|| rc_err(198, "option distribution() required"))?;
        if matches!(d, MeSurvDist::Lognormal | MeSurvDist::Loglogistic | MeSurvDist::Gamma) {
            parsed.surv_aft = true;
        }
        if parsed.surv_aft {
            if parsed.eform_label.as_deref() == Some("Haz. ratio") {
                return Err(rc_err(198, "option hr not allowed with AFT models"));
            }
            if parsed.show_eform_explicit != Some(true) {
                parsed.show_eform = false;
            }
        } else {
            if parsed.eform_label.as_deref() == Some("Time ratio") {
                return Err(rc_err(198, "option tratio not allowed with PH models"));
            }
            if parsed.nohr || parsed.show_eform_explicit == Some(false) {
                parsed.show_eform = false;
            } else {
                parsed.show_eform = true;
                if parsed.eform_label.is_none() {
                    parsed.eform_label = Some("Haz. ratio".to_string());
                }
            }
        }
    }

    // Check implicit `reml` / `int_method` defaults
    if parsed.int_method.is_none() {
        let is_crossed = parsed.re_levels.iter().any(|r| r.r_var.is_some());
        parsed.int_method = Some(if is_crossed {
            IntMethod::Laplace
        } else {
            IntMethod::Mvaghermite
        });
    }
    if matches!(
        parsed.int_method,
        Some(IntMethod::Pcaghermite | IntMethod::Pclaplace)
    ) {
        let ok = matches!(
            (parsed.family, parsed.link),
            (MeFamily::Bernoulli | MeFamily::Binomial, MeLink::Logit)
                | (MeFamily::Poisson, MeLink::Log)
        );
        if !ok {
            return Err(rc_err(
                198,
                "intmethod(pcaghermite/pclaplace) only allowed with logit or poisson models",
            ));
        }
    }

    Ok(parsed)
}

fn apply_fe_or_global_opts(parsed: &mut ParsedMeCommand, opts_str: &str) -> Result<(), String> {
    let mut rest: Vec<String> = Vec::new();
    for opt in split_option_tokens(opts_str) {
        if is_nocons_opt(&opt) {
            parsed.fe_noconstant = true;
        } else if let Some(v) = parse_paren_option(&opt, &["offset", "off"]) {
            parsed.offset_var = Some(v.trim().to_string());
        } else if let Some(v) = parse_paren_option(&opt, &["exposure", "exp"]) {
            parsed.exposure_var = Some(v.trim().to_string());
        } else if opt.trim().eq_ignore_ascii_case("asis") {
            parsed.asis = true;
        } else {
            rest.push(opt);
        }
    }
    if !rest.is_empty() {
        apply_global_opts(parsed, &rest.join(" "))?;
    }
    Ok(())
}

fn apply_global_opts(parsed: &mut ParsedMeCommand, opts_str: &str) -> Result<(), String> {
    for opt in split_option_tokens(opts_str) {
        let low = opt.trim().to_ascii_lowercase();
        if low.is_empty() {
            continue;
        }
        if low == "reml" {
            if parsed.cmd != MeCommand::Mixed {
                return Err(rc_err(198, "option reml not allowed"));
            }
            parsed.reml = true;
        } else if low == "mle" || low == "ml" {
            if parsed.cmd != MeCommand::Mixed {
                return Err(rc_err(198, "option mle not allowed"));
            }
            parsed.reml = false;
        } else if low == "variance" || low == "var" {
            parsed.show_variance = true;
            parsed.show_variance_explicit = Some(true);
        } else if low == "stddeviations" || low == "stddev" || low == "std" {
            parsed.show_variance = false;
            parsed.show_variance_explicit = Some(false);
        } else if low == "or" {
            if !matches!(parsed.cmd, MeCommand::Melogit | MeCommand::Meologit | MeCommand::Meglm) {
                return Err(rc_err(198, "option or not allowed"));
            }
            parsed.show_eform = true;
            parsed.show_eform_explicit = Some(true);
            parsed.eform_label = Some("Odds ratio".to_string());
        } else if low == "irr" {
            if !matches!(parsed.cmd, MeCommand::Mepoisson | MeCommand::Menbreg | MeCommand::Meglm) {
                return Err(rc_err(198, "option irr not allowed"));
            }
            parsed.show_eform = true;
            parsed.show_eform_explicit = Some(true);
            parsed.eform_label = Some("IRR".to_string());
        } else if low == "hr" {
            if parsed.cmd != MeCommand::Mestreg {
                return Err(rc_err(198, "option hr not allowed"));
            }
            parsed.show_eform = true;
            parsed.show_eform_explicit = Some(true);
            parsed.eform_label = Some("Haz. ratio".to_string());
        } else if low == "nohr" {
            if parsed.cmd != MeCommand::Mestreg {
                return Err(rc_err(198, "option nohr not allowed"));
            }
            parsed.nohr = true;
            parsed.show_eform = false;
            parsed.show_eform_explicit = Some(false);
        } else if low == "coef" {
            parsed.nohr = true;
            parsed.show_eform = false;
            parsed.show_eform_explicit = Some(false);
        } else if low == "tr" || low == "tratio" {
            if parsed.cmd != MeCommand::Mestreg {
                return Err(rc_err(198, "option tratio not allowed"));
            }
            parsed.show_eform = true;
            parsed.show_eform_explicit = Some(true);
            parsed.eform_label = Some("Time ratio".to_string());
        } else if low == "eform" {
            parsed.show_eform = true;
            parsed.show_eform_explicit = Some(true);
            parsed.eform_label = Some("exp(b)".to_string());
        } else if let Some(lbl) = parse_paren_option(&opt, &["eform"]) {
            parsed.show_eform = true;
            parsed.show_eform_explicit = Some(true);
            parsed.eform_label = Some(lbl.trim().trim_matches('"').to_string());
        } else if low == "time" || low == "aft" {
            if parsed.cmd != MeCommand::Mestreg {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
            parsed.surv_aft = true;
        } else if low == "nofvlabel" || low == "nofvlab" {
            parsed.nofvlabel = true;
        } else if low == "nogroup" || low == "nogr" {
            parsed.nogroup = true;
        } else if low == "noheader" || low == "nohead" {
            parsed.noheader = true;
        } else if low == "notable" || low == "notab" {
            parsed.notable = true;
        } else if low == "nofetable" {
            parsed.nofetable = true;
        } else if low == "noretable" {
            parsed.noretable = true;
        } else if low == "noci" {
            parsed.noci = true;
        } else if low == "nopvalues" || low == "nopval" {
            parsed.nopvalues = true;
        } else if low == "nolog" || low == "log" || low == "nocnsreport" || low == "nostderr"
            || low == "noomitted" || low == "noomit" || low == "vsquish" || low == "noemptycells"
            || low == "baselevels" || low == "baselevel" || low == "allbaselevels"
            || low == "nolstretch"
            || low == "difficult" || low == "diff" || low == "trace" || low == "gradient"
            || low == "showstep" || low == "hessian" || low == "showtolerance"
            || low == "nonrtolerance" || low == "dnumerical" || low == "collinear"
            || low == "noreturntable"
            || low == "noanchortable"
        {
            if low == "nolog" {
                parsed.nolog = true;
            }
        } else if low == "coeflegend" || low == "coefl" {
            parsed.coeflegend = true;
        } else if low == "estmetric" || low == "estm" {
            parsed.estmetric = true;
        } else if low == "noestimate" || low == "noest" {
            return Err(rc_err(198, format!("option {opt} is not implemented")));
        } else if low == "small" {
            return Err(rc_err(198, "option small not allowed"));
        } else if low == "robust" || low == "rob" || low == "r" {
            parsed.vce = MeVce::Robust;
            parsed.vce_explicit = true;
        } else if let Some(v) = parse_paren_option(&opt, &["vce"]) {
            parsed.vce_explicit = true;
            let mut ws = v.split_whitespace();
            let vt = ws.next().unwrap_or("").to_ascii_lowercase();
            match vt.as_str() {
                "oim" | "conventional" => parsed.vce = MeVce::Oim,
                "robust" | "rob" | "r" => parsed.vce = MeVce::Robust,
                "cluster" | "cl" => {
                    let cv = ws
                        .next()
                        .ok_or_else(|| rc_err(198, "vce(cluster) requires a cluster variable"))?;
                    if ws.next().is_some() {
                        return Err(rc_err(198, "vce(cluster) allows only one cluster variable"));
                    }
                    parsed.vce = MeVce::Cluster;
                    parsed.clustvar = Some(cv.to_string());
                }
                other => return Err(rc_err(198, format!("vce({other}) not allowed"))),
            }
        } else if let Some(v) = parse_paren_option(&opt, &["f", "fam", "family"]) {
            if parsed.cmd != MeCommand::Meglm {
                return Err(rc_err(198, "option family() not allowed"));
            }
            let (fam, bin) = parse_family(&v)?;
            parsed.family = fam;
            if !parsed.has_link {
                parsed.link = default_link_for_family(fam);
            }
            if bin.is_some() {
                parsed.binomial = bin;
            }
        } else if let Some(v) = parse_paren_option(&opt, &["l", "link"]) {
            if parsed.cmd != MeCommand::Meglm {
                return Err(rc_err(198, "option link() not allowed"));
            }
            parsed.link = parse_link(&v)?;
            parsed.has_link = true;
        } else if let Some(v) = parse_paren_option(&opt, &["binomial", "bin"]) {
            if !matches!(
                parsed.cmd,
                MeCommand::Meglm | MeCommand::Melogit | MeCommand::Meprobit | MeCommand::Mecloglog
            ) {
                return Err(rc_err(198, "option binomial() not allowed"));
            }
            parsed.binomial = Some(v.trim().to_string());
            parsed.family = MeFamily::Binomial;
            if parsed.cmd == MeCommand::Meglm && !parsed.has_link {
                parsed.link = MeLink::Logit;
            }
        } else if let Some(v) = parse_paren_option(&opt, &["disp", "dispersion"]) {
            if parsed.cmd != MeCommand::Menbreg {
                return Err(rc_err(198, "option dispersion() not allowed"));
            }
            let dl = v.trim().to_ascii_lowercase();
            if dl == "constant" || dl == "const" || dl == "con" {
                parsed.family = MeFamily::NbinomialConstant;
            } else if dl == "mean" || dl == "m" {
                parsed.family = MeFamily::NbinomialMean;
            } else {
                return Err(rc_err(198, format!("dispersion({v}) not allowed")));
            }
        } else if let Some(v) = parse_paren_option(&opt, &["d", "dist", "distribution"]) {
            if parsed.cmd != MeCommand::Mestreg {
                return Err(rc_err(198, "option distribution() not allowed"));
            }
            parsed.surv_dist = Some(parse_surv_dist(&v)?);
        } else if low == "ll" {
            if parsed.cmd != MeCommand::Metobit {
                return Err(rc_err(198, "option ll not allowed"));
            }
            parsed.ll_opt = Some(String::new());
        } else if let Some(v) = parse_paren_option(&opt, &["ll"]) {
            if parsed.cmd != MeCommand::Metobit {
                return Err(rc_err(198, "option ll() not allowed"));
            }
            parsed.ll_opt = Some(v.trim().to_string());
        } else if low == "ul" {
            if parsed.cmd != MeCommand::Metobit {
                return Err(rc_err(198, "option ul not allowed"));
            }
            parsed.ul_opt = Some(String::new());
        } else if let Some(v) = parse_paren_option(&opt, &["ul"]) {
            if parsed.cmd != MeCommand::Metobit {
                return Err(rc_err(198, "option ul() not allowed"));
            }
            parsed.ul_opt = Some(v.trim().to_string());
        } else if let Some(v) = parse_paren_option(&opt, &["res", "resid", "residual", "residuals"]) {
            if parsed.cmd != MeCommand::Mixed {
                return Err(rc_err(198, "option residuals() not allowed"));
            }
            parsed.residual_cov = parse_residuals_opt(&v)?;
        } else if let Some(v) = parse_paren_option(&opt, &["dfm", "dfmethod"]) {
            if parsed.cmd != MeCommand::Mixed {
                return Err(rc_err(198, "option dfmethod() not allowed"));
            }
            let dm = DfMethod::from_name(&v)
                .ok_or_else(|| rc_err(198, format!("dfmethod({v}) not allowed")))?;
            parsed.df_method = Some(dm);
        } else if let Some(v) = parse_paren_option(&opt, &["dftable", "dftab"]) {
            if parsed.cmd != MeCommand::Mixed {
                return Err(rc_err(198, "option dftable() not allowed"));
            }
            let dft = v.trim().to_ascii_lowercase();
            match dft.as_str() {
                "default" | "ci" | "pvalue" | "pv" | "pvalues" => {
                    parsed.dftable = Some(dft);
                }
                _ => return Err(rc_err(198, format!("dftable({v}) not allowed"))),
            }
        } else if let Some(v) = parse_paren_option(&opt, &["intm", "intmethod"]) {
            if parsed.cmd == MeCommand::Mixed {
                return Err(rc_err(198, "option intmethod() not allowed"));
            }
            let im = IntMethod::from_name(&v)
                .ok_or_else(|| rc_err(198, format!("intmethod({v}) not allowed")))?;
            parsed.int_method = Some(im);
        } else if let Some(v) = parse_paren_option(&opt, &["intp", "intpoints"]) {
            if parsed.cmd == MeCommand::Mixed {
                return Err(rc_err(198, "option intpoints() not allowed"));
            }
            let pts: usize = v
                .trim()
                .parse()
                .map_err(|_| rc_err(198, format!("invalid intpoints({v})")))?;
            parsed.int_points = pts.max(1);
        } else if let Some(v) = parse_paren_option(&opt, &["pwscale"]) {
            let vl = v.trim().to_ascii_lowercase();
            parsed.pwscale = match vl.as_str() {
                "size" => Some(PwScale::Size),
                "effective" | "eff" => Some(PwScale::Effective),
                "gk" => Some(PwScale::Gk),
                _ => return Err(rc_err(198, format!("pwscale({v}) not allowed"))),
            };
        } else if let Some(v) = parse_paren_option(&opt, &["level", "lev"]) {
            let lv = v
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid level({v})")))?;
            if !lv.is_finite() || !(10.0..=99.99).contains(&lv) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            parsed.level = lv;
        } else if let Some(v) = parse_paren_option(&opt, &["c", "constr", "constraints"]) {
            if parsed.cmd == MeCommand::Mixed {
                return Err(rc_err(198, "option constraints() not allowed"));
            }
            parsed.constraints = Some(v.trim().to_string());
        } else if parse_paren_option(&opt, &["from"]).is_some() {
            return Err(rc_err(198, format!("option {opt} is not implemented")));
        } else if let Some(v) = parse_paren_option(&opt, &["startvalues", "startval"]) {
            parsed.startvalues = Some(v.trim().to_ascii_lowercase());
        } else if low == "startgrid" || parse_paren_option(&opt, &["startgrid"]).is_some() {
            // accepted
        } else if let Some(v) = parse_paren_option(&opt, &["iter", "iterate"]) {
            let it = v
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid iterate({v})")))?;
            parsed.iterate = Some(it);
        } else if let Some(v) = parse_paren_option(&opt, &["tol", "tolerance"]) {
            let tv = v
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid tolerance({v})")))?;
            if !tv.is_finite() || tv < 0.0 {
                return Err(rc_err(198, format!("invalid tolerance({v})")));
            }
            parsed.tolerance = Some(tv);
        } else if let Some(v) = parse_paren_option(&opt, &["ltol", "ltolerance"]) {
            let tv = v
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid ltolerance({v})")))?;
            if !tv.is_finite() || tv < 0.0 {
                return Err(rc_err(198, format!("invalid ltolerance({v})")));
            }
            parsed.ltolerance = Some(tv);
        } else if let Some(v) = parse_paren_option(&opt, &["nrtol", "nrtolerance"]) {
            let tv = v
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid nrtolerance({v})")))?;
            if !tv.is_finite() || tv < 0.0 {
                return Err(rc_err(198, format!("invalid nrtolerance({v})")));
            }
            parsed.nrtolerance = Some(tv);
        } else if let Some(v) = parse_paren_option(&opt, &["offset", "off"]) {
            parsed.offset_var = Some(v.trim().to_string());
        } else if let Some(v) = parse_paren_option(&opt, &["exposure", "exp"]) {
            parsed.exposure_var = Some(v.trim().to_string());
        } else if parse_paren_option(
            &opt,
            &[
                "emiter",
                "emiterate",
                "emtol",
                "emtolerance",
                "technique",
                "tech",
                "cformat",
                "pformat",
                "sformat",
                "fvwrap",
                "fvwrapon",
                "matsize",
            ],
        )
        .is_some()
            || low == "emlog"
            || low == "nostd"
            || low == "stddeviations"
        {
        } else if low == "emonly" {
            return Err(rc_err(198, "option emonly is not implemented"));
        } else if is_nocons_opt(&opt) {
            parsed.fe_noconstant = true;
        } else if low == "asis" {
            parsed.asis = true;
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    Ok(())
}
