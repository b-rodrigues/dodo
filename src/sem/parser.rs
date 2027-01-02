use std::collections::HashMap;

use crate::errors::rc_err;
use crate::interpreter::{parse_paren_option, split_comma, split_option_tokens, split_qualifiers};
use crate::regression::WeightKind;
use crate::sem::{
    CovSpec, CovStructureKind, CovStructureSpec, EmOptsSpec, EqFamilyOptions, GsemFamily, GsemLink,
    IntMethod, LclassSpec, MeanSpec, ParamConstraint, PathSpec, ReliabilitySpec, RhsTerm,
    SemMethod, SemModelSpec, SemVce, StartValuesSpec, VarSpec,
};

/// Parse a `sem` or `gsem` command line (everything after `sem` / `gsem`).
pub fn parse_sem_command(rest: &str, is_gsem: bool, svy: bool, default_level: f64) -> Result<SemModelSpec, String> {
    let mut spec = SemModelSpec {
        is_gsem,
        svy,
        level: default_level,
        ..Default::default()
    };

    let (main_raw, opts_raw) = split_comma_outside_parens(rest);
    let main_raw = main_raw.trim();

    if main_raw.is_empty() {
        spec.is_replay = true;
        parse_sem_options(opts_raw, &mut spec)?;
        return Ok(spec);
    }

    // Separate trailing `if`/`in`/weight from parenthesized paths.
    // Note: in `sem (x1 <- L) (x2 <- L) if age > 20 [pw=w], options`,
    // qualifiers appear outside all parentheses.
    let (paths_part, tail_part) = split_paths_and_qualifiers(main_raw)?;
    if !tail_part.is_empty() {
        let (_rem, if_in) = split_qualifiers(tail_part)?;
        spec.if_expr = if_in.condition;
        spec.in_range = if_in.in_range;
        if let Some(w) = parse_weight_clause(tail_part)? {
            spec.weight = Some(w);
        }
    }

    // Parse options first so `family()`/`link()` defaults and `nocapslatent` are known if needed.
    parse_sem_options(opts_raw, &mut spec)?;

    if paths_part.trim().is_empty() {
        spec.is_replay = true;
        return Ok(spec);
    }

    // Parse sequence of `[selector:] (path_expr [, eq_opts])`
    parse_paths(paths_part, &mut spec)?;

    // Ensure `cov()` / `var()` / `means()` items that appear inside `paths_part` (Stata allows both)
    // are handled inside parse_paths.

    // Check global xconditional default:
    // For method(mlmv) or noxconditional, xconditional is false.
    if spec.noxconditional_explicit {
        spec.xconditional = false;
    } else if spec.xconditional_explicit {
        spec.xconditional = true;
    }

    Ok(spec)
}

/// Split at the first comma at parenthesis depth 0.
pub fn split_comma_outside_parens(s: &str) -> (&str, &str) {
    let mut depth = 0usize;
    let mut in_quote = false;
    for (i, ch) in s.char_indices() {
        match ch {
            '"' => in_quote = !in_quote,
            '(' if !in_quote => depth += 1,
            ')' if !in_quote => depth = depth.saturating_sub(1),
            ',' if !in_quote && depth == 0 => return (&s[..i], &s[i + 1..]),
            _ => {}
        }
    }
    (s, "")
}

/// Separate the parenthesized path expressions (possibly with `1:` prefixes) from trailing `if`/`in`/`[w=...]`.
fn split_paths_and_qualifiers(s: &str) -> Result<(&str, &str), String> {
    let bytes = s.as_bytes();
    let mut i = 0;
    let mut last_path_end = 0;
    let mut saw_paren = false;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        // Check if we're at a weight bracket `[` or keyword `if`/`in`
        if bytes[i] == b'[' && saw_paren {
            return Ok((&s[..i], &s[i..]));
        }
        if saw_paren {
            let rem = &s[i..];
            if starts_with_kw(rem, "if") || starts_with_kw(rem, "in") {
                return Ok((&s[..i], &s[i..]));
            }
        }
        // Check for selector prefix like `1:` or `1 2:`
        let scan_start = i;
        while i < bytes.len() && bytes[i] != b'(' && bytes[i] != b',' && bytes[i] != b'[' {
            i += 1;
        }
        if i < bytes.len() && bytes[i] == b'(' {
            // Find matching closing paren
            let mut depth = 0usize;
            let mut in_q = false;
            while i < bytes.len() {
                let c = bytes[i];
                if c == b'"' {
                    in_q = !in_q;
                } else if !in_q && c == b'(' {
                    depth += 1;
                } else if !in_q && c == b')' {
                    depth -= 1;
                    if depth == 0 {
                        i += 1;
                        saw_paren = true;
                        last_path_end = i;
                        break;
                    }
                }
                i += 1;
            }
            if depth != 0 {
                return Err(rc_err(198, "unmatched parenthesis in sem/gsem specification"));
            }
        } else {
            // No paren ahead; if we never saw a paren, this might be shorthand without parens like `x1 x2 <- L`
            if !saw_paren {
                let _ = scan_start;
                // Check if there is an `<-` or `->` arrow before `if`/`in`/`[`
                if s.contains("<-") || s.contains("->") {
                    let rem = &s[scan_start..];
                    if let Some(pos) = find_trailing_qualifier(rem) {
                        return Ok((&s[..scan_start + pos], &rem[pos..]));
                    }
                    return Ok((s, ""));
                }
            }
            return Ok((&s[..last_path_end], &s[last_path_end..]));
        }
    }
    Ok((s, ""))
}

fn find_trailing_qualifier(s: &str) -> Option<usize> {
    let mut depth = 0usize;
    let bytes = s.as_bytes();
    for i in 0..bytes.len() {
        match bytes[i] {
            b'(' => depth += 1,
            b')' => depth = depth.saturating_sub(1),
            b'[' if depth == 0 => return Some(i),
            _ if depth == 0
                && (i == 0 || bytes[i - 1].is_ascii_whitespace())
                    && (starts_with_kw(&s[i..], "if") || starts_with_kw(&s[i..], "in"))
                => {
                    return Some(i);
                }
            _ => {}
        }
    }
    None
}

fn starts_with_kw(s: &str, kw: &str) -> bool {
    if s.len() < kw.len() {
        return false;
    }
    let head = &s[..kw.len()];
    if !head.eq_ignore_ascii_case(kw) {
        return false;
    }
    match s[kw.len()..].chars().next() {
        None => true,
        Some(c) => c.is_ascii_whitespace() || c == '(',
    }
}

fn parse_weight_clause(s: &str) -> Result<Option<(WeightKind, String)>, String> {
    let Some(start) = s.find('[') else {
        return Ok(None);
    };
    let Some(end_rel) = s[start..].find(']') else {
        return Err(rc_err(198, "unclosed weight bracket '['"));
    };
    let inside = s[start + 1..start + end_rel].trim();
    if inside.is_empty() {
        return Ok(None);
    }
    let (kind_s, expr_s) = inside
        .split_once('=')
        .ok_or_else(|| rc_err(198, format!("invalid weight specification '[{inside}]'")))?;
    let kind = match kind_s.trim().to_ascii_lowercase().as_str() {
        "fw" | "fweight" | "fweights" => WeightKind::FWeight,
        "pw" | "pweight" | "pweights" => WeightKind::PWeight,
        "aw" | "aweight" | "aweights" => WeightKind::AWeight,
        "iw" | "iweight" | "iweights" => WeightKind::IWeight,
        other => return Err(rc_err(198, format!("unknown weight type '{other}'"))),
    };
    let wvar = expr_s.trim();
    if wvar.is_empty() {
        return Err(rc_err(198, "weight expression required"));
    }
    Ok(Some((kind, wvar.to_string())))
}

fn parse_paths(paths_part: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    let t = paths_part.trim();
    if !t.contains('(') && (t.contains("<-") || t.contains("->")) {
        parse_single_paren_block(t, None, spec)?;
        return Ok(());
    }

    let bytes = t.as_bytes();
    let mut i = 0;
    let mut pending_selector: Option<String> = None;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        if bytes[i] == b'(' {
            let start = i + 1;
            let mut depth = 1usize;
            let mut in_q = false;
            i += 1;
            while i < bytes.len() && depth > 0 {
                let c = bytes[i];
                if c == b'"' {
                    in_q = !in_q;
                } else if !in_q && c == b'(' {
                    depth += 1;
                } else if !in_q && c == b')' {
                    depth -= 1;
                }
                i += 1;
            }
            if depth != 0 {
                return Err(rc_err(198, "unmatched '(' in model specification"));
            }
            let inner = &t[start..i - 1];
            parse_single_paren_block(inner, pending_selector.take(), spec)?;
        } else {
            // Read up to next '(' — could be a selector like `1:` or `1 2:` or `g1:`
            let start = i;
            while i < bytes.len() && bytes[i] != b'(' {
                i += 1;
            }
            let prefix = t[start..i].trim();
            if let Some(sel) = prefix.strip_suffix(':') {
                pending_selector = Some(sel.trim().to_string());
            } else if !prefix.is_empty() {
                // Allow inline `1: (path)` without space or e.g. `cov(...)` already handled below
                if prefix.contains(':') {
                    let (sel, _) = prefix.split_once(':').unwrap();
                    pending_selector = Some(sel.trim().to_string());
                } else {
                    return Err(rc_err(198, format!("unexpected token '{prefix}' in sem/gsem specification")));
                }
            }
        }
    }
    Ok(())
}

fn parse_single_paren_block(inner: &str, mut selector: Option<String>, spec: &mut SemModelSpec) -> Result<(), String> {
    let inner = inner.trim();
    if inner.is_empty() {
        return Ok(());
    }

    // Check for leading selector inside parentheses, e.g. `(1: y <- x)`
    let body = if !inner.starts_with("cov(") && !inner.starts_with("var(") && !inner.starts_with("means(") {
        if let Some(colon_pos) = find_selector_colon(inner) {
            selector = Some(inner[..colon_pos].trim().to_string());
            inner[colon_pos + 1..].trim()
        } else {
            inner
        }
    } else {
        inner
    };

    // Split path vs per-path options at top-level comma
    let (expr_part, eq_opts_part) = split_comma_outside_parens(body);
    let expr_part = expr_part.trim();

    // Check for `cov(...)`, `var(...)`, `means(...)`? Normally those are options,
    // not inside path parens, except Stata allows `(_all <- ...)` etc.
    let mut eq_opts = EqFamilyOptions::default();
    if !eq_opts_part.trim().is_empty() {
        parse_eq_options(eq_opts_part, &mut eq_opts)?;
    }

    // Split by arrows `<-` and `->` preserving arrow direction for chained paths.
    // E.g. `(x1 x2 <- L1 <- L2)` or `(L1 -> L2 -> y1)` or `(x1 <- L1 x2)`
    let segments = split_by_arrows(expr_part)?;
    if segments.len() == 1 {
        // Standalone endogenous spec with only intercept, e.g. `(y <- )` is 2 segments;
        // if 1 segment with no arrow, treat as `(y <- )` (intercept-only equation).
        let (lhs, lhs_levels) = parse_lhs_targets(&segments[0].0)?;
        if !lhs.is_empty() {
            spec.paths.push(PathSpec {
                selector,
                lhs,
                lhs_levels,
                rhs: Vec::new(),
                opts: eq_opts,
            });
        }
        return Ok(());
    }

    for k in 0..segments.len() - 1 {
        let arrow = segments[k].1.as_deref().unwrap_or("<-");
        let left = segments[k].0.trim();
        let right = segments[k + 1].0.trim();
        let (lhs_str, rhs_str) = if arrow == "<-" {
            (left, right)
        } else {
            (right, left)
        };
        let (lhs, lhs_levels) = parse_lhs_targets(lhs_str)?;
        let mut rhs = Vec::new();
        let mut local_eq_opts = eq_opts.clone();
        parse_rhs_terms(rhs_str, &mut rhs, &mut local_eq_opts, &selector)?;
        if lhs.is_empty() && arrow == "<-" && !rhs.is_empty() {
            // Shorthand `( <- var1 var2 ...)` for observed exogenous covariance model (Example 16)
            spec.paths.push(PathSpec {
                selector: selector.clone(),
                lhs: Vec::new(),
                lhs_levels: HashMap::new(),
                rhs,
                opts: local_eq_opts,
            });
            continue;
        }
        if lhs.is_empty() {
            return Err(rc_err(198, format!("missing target variable in path '({inner})'")));
        }
        spec.paths.push(PathSpec {
            selector: selector.clone(),
            lhs,
            lhs_levels,
            rhs,
            opts: local_eq_opts,
        });
    }

    Ok(())
}

fn find_selector_colon(s: &str) -> Option<usize> {
    let mut depth = 0usize;
    for (i, ch) in s.char_indices() {
        match ch {
            '(' | '[' => depth += 1,
            ')' | ']' => depth = depth.saturating_sub(1),
            ':' if depth == 0 => {
                let before = s[..i].trim();
                // Selector is digits (possibly space-separated) or identifier like `g1`
                if !before.is_empty()
                    && before.split_whitespace().all(|tok| {
                        tok.chars().all(|c| c.is_ascii_alphanumeric() || c == '_')
                    })
                    && !before.contains("<-")
                    && !before.contains("->")
                {
                    // Avoid mistaking `eq:var` inside `<-` if there's an arrow before colon
                    return Some(i);
                }
                return None;
            }
            '<' | '-' if depth == 0
                && (s[i..].starts_with("<-") || s[i..].starts_with("->")) => {
                    return None;
                }
            _ => {}
        }
    }
    None
}

fn split_by_arrows(s: &str) -> Result<Vec<(String, Option<String>)>, String> {
    let mut segs: Vec<(String, Option<String>)> = Vec::new();
    let bytes = s.as_bytes();
    let mut start = 0usize;
    let mut i = 0usize;
    let mut depth = 0usize;
    while i < bytes.len() {
        match bytes[i] {
            b'(' | b'[' => {
                depth += 1;
                i += 1;
            }
            b')' | b']' => {
                depth = depth.saturating_sub(1);
                i += 1;
            }
            b'<' if depth == 0 && i + 1 < bytes.len() && bytes[i + 1] == b'-' => {
                segs.push((s[start..i].trim().to_string(), Some("<-".to_string())));
                i += 2;
                start = i;
            }
            b'-' if depth == 0 && i + 1 < bytes.len() && bytes[i + 1] == b'>' => {
                segs.push((s[start..i].trim().to_string(), Some("->".to_string())));
                i += 2;
                start = i;
            }
            _ => i += 1,
        }
    }
    segs.push((s[start..].trim().to_string(), None));
    Ok(segs)
}

fn parse_lhs_targets(s: &str) -> Result<(Vec<String>, HashMap<String, String>), String> {
    let mut names = Vec::new();
    let mut levels = HashMap::new();
    for tok in s.split_whitespace() {
        // Handle selector prefix if attached, or `M1[id]`
        let clean = tok.trim();
        if clean.is_empty() {
            continue;
        }
        if let Some(br) = clean.find('[') {
            if let Some(end) = clean.rfind(']') {
                let base = clean[..br].to_string();
                let lvl = clean[br + 1..end].to_string();
                levels.insert(base.clone(), lvl);
                names.push(base);
                continue;
            }
        }
        // Keep trailing `@...` annotation (e.g., `(q1-q8)@1` in gsem Rasch) so gsem_engine can expand it
        names.push(clean.to_string());
    }
    Ok((names, levels))
}

fn parse_rhs_terms(
    s: &str,
    out: &mut Vec<RhsTerm>,
    eq_opts: &mut EqFamilyOptions,
    selector: &Option<String>,
) -> Result<(), String> {
    let tokens = tokenize_sem_terms(s);
    for tok in tokens {
        let tok = tok.trim();
        if tok.is_empty() {
            continue;
        }
        // Extract trailing `@constraint` and `init(#)`
        let (base_part, constraint, init) = parse_term_annotations(tok)?;

        // Check for explicit intercept term `_cons`
        if base_part == "_cons" {
            eq_opts.cons_constraint = Some(constraint);
            if init.is_some() {
                eq_opts.cons_init = init;
            }
            continue;
        }

        // Handle multilevel latent `M1[id]` or `1.u#M2[id]`
        let is_factor = base_part.contains('.') || base_part.contains('#');
        let (name, level) = extract_name_and_level(&base_part);

        out.push(RhsTerm {
            raw: base_part,
            name,
            level,
            is_factor,
            constraint,
            init,
            selector: selector.clone(),
        });
    }
    Ok(())
}

fn tokenize_sem_terms(s: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        while i < bytes.len() && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let start = i;
        let mut depth = 0usize;
        while i < bytes.len() {
            let c = bytes[i];
            if c == b'(' || c == b'[' {
                depth += 1;
                i += 1;
            } else if c == b')' || c == b']' {
                depth = depth.saturating_sub(1);
                i += 1;
            } else if c.is_ascii_whitespace() && depth == 0 {
                // Keep trailing `init(#)` attached? Check if next token is `init(`
                break;
            } else {
                i += 1;
            }
        }
        let tok = s[start..i].to_string();
        // Attach a following `init(...)` token if separated by whitespace
        if tok.to_ascii_lowercase().starts_with("init(") && !out.is_empty() {
            let last = out.last_mut().unwrap();
            last.push(' ');
            last.push_str(&tok);
        } else {
            out.push(tok);
        }
    }
    out
}

fn parse_term_annotations(tok: &str) -> Result<(String, ParamConstraint, Option<f64>), String> {
    let mut s = tok.trim().to_string();
    let mut init: Option<f64> = None;
    let mut constraint = ParamConstraint::Free;

    // Extract `init(#)` if present (case-insensitive)
    if let Some(pos) = s.to_ascii_lowercase().find("init(") {
        if let Some(end_rel) = s[pos..].find(')') {
            let inner = s[pos + 5..pos + end_rel].trim();
            let v: f64 = inner
                .parse()
                .map_err(|_| rc_err(198, format!("invalid init value '{inner}'")))?;
            init = Some(v);
            let before = s[..pos].trim().to_string();
            let after = s[pos + end_rel + 1..].trim().to_string();
            s = format!("{before}{after}");
        }
    }

    // Extract `@#` or `@(name)` or `@name`
    if let Some(at_pos) = find_at_outside_brackets(&s) {
        let ann = s[at_pos + 1..].trim();
        let ann_clean = ann
            .strip_prefix('(')
            .and_then(|x| x.strip_suffix(')'))
            .unwrap_or(ann)
            .trim();
        if let Ok(v) = ann_clean.parse::<f64>() {
            constraint = ParamConstraint::Fixed(v);
        } else if !ann_clean.is_empty() {
            constraint = ParamConstraint::Named(ann_clean.to_string());
        }
        s = s[..at_pos].trim().to_string();
    }

    Ok((s, constraint, init))
}

fn find_at_outside_brackets(s: &str) -> Option<usize> {
    let mut depth = 0usize;
    for (i, ch) in s.char_indices() {
        match ch {
            '(' | '[' => depth += 1,
            ')' | ']' => depth = depth.saturating_sub(1),
            '@' if depth == 0 => return Some(i),
            _ => {}
        }
    }
    None
}

fn extract_name_and_level(s: &str) -> (String, Option<String>) {
    if let Some(br) = s.find('[') {
        if let Some(end) = s.rfind(']') {
            let base = s[..br].to_string();
            let lvl = s[br + 1..end].to_string();
            return (base, Some(lvl));
        }
    }
    (s.to_string(), None)
}

fn parse_eq_options(opts_str: &str, eq: &mut EqFamilyOptions) -> Result<(), String> {
    for opt in split_option_tokens(opts_str) {
        let opt = opt.trim();
        if opt.is_empty() {
            continue;
        }
        let low = opt.to_ascii_lowercase();
        match low.as_str() {
            "noconstant" | "noconst" | "nocons" | "noco" => eq.noconstant = true,
            "aft" => {
                eq.aft = true;
                eq.ph = false;
            }
            "ph" => {
                eq.ph = true;
                eq.aft = false;
            }
            "logit" | "logi" => {
                eq.family = Some(GsemFamily::Bernoulli);
                eq.link = Some(GsemLink::Logit);
            }
            "probit" | "prob" => {
                eq.family = Some(GsemFamily::Bernoulli);
                eq.link = Some(GsemLink::Probit);
            }
            "cloglog" | "clogl" => {
                eq.family = Some(GsemFamily::Bernoulli);
                eq.link = Some(GsemLink::Cloglog);
            }
            "ologit" | "ologi" => {
                eq.family = Some(GsemFamily::Ordinal);
                eq.link = Some(GsemLink::Logit);
            }
            "oprobit" | "oprob" => {
                eq.family = Some(GsemFamily::Ordinal);
                eq.link = Some(GsemLink::Probit);
            }
            "ocloglog" | "oclogl" => {
                eq.family = Some(GsemFamily::Ordinal);
                eq.link = Some(GsemLink::Cloglog);
            }
            "mlogit" | "mlogi" => {
                eq.family = Some(GsemFamily::Multinomial);
                eq.link = Some(GsemLink::Logit);
            }
            "poisson" | "poiss" | "po" => {
                eq.family = Some(GsemFamily::Poisson);
                eq.link = Some(GsemLink::Log);
            }
            "nbreg" | "nbre" => {
                eq.family = Some(GsemFamily::Nbinomial { mean_disp: true });
                eq.link = Some(GsemLink::Log);
            }
            "regress" | "regre" | "reg" => {
                eq.family = Some(GsemFamily::Gaussian);
                eq.link = Some(GsemLink::Identity);
            }
            "exponential" | "expon" | "exp" => {
                eq.family = Some(GsemFamily::Exponential);
                eq.link = Some(GsemLink::Log);
            }
            "weibull" | "weib" | "wei" => {
                eq.family = Some(GsemFamily::Weibull);
                eq.link = Some(GsemLink::Log);
            }
            "llogistic" | "loglogistic" | "llog" => {
                eq.family = Some(GsemFamily::Loglogistic);
                eq.link = Some(GsemLink::Log);
            }
            "lnormal" | "lognormal" | "lnor" => {
                eq.family = Some(GsemFamily::Lognormal);
                eq.link = Some(GsemLink::Log);
            }
            _ => {
                if let Some(val) = opt_arg(opt, &["family", "fam", "f"]) {
                    eq.family = Some(parse_family_spec(&val, eq)?);
                } else if let Some(val) = opt_arg(opt, &["link", "lin", "l"]) {
                    eq.link = Some(parse_link_spec(&val)?);
                } else if let Some(val) = opt_arg(opt, &["exposure", "expos", "exp"]) {
                    eq.exposure = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["offset", "off"]) {
                    eq.offset = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["lcensored", "lcens", "lcen"]) {
                    eq.lcensored = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["rcensored", "rcens", "rcen"]) {
                    eq.rcensored = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["udepvar", "udep"]) {
                    eq.udepvar = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["failure", "fail"]) {
                    eq.failure = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["ltruncated", "ltrunc"]) {
                    eq.ltruncated = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["baseoutcome", "base"]) {
                    if let Ok(b) = val.trim().parse::<i64>() {
                        eq.base_outcome = Some(b);
                    }
                } else {
                    return Err(rc_err(198, format!("unknown equation option '{opt}'")));
                }
            }
        }
    }
    Ok(())
}

fn parse_family_spec(raw: &str, eq: &mut EqFamilyOptions) -> Result<GsemFamily, String> {
    let mut parts = raw.split_whitespace();
    let head = parts
        .next()
        .unwrap_or("")
        .trim_end_matches(',')
        .to_ascii_lowercase();
    let rest_tokens: Vec<&str> = parts.collect();
    let rest_joined = rest_tokens.join(" ");

    // Parse family sub-options like `failure(d)` or `lcensored(0)` or `udepvar(u)`
    let (fam_name, fam_opts) = split_comma(&rest_joined);
    let _ = fam_name;
    let scan = format!("{rest_joined} {fam_opts}");
    if let Some(v) = extract_inline_paren(&scan, "failure").or_else(|| extract_inline_paren(&scan, "fail")) {
        eq.failure = Some(v);
    }
    if let Some(v) = extract_inline_paren(&scan, "ltruncated").or_else(|| extract_inline_paren(&scan, "ltrunc")) {
        eq.ltruncated = Some(v);
    }
    if let Some(v) = extract_inline_paren(&scan, "lcensored").or_else(|| extract_inline_paren(&scan, "lcens")) {
        eq.lcensored = Some(v);
    }
    if let Some(v) = extract_inline_paren(&scan, "rcensored").or_else(|| extract_inline_paren(&scan, "rcens")) {
        eq.rcensored = Some(v);
    }
    if let Some(v) = extract_inline_paren(&scan, "udepvar").or_else(|| extract_inline_paren(&scan, "udep")) {
        eq.udepvar = Some(v);
    }
    if rest_tokens.iter().any(|t| t.eq_ignore_ascii_case("aft")) {
        eq.aft = true;
        eq.ph = false;
    }
    if rest_tokens.iter().any(|t| t.eq_ignore_ascii_case("ph")) {
        eq.ph = true;
        eq.aft = false;
    }

    match head.as_str() {
        "gaussian" | "gauss" | "gau" | "normal" | "norm" => Ok(GsemFamily::Gaussian),
        "bernoulli" | "bern" | "ber" => Ok(GsemFamily::Bernoulli),
        "binomial" | "binom" | "bin" => {
            let trials_tok = rest_tokens.first().copied().unwrap_or("1");
            if let Ok(cnt) = trials_tok.parse::<f64>() {
                Ok(GsemFamily::Binomial {
                    trials: None,
                    count: Some(cnt),
                })
            } else {
                Ok(GsemFamily::Binomial {
                    trials: Some(trials_tok.to_string()),
                    count: None,
                })
            }
        }
        "ordinal" | "ord" => Ok(GsemFamily::Ordinal),
        "multinomial" | "multinom" | "multi" => Ok(GsemFamily::Multinomial),
        "poisson" | "poiss" | "poi" => Ok(GsemFamily::Poisson),
        "nbinomial" | "nbinom" | "nbin" | "nb" => {
            let mean_disp = !rest_tokens
                .iter()
                .any(|t| t.to_ascii_lowercase().starts_with("const"));
            Ok(GsemFamily::Nbinomial { mean_disp })
        }
        "gamma" | "gam" => Ok(GsemFamily::Gamma),
        "beta" | "bet" => Ok(GsemFamily::Beta),
        "pointmass" | "pointm" => Ok(GsemFamily::Pointmass),
        "exponential" | "expon" | "exp" => Ok(GsemFamily::Exponential),
        "weibull" | "weib" | "wei" => Ok(GsemFamily::Weibull),
        "loglogistic" | "llogistic" | "loglog" => Ok(GsemFamily::Loglogistic),
        "lognormal" | "lnormal" | "lognorm" => Ok(GsemFamily::Lognormal),
        other => Err(rc_err(198, format!("unknown gsem family '{other}'"))),
    }
}

fn extract_inline_paren(s: &str, name: &str) -> Option<String> {
    let low = s.to_ascii_lowercase();
    let needle = format!("{name}(");
    let pos = low.find(&needle)?;
    let start = pos + needle.len();
    let end = s[start..].find(')')?;
    Some(s[start..start + end].trim().to_string())
}

fn parse_link_spec(raw: &str) -> Result<GsemLink, String> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "identity" | "ident" | "id" => Ok(GsemLink::Identity),
        "log" => Ok(GsemLink::Log),
        "logit" | "logi" => Ok(GsemLink::Logit),
        "probit" | "prob" => Ok(GsemLink::Probit),
        "cloglog" | "clogl" => Ok(GsemLink::Cloglog),
        other => Err(rc_err(198, format!("unknown gsem link '{other}'"))),
    }
}

fn parse_sem_options(opts_str: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    for opt in split_option_tokens(opts_str) {
        let opt = opt.trim();
        if opt.is_empty() {
            continue;
        }
        let low = opt.to_ascii_lowercase();
        match low.as_str() {
            "standardized" | "standardize" | "stand" | "sta" => spec.standardized = true,
            "byparm" | "bypar" | "byp" => spec.byparm = true,
            "coeflegend" | "coefleg" | "coefl" => spec.coeflegend = true,
            "eform" | "efor" | "efo" => spec.eform = true,
            "noestimate" | "noest" | "noe" => spec.noestimate = true,
            "nocapslatent" | "nocapsl" | "nocaps" => spec.nocapslatent = true,
            "noanchor" | "noanch" => spec.noanchor = true,
            "nomes" | "nome" => spec.nomes = true,
            "nomeans" | "nomean" => spec.nomeans = true,
            "noxconditional" | "noxcond" => spec.noxconditional_explicit = true,
            "xconditional" | "xcond" => spec.xconditional_explicit = true,
            "listwise" | "listw" => spec.listwise = true,
            "nm1" => spec.nm1 = true,
            "allmissing" | "allmiss" => spec.allmissing = true,
            "nonrtolerance" | "nonrtol" => spec.nonrtolerance = true,
            "noheader" | "nohead" | "nodvheader" | "nodvhead" => spec.noheader = true,
            "nofootnote" | "nofoot" => spec.nofootnote = true,
            "nocnsreport" | "nocnsr" => spec.nocnsreport = true,
            "nodescribe" | "nodesc" => spec.nodescribe = true,
            "notable" | "notab" => spec.notable = true,
            "nolog" => spec.nolog = true,
            "difficult" | "diff" => {}
            "trace" | "gradient" | "hessian" | "showstep" | "showtolerance" => {}
            "noconstant" | "noconst" | "nocons" => spec.global_eq_opts.noconstant = true,
            "aft" => {
                spec.global_eq_opts.aft = true;
                spec.global_eq_opts.ph = false;
            }
            "ph" => {
                spec.global_eq_opts.ph = true;
                spec.global_eq_opts.aft = false;
            }
            // Shorthand gsem family+link options
            "logit" | "logi" => {
                spec.global_eq_opts.family = Some(GsemFamily::Bernoulli);
                spec.global_eq_opts.link = Some(GsemLink::Logit);
            }
            "probit" | "prob" => {
                spec.global_eq_opts.family = Some(GsemFamily::Bernoulli);
                spec.global_eq_opts.link = Some(GsemLink::Probit);
            }
            "cloglog" | "clogl" => {
                spec.global_eq_opts.family = Some(GsemFamily::Bernoulli);
                spec.global_eq_opts.link = Some(GsemLink::Cloglog);
            }
            "ologit" | "ologi" => {
                spec.global_eq_opts.family = Some(GsemFamily::Ordinal);
                spec.global_eq_opts.link = Some(GsemLink::Logit);
            }
            "oprobit" | "oprob" => {
                spec.global_eq_opts.family = Some(GsemFamily::Ordinal);
                spec.global_eq_opts.link = Some(GsemLink::Probit);
            }
            "ocloglog" | "oclogl" => {
                spec.global_eq_opts.family = Some(GsemFamily::Ordinal);
                spec.global_eq_opts.link = Some(GsemLink::Cloglog);
            }
            "mlogit" | "mlogi" => {
                spec.global_eq_opts.family = Some(GsemFamily::Multinomial);
                spec.global_eq_opts.link = Some(GsemLink::Logit);
            }
            "poisson" | "poiss" => {
                spec.global_eq_opts.family = Some(GsemFamily::Poisson);
                spec.global_eq_opts.link = Some(GsemLink::Log);
            }
            "nbreg" | "nbre" => {
                spec.global_eq_opts.family = Some(GsemFamily::Nbinomial { mean_disp: true });
                spec.global_eq_opts.link = Some(GsemLink::Log);
            }
            "exponential" | "expon" => {
                spec.global_eq_opts.family = Some(GsemFamily::Exponential);
                spec.global_eq_opts.link = Some(GsemLink::Log);
            }
            "weibull" | "weib" => {
                spec.global_eq_opts.family = Some(GsemFamily::Weibull);
                spec.global_eq_opts.link = Some(GsemLink::Log);
            }
            "llogistic" | "loglogistic" => {
                spec.global_eq_opts.family = Some(GsemFamily::Loglogistic);
                spec.global_eq_opts.link = Some(GsemLink::Log);
            }
            "lnormal" | "lognormal" => {
                spec.global_eq_opts.family = Some(GsemFamily::Lognormal);
                spec.global_eq_opts.link = Some(GsemLink::Log);
            }
            "regress" | "regre" => {
                spec.global_eq_opts.family = Some(GsemFamily::Gaussian);
                spec.global_eq_opts.link = Some(GsemLink::Identity);
            }
            _ => {
                if let Some(val) = opt_arg(opt, &["method", "meth", "met"]) {
                    spec.method = match val.trim().to_ascii_lowercase().as_str() {
                        "ml" => SemMethod::Ml,
                        "mlmv" => {
                            spec.xconditional = false;
                            SemMethod::Mlmv
                        }
                        "adf" => SemMethod::Adf,
                        other => return Err(rc_err(198, format!("unknown sem method '{other}'"))),
                    };
                } else if let Some(val) = opt_arg(opt, &["vce"]) {
                    spec.vce = parse_vce_spec(&val)?;
                    spec.svy_vce_explicit = true;
                } else if let Some(val) = opt_arg(opt, &["latent", "lat"]) {
                    for v in val.split_whitespace() {
                        if !v.is_empty() {
                            spec.latent_vars.push(v.to_string());
                        }
                    }
                } else if let Some(val) = opt_arg(opt, &["cov", "covariance"]) {
                    parse_cov_option(&val, spec)?;
                } else if let Some(val) = opt_arg(opt, &["var", "variance"]) {
                    parse_var_option(&val, spec)?;
                } else if let Some(val) = opt_arg(opt, &["means", "mean"]) {
                    parse_mean_option(&val, spec)?;
                } else if let Some(val) = opt_arg(opt, &["covstructure", "covstruct", "covstr", "covs"]) {
                    parse_covstructure_option(&val, spec)?;
                } else if let Some(val) = opt_arg(opt, &["reliability", "reliab", "rel"]) {
                    parse_reliability_option(&val, spec)?;
                } else if let Some(val) = opt_arg(opt, &["constraints", "constraint", "constr", "cons"]) {
                    for tok in val.split_whitespace() {
                        if let Some((a_s, b_s)) = tok.split_once('/') {
                            let a = a_s
                                .trim()
                                .parse::<i64>()
                                .map_err(|_| rc_err(198, format!("invalid constraint specification '{tok}'")))?;
                            let b = b_s
                                .trim()
                                .parse::<i64>()
                                .map_err(|_| rc_err(198, format!("invalid constraint specification '{tok}'")))?;
                            if a <= b {
                                for id in a..=b {
                                    spec.constraint_ids.push(id);
                                }
                            } else {
                                for id in (b..=a).rev() {
                                    spec.constraint_ids.push(id);
                                }
                            }
                        } else {
                            let id = tok
                                .parse::<i64>()
                                .map_err(|_| rc_err(198, format!("invalid constraint specification '{tok}'")))?;
                            spec.constraint_ids.push(id);
                        }
                    }
                } else if let Some(val) = opt_arg(opt, &["group", "gr"]) {
                    spec.group_var = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["ginvariant", "ginvar", "ginv"]) {
                    let list: Vec<String> = val
                        .split_whitespace()
                        .map(|s| s.to_ascii_lowercase())
                        .collect();
                    spec.ginvariant = Some(list);
                } else if let Some(val) = opt_arg(opt, &["lclass", "lcl"]) {
                    parse_lclass_option(&val, spec)?;
                } else if let Some(val) = opt_arg(opt, &["lcinvariant", "lcinvar", "lcinv"]) {
                    let list: Vec<String> = val
                        .split_whitespace()
                        .map(|s| s.to_ascii_lowercase())
                        .collect();
                    spec.lcinvariant = Some(list);
                } else if let Some(val) = opt_arg(opt, &["select", "sel"]) {
                    for tok in val.split_whitespace() {
                        if let Ok(g) = tok.parse::<i64>() {
                            spec.select_groups.push(g);
                        }
                    }
                } else if let Some(val) = opt_arg(opt, &["from"]) {
                    spec.from_spec = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["family", "fam"]) {
                    spec.global_eq_opts.family = Some(parse_family_spec(&val, &mut spec.global_eq_opts)?);
                } else if let Some(val) = opt_arg(opt, &["link", "lin"]) {
                    spec.global_eq_opts.link = Some(parse_link_spec(&val)?);
                } else if let Some(val) = opt_arg(opt, &["exposure", "expos"]) {
                    spec.global_eq_opts.exposure = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["offset", "off"]) {
                    spec.global_eq_opts.offset = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["lcensored", "lcens"]) {
                    spec.global_eq_opts.lcensored = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["rcensored", "rcens"]) {
                    spec.global_eq_opts.rcensored = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["udepvar", "udep"]) {
                    spec.global_eq_opts.udepvar = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["failure", "fail"]) {
                    spec.global_eq_opts.failure = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["ltruncated", "ltrunc"]) {
                    spec.global_eq_opts.ltruncated = Some(val.trim().to_string());
                } else if let Some(val) = opt_arg(opt, &["intmethod", "intmeth", "intm"]) {
                    spec.intmethod = match val.trim().to_ascii_lowercase().as_str() {
                        "mvaghermite" | "mvagh" | "mv" => IntMethod::Mvaghermite,
                        "ghermite" | "gherm" | "gh" => IntMethod::Ghermite,
                        "laplace" | "lap" => IntMethod::Laplace,
                        other => return Err(rc_err(198, format!("unknown intmethod '{other}'"))),
                    };
                } else if let Some(val) = opt_arg(opt, &["intpoints", "intp"]) {
                    if let Ok(p) = val.trim().parse::<usize>() {
                        spec.intpoints = Some(p);
                    }
                } else if let Some(val) = opt_arg(opt, &["startvalues", "startval", "startv"]) {
                    parse_startvalues_option(&val, &mut spec.startvalues)?;
                } else if let Some(val) = opt_arg(opt, &["emopts", "emopt"]) {
                    parse_emopts_option(&val, &mut spec.emopts)?;
                } else if let Some(val) = opt_arg(opt, &["iterate", "iter"]) {
                    if let Ok(it) = val.trim().parse::<usize>() {
                        spec.iterate = Some(it);
                    }
                } else if let Some(val) = opt_arg(opt, &["tolerance", "tol"]) {
                    if let Ok(v) = val.trim().parse::<f64>() {
                        spec.tolerance = Some(v);
                    }
                } else if let Some(val) = opt_arg(opt, &["ltolerance", "ltol"]) {
                    if let Ok(v) = val.trim().parse::<f64>() {
                        spec.ltolerance = Some(v);
                    }
                } else if let Some(val) = opt_arg(opt, &["level", "lev", "l"]) {
                    if let Ok(v) = val.trim().parse::<f64>() {
                        spec.level = v;
                    }
                } else if let Some(val) = opt_arg(opt, &["baseoutcome", "base"]) {
                    if let Ok(b) = val.trim().parse::<i64>() {
                        spec.global_eq_opts.base_outcome = Some(b);
                    }
                } else if low.starts_with("technique(") || low.starts_with("tech(") || low.starts_with("format(") {
                    // Accepted no-op formatting/solver hint
                } else {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }
        }
    }
    Ok(())
}

fn opt_arg(opt: &str, names: &[&str]) -> Option<String> {
    parse_paren_option(opt, names)
}

fn parse_vce_spec(val: &str) -> Result<SemVce, String> {
    let mut parts = val.split_whitespace();
    let head = parts.next().unwrap_or("").to_ascii_lowercase();
    match head.as_str() {
        "oim" | "oi" => Ok(SemVce::Oim),
        "eim" | "ei" => Ok(SemVce::Eim),
        "opg" | "op" => Ok(SemVce::Opg),
        "robust" | "rob" | "r" => Ok(SemVce::Robust),
        "cluster" | "clust" | "cl" => {
            let cv = parts
                .next()
                .ok_or_else(|| rc_err(198, "cluster variable required"))?;
            Ok(SemVce::Cluster(cv.to_string()))
        }
        "sbentler" | "sbent" | "sb" => Ok(SemVce::Sbentler),
        other => Err(rc_err(198, format!("unknown vce({other})"))),
    }
}

fn parse_cov_option(val: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    // Examples: `e.y1*e.y2`, `e.y1*e.y2@0`, `L1*L2`, `1: e.y1*e.y2`, `M1[id]*M2[id]`
    let val = val.trim();
    let (selector, body) = if let Some(cp) = find_selector_colon(val) {
        (Some(val[..cp].trim().to_string()), val[cp + 1..].trim())
    } else {
        (None, val)
    };
    for tok in tokenize_sem_terms(body) {
        let (pair_s, constraint, init) = parse_term_annotations(&tok)?;
        if let Some(star) = pair_s.find('*') {
            let v1 = pair_s[..star].trim().to_string();
            let v2 = pair_s[star + 1..].trim().to_string();
            spec.cov_specs.push(CovSpec {
                var1: v1,
                var2: v2,
                constraint,
                init,
                selector: selector.clone(),
            });
        }
    }
    Ok(())
}

fn parse_var_option(val: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    let val = val.trim();
    let (selector, body) = if let Some(cp) = find_selector_colon(val) {
        (Some(val[..cp].trim().to_string()), val[cp + 1..].trim())
    } else {
        (None, val)
    };
    for tok in tokenize_sem_terms(body) {
        let (vname, constraint, init) = parse_term_annotations(&tok)?;
        if !vname.is_empty() {
            spec.var_specs.push(VarSpec {
                var: vname,
                constraint,
                init,
                selector: selector.clone(),
            });
        }
    }
    Ok(())
}

fn parse_mean_option(val: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    let val = val.trim();
    let (selector, body) = if let Some(cp) = find_selector_colon(val) {
        (Some(val[..cp].trim().to_string()), val[cp + 1..].trim())
    } else {
        (None, val)
    };
    for tok in tokenize_sem_terms(body) {
        let (vname, constraint, init) = parse_term_annotations(&tok)?;
        if !vname.is_empty() {
            spec.mean_specs.push(MeanSpec {
                var: vname,
                constraint,
                init,
                selector: selector.clone(),
            });
        }
    }
    Ok(())
}

fn parse_covstructure_option(val: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    let val = val.trim();
    let (selector, body) = if let Some(cp) = find_selector_colon(val) {
        (Some(val[..cp].trim().to_string()), val[cp + 1..].trim())
    } else {
        (None, val)
    };
    let (target_s, struct_s) = split_comma_outside_parens(body);
    let structure = match struct_s.trim().to_ascii_lowercase().as_str() {
        "unstructured" | "unstruct" | "un" => CovStructureKind::Unstructured,
        "diagonal" | "diag" | "di" => CovStructureKind::Diagonal,
        "identity" | "ident" | "id" => CovStructureKind::Identity,
        "exchangeable" | "exch" | "ex" => CovStructureKind::Exchangeable,
        "zero" | "zer" => CovStructureKind::Zero,
        other if other.starts_with("pattern") => CovStructureKind::Pattern(1),
        _ => CovStructureKind::Unstructured,
    };
    spec.cov_structures.push(CovStructureSpec {
        target: target_s.trim().to_string(),
        structure,
        selector,
    });
    Ok(())
}

fn parse_reliability_option(val: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    let toks: Vec<&str> = val.split_whitespace().collect();
    if toks.len() < 2 || !toks.len().is_multiple_of(2) {
        return Err(rc_err(198, "reliability() requires var # pairs"));
    }
    let mut i = 0;
    while i + 1 < toks.len() {
        let var = toks[i].to_string();
        let rel: f64 = toks[i + 1]
            .parse()
            .map_err(|_| rc_err(198, format!("invalid reliability value '{}'", toks[i + 1])))?;
        if rel <= 0.0 || rel > 1.0 {
            return Err(rc_err(198, "reliability must be in (0, 1]"));
        }
        spec.reliability_specs.push(ReliabilitySpec { var, reliability: rel });
        i += 2;
    }
    Ok(())
}

fn parse_lclass_option(val: &str, spec: &mut SemModelSpec) -> Result<(), String> {
    let toks: Vec<&str> = val.split_whitespace().collect();
    if toks.len() < 2 {
        return Err(rc_err(198, "lclass() requires class name and number of classes"));
    }
    let name = toks[0].to_string();
    let n_classes: usize = toks[1]
        .parse()
        .map_err(|_| rc_err(198, format!("invalid class count '{}'", toks[1])))?;
    if n_classes < 1 {
        return Err(rc_err(198, "lclass() requires at least 1 class"));
    }
    let mut base_class = None;
    for t in &toks[2..] {
        let low = t.to_ascii_lowercase();
        if let Some(b) = extract_inline_paren(&low, "base") {
            if let Ok(bi) = b.parse::<usize>() {
                base_class = Some(bi);
            }
        }
    }
    spec.lclass.push(LclassSpec {
        name,
        n_classes,
        base_class,
    });
    Ok(())
}

fn parse_startvalues_option(val: &str, sv: &mut StartValuesSpec) -> Result<(), String> {
    let (main, opts) = split_comma_outside_parens(val);
    let main_t = main.trim();
    let main_low = main_t.to_ascii_lowercase();
    if let Some(cid) = extract_inline_paren(main_t, "classid") {
        sv.method = "classid".to_string();
        sv.classid_var = Some(cid);
    } else if main_low.starts_with("classid ") {
        sv.method = "classid".to_string();
        sv.classid_var = main_t.split_whitespace().nth(1).map(|s| s.to_string());
    } else if let Some(j) = extract_inline_paren(main_t, "jitter") {
        sv.method = "jitter".to_string();
        sv.jitter = j.parse().ok();
    } else {
        sv.method = main_low.split_whitespace().next().unwrap_or("classpr").to_string();
    }
    for opt in split_option_tokens(opts) {
        if let Some(d) = opt_arg(&opt, &["draws", "draw"]) {
            sv.draws = d.trim().parse().ok();
        } else if let Some(s) = opt_arg(&opt, &["seed"]) {
            sv.seed = s.trim().parse().ok();
        }
    }
    Ok(())
}

fn parse_emopts_option(val: &str, em: &mut EmOptsSpec) -> Result<(), String> {
    for opt in split_option_tokens(val) {
        let low = opt.to_ascii_lowercase();
        if low == "log" {
            em.log = true;
        } else if low == "nolog" {
            em.log = false;
        } else if let Some(it) = opt_arg(&opt, &["iterate", "iter"]) {
            em.iterate = it.trim().parse().ok();
        } else if let Some(tol) = opt_arg(&opt, &["tolerance", "tol"]) {
            em.tolerance = tol.trim().parse().ok();
        }
    }
    Ok(())
}
