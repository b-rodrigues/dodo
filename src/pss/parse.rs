//! Parsing helpers for `power` and `ciwidth` commands.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Opt {
    pub name: String,
    pub inner: Option<String>,
}

/// Split a command tail at the first comma not nested in parentheses.
pub fn split_main_opts(s: &str) -> (&str, &str) {
    let mut depth = 0i32;
    for (i, ch) in s.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => {
                if depth > 0 {
                    depth -= 1;
                }
            }
            ',' if depth == 0 => return (&s[..i], &s[i + 1..]),
            _ => {}
        }
    }
    (s, "")
}

/// Split option text at top-level whitespace while preserving parenthesized groups.
pub fn split_opts(s: &str) -> Vec<Opt> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    let mut in_quote = false;
    let mut quote_char = '"';
    let flush = |cur: &mut String, out: &mut Vec<Opt>| {
        let tok = cur.trim().to_string();
        cur.clear();
        if tok.is_empty() {
            return;
        }
        out.push(parse_one_opt(&tok));
    };
    for ch in s.chars() {
        if in_quote {
            cur.push(ch);
            if ch == quote_char {
                in_quote = false;
            }
            continue;
        }
        match ch {
            '"' | '\'' => {
                in_quote = true;
                quote_char = ch;
                cur.push(ch);
            }
            '(' => {
                depth += 1;
                cur.push(ch);
            }
            ')' => {
                if depth > 0 {
                    depth -= 1;
                }
                cur.push(ch);
            }
            c if c.is_whitespace() && depth == 0 => flush(&mut cur, &mut out),
            _ => cur.push(ch),
        }
    }
    flush(&mut cur, &mut out);
    out
}

fn parse_one_opt(tok: &str) -> Opt {
    let lower = tok.to_ascii_lowercase();
    if let Some(open) = tok.find('(') {
        if tok.ends_with(')') {
            let name = tok[..open].trim().to_ascii_lowercase();
            let inner = tok[open + 1..tok.len() - 1].to_string();
            if !name.is_empty() {
                return Opt {
                    name,
                    inner: Some(inner),
                };
            }
        }
    }
    if let Some(eq) = tok.find('=') {
        let name = tok[..eq].trim().to_ascii_lowercase();
        let rhs = tok[eq + 1..].trim().to_string();
        if !name.is_empty() {
            return Opt {
                name,
                inner: Some(rhs),
            };
        }
    }
    Opt {
        name: lower,
        inner: None,
    }
}

fn expand_range(start: f64, step: f64, end: f64, raw: &str, out: &mut Vec<f64>) -> Result<(), String> {
    if step == 0.0 || !step.is_finite() || !(start.is_finite() && end.is_finite()) {
        return Err(format!("invalid numlist: {raw}"));
    }
    let ratio = (end - start) / step;
    if !ratio.is_finite() || ratio < -1e-11 {
        return Err(format!("invalid numlist: {raw}"));
    }
    let n = (ratio + 1e-11).floor() as i64 + 1;
    if !(1..=1_000_000).contains(&n) {
        return Err(format!("invalid numlist: {raw}"));
    }
    let snap_tol = 1e-11 * step.abs().max(1.0);
    for i in 0..n {
        let mut v = start + i as f64 * step;
        if i == n - 1 && (v - end).abs() <= snap_tol {
            v = end;
        }
        out.push(v);
    }
    Ok(())
}

/// Parse a Stata numlist into a vector of f64 values.
///
/// Supports whitespace-separated numbers, `start(step)end`, `a/b`, `a to c`,
/// and `a b to c`.
pub fn parse_numlist(raw: &str) -> Result<Vec<f64>, String> {
    let s = strip_outer_parens(raw.trim());
    let tokens: Vec<&str> = s.split_whitespace().collect();
    let mut out = Vec::new();
    let mut idx = 0usize;
    while idx < tokens.len() {
        let tok = tokens[idx].trim();
        if tok.is_empty() {
            idx += 1;
            continue;
        }
        // Stata's `a b to c` form: look ahead before parsing `tok` alone.
        if idx + 3 < tokens.len()
            && tokens[idx + 2].eq_ignore_ascii_case("to")
            && tok.parse::<f64>().is_ok()
            && tokens[idx + 1].parse::<f64>().is_ok()
            && tokens[idx + 3].parse::<f64>().is_ok()
        {
            let a: f64 = tok.parse().map_err(|_| format!("invalid numlist: {raw}"))?;
            let b: f64 = tokens[idx + 1]
                .parse()
                .map_err(|_| format!("invalid numlist: {raw}"))?;
            let c: f64 = tokens[idx + 3]
                .parse()
                .map_err(|_| format!("invalid numlist: {raw}"))?;
            expand_range(a, b - a, c, raw, &mut out)?;
            idx += 4;
            continue;
        }
        // Stata's `a to c` form (unit step +1 or -1).
        if idx + 2 < tokens.len()
            && tokens[idx + 1].eq_ignore_ascii_case("to")
            && tok.parse::<f64>().is_ok()
            && tokens[idx + 2].parse::<f64>().is_ok()
        {
            let a: f64 = tok.parse().map_err(|_| format!("invalid numlist: {raw}"))?;
            let c: f64 = tokens[idx + 2]
                .parse()
                .map_err(|_| format!("invalid numlist: {raw}"))?;
            let step = if c >= a { 1.0 } else { -1.0 };
            expand_range(a, step, c, raw, &mut out)?;
            idx += 3;
            continue;
        }
        // Stata's compact range, e.g. 0.5(0.1)1.5 or 10(10)50 or 1(-0.2)0.1.
        if let Some(open) = tok.find('(') {
            if let Some(close) = tok.rfind(')') {
                if close > open + 1 && tok[..open].trim().parse::<f64>().is_ok() {
                    let start: f64 = tok[..open]
                        .trim()
                        .parse()
                        .map_err(|_| format!("invalid numlist: {raw}"))?;
                    let step: f64 = tok[open + 1..close]
                        .trim()
                        .parse()
                        .map_err(|_| format!("invalid numlist: {raw}"))?;
                    let end: f64 = tok[close + 1..]
                        .trim()
                        .parse()
                        .map_err(|_| format!("invalid numlist: {raw}"))?;
                    expand_range(start, step, end, raw, &mut out)?;
                    idx += 1;
                    continue;
                }
            }
        }
        // Stata's slash range shorthand, e.g. 1/5 or 5/1.
        if let Some(slash) = tok.find('/') {
            let lhs = tok[..slash].trim();
            let rhs = tok[slash + 1..].trim();
            if let (Ok(a), Ok(b)) = (lhs.parse::<f64>(), rhs.parse::<f64>()) {
                let step = if b >= a { 1.0 } else { -1.0 };
                expand_range(a, step, b, raw, &mut out)?;
                idx += 1;
                continue;
            }
        }
        let v: f64 = tok
            .parse()
            .map_err(|_| format!("invalid numlist: {raw} (token {tok})"))?;
        out.push(v);
        idx += 1;
    }
    if out.is_empty() {
        return Err(format!("invalid numlist: {raw}"));
    }
    Ok(out)
}

pub fn strip_outer_parens(s: &str) -> &str {
    let t = s.trim();
    if t.starts_with('(') && t.ends_with(')') {
        let mut depth = 0i32;
        let mut ok = true;
        for (i, ch) in t.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 && i != t.len() - 1 {
                        ok = false;
                        break;
                    }
                }
                _ => {}
            }
        }
        if ok && depth == 0 {
            return t[1..t.len() - 1].trim();
        }
    }
    t
}

/// Expand a set of list-valued parameters into scenarios.
pub fn expand_combos(
    dims: &[(String, Vec<f64>)],
    parallel: bool,
    base: &HashMap<String, f64>,
) -> Vec<HashMap<String, f64>> {
    let dims: Vec<&(String, Vec<f64>)> = dims.iter().filter(|(_, v)| !v.is_empty()).collect();
    if dims.is_empty() {
        return vec![base.clone()];
    }
    if parallel {
        let n = dims.iter().map(|(_, v)| v.len()).max().unwrap_or(1);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let mut m = base.clone();
            for (k, v) in &dims {
                let idx = i.min(v.len() - 1);
                m.insert(k.clone(), v[idx]);
            }
            out.push(m);
        }
        return out;
    }
    let mut combos = vec![base.clone()];
    for (k, v) in dims {
        let mut next = Vec::with_capacity(combos.len() * v.len());
        for c in &combos {
            for &val in v {
                let mut m = c.clone();
                m.insert(k.clone(), val);
                next.push(m);
            }
        }
        combos = next;
    }
    combos
}

/// Match an option name against a canonical name with an explicit minimum
/// abbreviation length.
pub fn opt_matches(input: &str, canonical: &str, min_len: usize) -> bool {
    if input == canonical {
        return true;
    }
    if input.is_empty() {
        return false;
    }
    let min_l = min_len.max(1).min(canonical.len());
    input.len() >= min_l && canonical.starts_with(input)
}

/// Look up an option using `(canonical, min_len)` specs. Exact matches across
/// all options and specs always take precedence over prefix abbreviations.
pub fn find_opt_spec<'a>(opts: &'a [Opt], specs: &[(&str, usize)]) -> Option<&'a Opt> {
    if let Some(o) = opts.iter().find(|o| specs.iter().any(|(n, _)| o.name == *n)) {
        return Some(o);
    }
    opts.iter()
        .find(|o| specs.iter().any(|(n, m)| opt_matches(&o.name, n, *m)))
}

/// Extract a named, balanced option from parsed options. Exact matches across
/// all options and names always take precedence over prefix abbreviations.
pub fn find_opt<'a>(opts: &'a [Opt], names: &[&str]) -> Option<&'a Opt> {
    if let Some(o) = opts.iter().find(|o| names.iter().any(|n| o.name == *n)) {
        return Some(o);
    }
    opts.iter()
        .find(|o| names.iter().any(|n| prefix_match(&o.name, n)))
}

/// Stata allows unambiguous abbreviation. Require at least 3 chars unless exact
/// or the canonical name itself is short.
pub fn prefix_match(input: &str, canonical: &str) -> bool {
    let min_len = canonical.len().clamp(1, 3);
    opt_matches(input, canonical, min_len)
}

/// Split option inner text into positional words, respecting parens and quotes.
pub fn split_words_balanced(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    let mut in_quote = false;
    let mut qc = '"';
    for ch in s.chars() {
        if in_quote {
            cur.push(ch);
            if ch == qc {
                in_quote = false;
            }
            continue;
        }
        match ch {
            '"' | '\'' => {
                in_quote = true;
                qc = ch;
                cur.push(ch);
            }
            '(' => {
                depth += 1;
                cur.push(ch);
            }
            ')' => {
                if depth > 0 {
                    depth -= 1;
                }
                cur.push(ch);
            }
            c if c.is_whitespace() && depth == 0 => {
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

pub fn strip_quotes(s: &str) -> String {
    let t = s.trim();
    let b = t.as_bytes();
    if b.len() >= 2
        && ((b[0] == b'"' && b[b.len() - 1] == b'"')
            || (b[0] == b'\'' && b[b.len() - 1] == b'\''))
    {
        t[1..t.len() - 1].to_string()
    } else {
        t.to_string()
    }
}

pub fn parse_key_value_pairs(s: &str) -> Vec<(String, String)> {
    // Parse Stata style `a "b" c "d"` or `a b c d`.
    let words = split_words_balanced(s);
    let mut out = Vec::new();
    let mut i = 0;
    while i < words.len() {
        let k = words[i].to_ascii_lowercase();
        if i + 1 < words.len() {
            out.push((k, strip_quotes(&words[i + 1])));
            i += 2;
        } else {
            out.push((k, String::new()));
            i += 1;
        }
    }
    out
}
