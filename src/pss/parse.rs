//! Parsing helpers for `power` and `ciwidth` commands.

use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Opt {
    pub name: String,
    pub inner: Option<String>,
    pub raw: String,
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
        let mut parsed = parse_one_opt(&tok);
        if parsed.is_none() {
            // Stata allows commas separating suboptions inside parentheses only;
            // if a stray comma split remains in token, ignore empty fragments.
            let low = tok.to_ascii_lowercase();
            parsed = Some(Opt {
                name: low,
                inner: None,
                raw: tok,
            });
        }
        out.push(parsed.unwrap());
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

fn parse_one_opt(tok: &str) -> Option<Opt> {
    let lower = tok.to_ascii_lowercase();
    if let Some(open) = tok.find('(') {
        if tok.ends_with(')') {
            let name = tok[..open].trim().to_ascii_lowercase();
            let inner = tok[open + 1..tok.len() - 1].to_string();
            if !name.is_empty() {
                return Some(Opt {
                    name,
                    inner: Some(inner),
                    raw: tok.to_string(),
                });
            }
        }
    }
    if let Some(eq) = tok.find('=') {
        let name = tok[..eq].trim().to_ascii_lowercase();
        let rhs = tok[eq + 1..].trim().to_string();
        if !name.is_empty() {
            return Some(Opt {
                name,
                inner: Some(rhs),
                raw: tok.to_string(),
            });
        }
    }
    Some(Opt {
        name: lower,
        inner: None,
        raw: tok.to_string(),
    })
}

/// Parse a Stata numlist into a vector of f64 values.
pub fn parse_numlist(raw: &str) -> Result<Vec<f64>, String> {
    let s = raw.trim();
    let s = strip_outer_parens(s);
    let mut out = Vec::new();
    let mut tokens: Vec<String> = Vec::new();
    let mut cur = String::new();
    for ch in s.chars() {
        if ch.is_whitespace() {
            if !cur.is_empty() {
                tokens.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(ch);
        }
    }
    if !cur.is_empty() {
        tokens.push(cur);
    }
    for tok in tokens {
        let tok = tok.trim();
        if tok.is_empty() {
            continue;
        }
        // Stata's compact range, e.g. 0.5(0.1)1.5 or 10(10)50.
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
                    if step == 0.0 || !step.is_finite() || !(start.is_finite() && end.is_finite()) {
                        return Err(format!("invalid numlist: {raw}"));
                    }
                    let n = ((end - start) / step).floor() as i64 + 1;
                    if n <= 0 || n > 1_000_000 {
                        return Err(format!("invalid numlist: {raw}"));
                    }
                    for i in 0..n {
                        out.push(start + i as f64 * step);
                    }
                    continue;
                }
            }
        }
        let v: f64 = tok
            .parse()
            .map_err(|_| format!("invalid numlist: {raw} (token {tok})"))?;
        out.push(v);
    }
    if out.is_empty() {
        return Err(format!("invalid numlist: {raw}"));
    }
    Ok(out)
}

pub fn strip_outer_parens(s: &str) -> &str {
    let t = s.trim();
    if t.starts_with('(') && t.ends_with(')') {
        // Ensure these parens match each other.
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

pub fn opt_numlist(opt: &Opt) -> Result<Vec<f64>, String> {
    let inner = opt
        .inner
        .as_deref()
        .ok_or_else(|| format!("{}() requires an argument", opt.name))?;
    parse_numlist(inner)
}

pub fn opt_scalar(opt: &Opt) -> Result<f64, String> {
    let vals = opt_numlist(opt)?;
    Ok(*vals.last().unwrap_or(&f64::NAN))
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

/// Extract a named, balanced suboption like `x(...)` from option text.
pub fn find_opt<'a>(opts: &'a [Opt], names: &[&str]) -> Option<&'a Opt> {
    opts.iter().find(|o| names.iter().any(|n| prefix_match(&o.name, n)))
}

/// Stata allows unambiguous abbreviation. Require at least 3 chars unless exact
/// or the canonical name itself is short.
pub fn prefix_match(input: &str, canonical: &str) -> bool {
    if input == canonical {
        return true;
    }
    if input.is_empty() {
        return false;
    }
    let min_len = canonical.len().min(3).max(1);
    input.len() >= min_len && canonical.starts_with(input)
}

pub fn parse_bool_opt(opt: &Opt) -> bool {
    opt.inner
        .as_deref()
        .map(|s| {
            let l = s.trim().to_ascii_lowercase();
            l == "1" || l == "on" || l == "yes" || l == "true"
        })
        .unwrap_or(true)
}

/// Split comma-separated text at top-level.
pub fn split_top_commas(s: &str) -> Vec<String> {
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
            ',' if depth == 0 => {
                out.push(std::mem::take(&mut cur));
            }
            _ => cur.push(ch),
        }
    }
    out.push(cur);
    out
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
    if b.len() >= 2 && ((b[0] == b'"' && b[b.len() - 1] == b'"') || (b[0] == b'\'' && b[b.len() - 1] == b'\'')) {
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
