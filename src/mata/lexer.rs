//! Mata lexer: newline-sensitive tokens, compound double quotes, colon operators,
//! missing-value literals and `..`/`::` ranges.

use super::value::{ext_missing, MISSING};

#[derive(Debug, Clone, PartialEq)]
pub enum Tok {
    Num(f64),
    Imag(f64),
    Str(String),
    Ident(String),
    /// Operators and punctuation.
    Op(&'static str),
    Newline,
    Semi,
    Eof,
}

pub struct Lexed {
    pub toks: Vec<Tok>,
    /// 1-based source line of each token (for error messages).
    pub lines: Vec<usize>,
}

const OPS: &[&str] = &[
    ":==", ":!=", ":~=", ":<=", ":>=", "[|", "|]", ":<", ":>", ":&", ":|", ":*", ":/", ":+",
    ":-", ":^", "::", "..", "==", "!=", "~=", "<=", ">=", "++", "--", "->", "&&", "||", "(", ")",
    "[", "]", "{", "}", ",", "\\", "=", "<", ">", "+", "-", "*", "/", "^", "&", "|", "!", "~",
    "'", "?", ":", "#", "@",
];

pub fn lex(src: &str) -> Result<Lexed, String> {
    let ch: Vec<char> = src.chars().collect();
    let n = ch.len();
    let mut toks: Vec<Tok> = Vec::new();
    let mut lines: Vec<usize> = Vec::new();
    let mut i = 0usize;
    let mut line = 1usize;
    let mut depth: i32 = 0; // () and [] nesting: newlines are insignificant inside
    macro_rules! push {
        ($t:expr) => {{
            toks.push($t);
            lines.push(line);
        }};
    }
    while i < n {
        let c = ch[i];
        // whitespace
        if c == '\n' {
            if depth <= 0 && !matches!(toks.last(), Some(Tok::Newline) | None) {
                push!(Tok::Newline);
            }
            line += 1;
            i += 1;
            continue;
        }
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        // comments
        if c == '/' && i + 1 < n && ch[i + 1] == '/' {
            while i < n && ch[i] != '\n' {
                i += 1;
            }
            continue;
        }
        if c == '/' && i + 1 < n && ch[i + 1] == '*' {
            i += 2;
            while i + 1 < n && !(ch[i] == '*' && ch[i + 1] == '/') {
                if ch[i] == '\n' {
                    line += 1;
                }
                i += 1;
            }
            i = (i + 2).min(n);
            continue;
        }
        // compound double quotes `"..."'
        if c == '`' && i + 1 < n && ch[i + 1] == '"' {
            let mut j = i + 2;
            let mut nest = 1;
            let mut s = String::new();
            while j < n {
                if ch[j] == '`' && j + 1 < n && ch[j + 1] == '"' {
                    nest += 1;
                    s.push_str("`\"");
                    j += 2;
                    continue;
                }
                if ch[j] == '"' && j + 1 < n && ch[j + 1] == '\'' {
                    nest -= 1;
                    if nest == 0 {
                        break;
                    }
                    s.push_str("\"'");
                    j += 2;
                    continue;
                }
                if ch[j] == '\n' {
                    line += 1;
                }
                s.push(ch[j]);
                j += 1;
            }
            if nest != 0 {
                return Err("Mata: unterminated compound double quote".to_string());
            }
            push!(Tok::Str(s));
            i = j + 2;
            continue;
        }
        // plain string (no escapes in Mata)
        if c == '"' {
            let mut j = i + 1;
            let mut s = String::new();
            while j < n && ch[j] != '"' {
                if ch[j] == '\n' {
                    return Err("Mata: unterminated string".to_string());
                }
                s.push(ch[j]);
                j += 1;
            }
            if j >= n {
                return Err("Mata: unterminated string".to_string());
            }
            push!(Tok::Str(s));
            i = j + 1;
            continue;
        }
        // numbers (including Stata `%21x` hex floats like `1.205966f2b4f12X+005`)
        if c.is_ascii_digit() || (c == '.' && i + 1 < n && ch[i + 1].is_ascii_digit()) {
            if let Some((val, next_i)) = try_lex_stata_hex_float(&ch, i) {
                i = next_i;
                if i < n && ch[i] == 'i' && !(i + 1 < n && (ch[i + 1].is_alphanumeric() || ch[i + 1] == '_')) {
                    i += 1;
                    push!(Tok::Imag(val));
                } else {
                    push!(Tok::Num(val));
                }
                continue;
            }
            let start = i;
            while i < n && ch[i].is_ascii_digit() {
                i += 1;
            }
            if i < n && ch[i] == '.' && !(i + 1 < n && ch[i + 1] == '.') {
                // fractional part only if a digit follows, or a lone trailing dot not
                // starting a member/missing token
                if i + 1 < n && ch[i + 1].is_ascii_digit() {
                    i += 1;
                    while i < n && ch[i].is_ascii_digit() {
                        i += 1;
                    }
                }
            }
            if i < n && (ch[i] == 'e' || ch[i] == 'E') {
                let mut j = i + 1;
                if j < n && (ch[j] == '+' || ch[j] == '-') {
                    j += 1;
                }
                if j < n && ch[j].is_ascii_digit() {
                    while j < n && ch[j].is_ascii_digit() {
                        j += 1;
                    }
                    i = j;
                }
            }
            let text: String = ch[start..i].iter().collect();
            let v: f64 = text
                .parse()
                .map_err(|_| format!("Mata: invalid number {text}"))?;
            // Imaginary literal: `1i`, `2.5i`, `1e-3i`
            if i < n && ch[i] == 'i' && !(i + 1 < n && (ch[i + 1].is_alphanumeric() || ch[i + 1] == '_')) {
                i += 1;
                push!(Tok::Imag(v));
            } else {
                push!(Tok::Num(v));
            }
            continue;
        }
        // identifiers
        if c.is_alphabetic() || c == '_' {
            let start = i;
            while i < n && (ch[i].is_alphanumeric() || ch[i] == '_') {
                i += 1;
            }
            let s: String = ch[start..i].iter().collect();
            push!(Tok::Ident(s));
            continue;
        }
        // '.' : member access, range, or missing literal
        if c == '.' {
            if i + 1 < n && ch[i + 1] == '.' {
                push!(Tok::Op(".."));
                i += 2;
                continue;
            }
            let prev_is_value = match toks.last() {
                Some(Tok::Ident(s)) => !matches!(s.as_str(), "return" | "else"),
                Some(Tok::Op(")")) | Some(Tok::Op("]")) | Some(Tok::Op("|]")) => true,
                _ => false,
            };
            let mut next_non_ws = i + 1;
            while next_non_ws < n && matches!(ch[next_non_ws], ' ' | '\t') {
                next_non_ws += 1;
            }
            if prev_is_value
                && next_non_ws < n
                && (ch[next_non_ws].is_alphabetic() || ch[next_non_ws] == '_')
            {
                push!(Tok::Op("."));
                i += 1;
                continue;
            }
            // extended missing .a-.z (not followed by identifier characters)
            if i + 1 < n
                && ch[i + 1].is_ascii_lowercase()
                && !(i + 2 < n && (ch[i + 2].is_alphanumeric() || ch[i + 2] == '_'))
            {
                let code = (ch[i + 1] as u8 - b'a') + 1;
                push!(Tok::Num(ext_missing(code)));
                i += 2;
                continue;
            }
            push!(Tok::Num(MISSING));
            i += 1;
            continue;
        }
        // operators (longest match)
        let mut matched = false;
        for op in OPS {
            let oc: Vec<char> = op.chars().collect();
            if i + oc.len() <= n && ch[i..i + oc.len()] == oc[..] {
                // `[|` only when the bracket is genuinely a range subscript opener
                match *op {
                    "(" | "[" | "[|" => depth += 1,
                    ")" | "]" | "|]" => depth -= 1,
                    _ => {}
                }
                push!(Tok::Op(op));
                i += oc.len();
                matched = true;
                break;
            }
        }
        if matched {
            continue;
        }
        if c == ';' {
            push!(Tok::Semi);
            i += 1;
            continue;
        }
        return Err(format!("Mata: invalid character '{c}' on line {line}"));
    }
    push!(Tok::Newline);
    push!(Tok::Eof);
    Ok(Lexed { toks, lines })
}

/// Parses a Stata `%21x` hexadecimal floating-point literal such as
/// `1.205966f2b4f12X+005` or `0x1.8X-001` (base-16 mantissa * 2^(signed hex exponent)).
fn try_lex_stata_hex_float(ch: &[char], start: usize) -> Option<(f64, usize)> {
    let n = ch.len();
    let mut i = start;
    // Optional 0x / 0X prefix
    if i + 1 < n && ch[i] == '0' && (ch[i + 1] == 'x' || ch[i + 1] == 'X') {
        i += 2;
    }
    let int_start = i;
    while i < n && ch[i].is_ascii_hexdigit() {
        i += 1;
    }
    let int_end = i;
    let mut frac_start = i;
    let mut frac_end = i;
    if i < n && ch[i] == '.' && !(i + 1 < n && ch[i + 1] == '.') {
        i += 1;
        frac_start = i;
        while i < n && ch[i].is_ascii_hexdigit() {
            i += 1;
        }
        frac_end = i;
    }
    if int_start == int_end && frac_start == frac_end {
        return None;
    }
    // Must have `X+` / `X-` / `x+` / `x-` followed by hex digits
    if i + 2 >= n || (ch[i] != 'X' && ch[i] != 'x') {
        return None;
    }
    i += 1;
    let exp_sign: i32 = if ch[i] == '+' {
        i += 1;
        1
    } else if ch[i] == '-' {
        i += 1;
        -1
    } else {
        return None;
    };
    let exp_start = i;
    while i < n && ch[i].is_ascii_hexdigit() {
        i += 1;
    }
    if i == exp_start {
        return None;
    }
    // Don't match if immediately followed by identifier chars (other than imaginary `i`)
    if i < n && (ch[i].is_alphanumeric() || ch[i] == '_') && ch[i] != 'i' {
        return None;
    }
    let mut mant = 0.0_f64;
    for &d in &ch[int_start..int_end] {
        mant = mant * 16.0 + d.to_digit(16)? as f64;
    }
    let mut scale = 1.0 / 16.0;
    for &d in &ch[frac_start..frac_end] {
        mant += d.to_digit(16)? as f64 * scale;
        scale /= 16.0;
    }
    let exp_str: String = ch[exp_start..i].iter().collect();
    let exp_mag = i32::from_str_radix(&exp_str, 16).ok()?;
    let val = mant * (2.0_f64).powi(exp_sign * exp_mag);
    Some((val, i))
}
