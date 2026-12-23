//! Focused Mata matrix/vector interpreter with Stata bridge (`st_data`, `st_matrix`,
//! `st_numscalar`, `st_local`) for `mata:` blocks and one-liners.

use std::collections::HashMap;

use crate::dataset::{Cell, Dataset};
use crate::matrix::StataMatrix;
use crate::regression::invert_matrix;

#[derive(Debug, Clone)]
pub enum MataVal {
    Mat {
        rows: usize,
        cols: usize,
        data: Vec<f64>,
    },
    Str(String),
}

impl MataVal {
    pub fn scalar(v: f64) -> Self {
        Self::Mat {
            rows: 1,
            cols: 1,
            data: vec![v],
        }
    }

    pub fn as_scalar(&self) -> Result<f64, String> {
        match self {
            Self::Mat { data, .. } if data.len() == 1 => Ok(data[0]),
            _ => Err("Mata: expected scalar value".to_string()),
        }
    }

    pub fn as_str(&self) -> Result<&str, String> {
        match self {
            Self::Str(s) => Ok(s.as_str()),
            _ => Err("Mata: expected string value".to_string()),
        }
    }

    pub fn as_mat(&self) -> Result<(usize, usize, &[f64]), String> {
        match self {
            Self::Mat { rows, cols, data } => Ok((*rows, *cols, data.as_slice())),
            _ => Err("Mata: expected numeric matrix".to_string()),
        }
    }
}

pub struct MataContext<'a> {
    pub vars: &'a mut HashMap<String, MataVal>,
    pub dataset: Option<&'a Dataset>,
    pub matrices: &'a mut HashMap<String, StataMatrix>,
    pub e_matrices: &'a HashMap<String, StataMatrix>,
    pub r_matrices: &'a HashMap<String, StataMatrix>,
    pub scalars: &'a mut HashMap<String, Cell>,
    pub locals: &'a mut HashMap<String, String>,
    pub quiet: bool,
}

pub fn exec_mata_lines(lines: &[String], ctx: &mut MataContext<'_>) -> Result<(), String> {
    let mut skip_fn_depth: usize = 0;
    let mut awaiting_fn_brace = false;
    for raw in lines {
        let line = strip_mata_comment(raw).trim();
        if line.is_empty() {
            continue;
        }
        let lower = line.to_ascii_lowercase();
        if lower.starts_with("mata ") {
            continue;
        }
        if skip_fn_depth > 0 || awaiting_fn_brace {
            for ch in line.chars() {
                if ch == '{' {
                    awaiting_fn_brace = false;
                    skip_fn_depth += 1;
                } else if ch == '}' {
                    skip_fn_depth = skip_fn_depth.saturating_sub(1);
                }
            }
            continue;
        }
        if (lower.starts_with("void ")
            || lower.starts_with("real ")
            || lower.starts_with("string ")
            || lower.starts_with("transmorphic ")
            || lower.starts_with("numeric ")
            || lower.starts_with("pointer"))
            && line.contains('(')
        {
            let opens = line.chars().filter(|&c| c == '{').count();
            let closes = line.chars().filter(|&c| c == '}').count();
            if opens > closes {
                skip_fn_depth = opens - closes;
            } else if opens == 0 {
                awaiting_fn_brace = true;
            }
            continue;
        }
        // Split top-level semicolons on a single line
        for stmt in split_top_level(line, ';') {
            let s = stmt.trim();
            if !s.is_empty() {
                exec_mata_stmt(s, ctx)?;
            }
        }
    }
    Ok(())
}

fn strip_mata_comment(line: &str) -> &str {
    let bytes = line.as_bytes();
    let mut in_quote = false;
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            in_quote = !in_quote;
        } else if !in_quote && bytes[i] == b'/' && bytes.get(i + 1) == Some(&b'/') {
            return &line[..i];
        }
        i += 1;
    }
    line
}

fn split_top_level(s: &str, sep: char) -> Vec<String> {
    let mut parts = Vec::new();
    let mut cur = String::new();
    let mut pdepth = 0usize;
    let mut bdepth = 0usize;
    let mut in_quote = false;
    for ch in s.chars() {
        if ch == '"' {
            in_quote = !in_quote;
            cur.push(ch);
        } else if !in_quote {
            match ch {
                '(' => {
                    pdepth += 1;
                    cur.push(ch);
                }
                ')' => {
                    pdepth = pdepth.saturating_sub(1);
                    cur.push(ch);
                }
                '[' => {
                    bdepth += 1;
                    cur.push(ch);
                }
                ']' => {
                    bdepth = bdepth.saturating_sub(1);
                    cur.push(ch);
                }
                c if c == sep && pdepth == 0 && bdepth == 0 => {
                    parts.push(cur);
                    cur = String::new();
                }
                _ => cur.push(ch),
            }
        } else {
            cur.push(ch);
        }
    }
    parts.push(cur);
    parts
}

fn find_assignment_eq(s: &str) -> Option<usize> {
    let chars: Vec<char> = s.chars().collect();
    let mut pdepth = 0usize;
    let mut bdepth = 0usize;
    let mut in_quote = false;
    for i in 0..chars.len() {
        let ch = chars[i];
        if ch == '"' {
            in_quote = !in_quote;
        } else if !in_quote {
            match ch {
                '(' => pdepth += 1,
                ')' => pdepth = pdepth.saturating_sub(1),
                '[' => bdepth += 1,
                ']' => bdepth = bdepth.saturating_sub(1),
                '=' if pdepth == 0 && bdepth == 0 => {
                    let prev = i.checked_sub(1).map(|p| chars[p]);
                    let next = chars.get(i + 1).copied();
                    if !matches!(prev, Some('=' | '!' | '<' | '>')) && next != Some('=') {
                        // Return byte index
                        let byte_idx: usize = chars[..i].iter().map(|c| c.len_utf8()).sum();
                        return Some(byte_idx);
                    }
                }
                _ => {}
            }
        }
    }
    None
}

fn exec_mata_stmt(stmt: &str, ctx: &mut MataContext<'_>) -> Result<(), String> {
    let trimmed = stmt.trim();
    let lower = trimmed.to_ascii_lowercase();
    if lower == "mata clear" {
        ctx.vars.clear();
        return Ok(());
    }
    if lower.starts_with("mata ")
        || lower.starts_with("version ")
        || lower.starts_with("void ")
        || lower.starts_with("real ")
        || lower.starts_with("string ")
        || lower.starts_with("transmorphic ")
        || lower.starts_with("pragma ")
        || trimmed == "{"
        || trimmed == "}"
    {
        return Ok(());
    }
    if let Some(eq_pos) = find_assignment_eq(trimmed) {
        let lhs = trimmed[..eq_pos].trim();
        let rhs = trimmed[eq_pos + 1..].trim();
        let val = eval_mata_expr(rhs, ctx)?;
        // Support matrix element assignment `A[r, c] = val`
        if let Some(br) = lhs.find('[') {
            if lhs.ends_with(']') {
                let vname = lhs[..br].trim();
                let idx_str = &lhs[br + 1..lhs.len() - 1];
                let idx_parts = split_top_level(idx_str, ',');
                if idx_parts.len() == 2 {
                    let r = eval_mata_expr(idx_parts[0].trim(), ctx)?.as_scalar()?.round() as usize;
                    let c = eval_mata_expr(idx_parts[1].trim(), ctx)?.as_scalar()?.round() as usize;
                    let v = val.as_scalar()?;
                    if let Some(MataVal::Mat { rows, cols, data }) = ctx.vars.get_mut(vname) {
                        if r >= 1 && r <= *rows && c >= 1 && c <= *cols {
                            data[(r - 1) * *cols + (c - 1)] = v;
                            return Ok(());
                        }
                        return Err(format!("Mata: index [{r},{c}] out of bounds for {vname}"));
                    }
                }
            }
        }
        ctx.vars.insert(lhs.to_string(), val);
        return Ok(());
    }
    // Expression statement (e.g. `st_matrix("B", A)` or bare variable to print)
    let val = eval_mata_expr(trimmed, ctx)?;
    if !ctx.quiet && !trimmed.starts_with("st_") {
        print_mata_val(&val);
    }
    Ok(())
}

fn print_mata_val(val: &MataVal) {
    match val {
        MataVal::Str(s) => println!("  {s}"),
        MataVal::Mat { rows, cols, data } => {
            for r in 0..*rows {
                for c in 0..*cols {
                    print!("  {:>10.6}", data[r * *cols + c]);
                }
                println!();
            }
        }
    }
}

#[derive(Debug, Clone)]
enum MTok {
    Num(f64),
    Str(String),
    Ident(String),
    Dot,
    LParen,
    RParen,
    LBracket,
    RBracket,
    Comma,
    Backslash,
    Quote, // transpose '
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    ColonPlus,
    ColonMinus,
    ColonStar,
    ColonSlash,
    ColonCaret,
}

fn tokenize_mata(s: &str) -> Result<Vec<MTok>, String> {
    let chars: Vec<char> = s.chars().collect();
    let mut toks = Vec::new();
    let mut i = 0;
    while i < chars.len() {
        let ch = chars[i];
        if ch.is_whitespace() {
            i += 1;
            continue;
        }
        if ch == '"' {
            i += 1;
            let start = i;
            while i < chars.len() && chars[i] != '"' {
                i += 1;
            }
            toks.push(MTok::Str(chars[start..i].iter().collect()));
            if i < chars.len() {
                i += 1;
            }
            continue;
        }
        if ch.is_ascii_digit() || (ch == '.' && chars.get(i + 1).is_some_and(|c| c.is_ascii_digit()))
        {
            let start = i;
            while i < chars.len()
                && (chars[i].is_ascii_digit()
                    || chars[i] == '.'
                    || chars[i] == 'e'
                    || chars[i] == 'E'
                    || ((chars[i] == '+' || chars[i] == '-')
                        && i > start
                        && (chars[i - 1] == 'e' || chars[i - 1] == 'E')))
            {
                i += 1;
            }
            let num_str: String = chars[start..i].iter().collect();
            let v: f64 = num_str
                .parse()
                .map_err(|_| format!("Mata: invalid number '{num_str}'"))?;
            toks.push(MTok::Num(v));
            continue;
        }
        if ch.is_ascii_alphabetic() || ch == '_' {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_alphanumeric() || chars[i] == '_') {
                i += 1;
            }
            toks.push(MTok::Ident(chars[start..i].iter().collect()));
            continue;
        }
        if ch == ':' {
            match chars.get(i + 1) {
                Some('+') => {
                    toks.push(MTok::ColonPlus);
                    i += 2;
                    continue;
                }
                Some('-') => {
                    toks.push(MTok::ColonMinus);
                    i += 2;
                    continue;
                }
                Some('*') => {
                    toks.push(MTok::ColonStar);
                    i += 2;
                    continue;
                }
                Some('/') => {
                    toks.push(MTok::ColonSlash);
                    i += 2;
                    continue;
                }
                Some('^') => {
                    toks.push(MTok::ColonCaret);
                    i += 2;
                    continue;
                }
                _ => {}
            }
        }
        match ch {
            '.' => toks.push(MTok::Dot),
            '(' => toks.push(MTok::LParen),
            ')' => toks.push(MTok::RParen),
            '[' => toks.push(MTok::LBracket),
            ']' => toks.push(MTok::RBracket),
            ',' => toks.push(MTok::Comma),
            '\\' => toks.push(MTok::Backslash),
            '\'' => toks.push(MTok::Quote),
            '+' => toks.push(MTok::Plus),
            '-' => toks.push(MTok::Minus),
            '*' => toks.push(MTok::Star),
            '/' => toks.push(MTok::Slash),
            '^' => toks.push(MTok::Caret),
            other => return Err(format!("Mata: unexpected character '{other}'")),
        }
        i += 1;
    }
    Ok(toks)
}

fn eval_mata_expr(expr: &str, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    let toks = tokenize_mata(expr)?;
    let mut pos = 0;
    let val = parse_vcat(&toks, &mut pos, ctx)?;
    Ok(val)
}

// Lowest precedence: vertical concat `\`
fn parse_vcat(toks: &[MTok], pos: &mut usize, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    let mut acc = parse_hcat(toks, pos, ctx)?;
    while matches!(toks.get(*pos), Some(MTok::Backslash)) {
        *pos += 1;
        let rhs = parse_hcat(toks, pos, ctx)?;
        acc = mat_vcat(&acc, &rhs)?;
    }
    Ok(acc)
}

// Next: horizontal concat `,`
fn parse_hcat(toks: &[MTok], pos: &mut usize, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    let mut acc = parse_add(toks, pos, ctx)?;
    while matches!(toks.get(*pos), Some(MTok::Comma)) {
        *pos += 1;
        let rhs = parse_add(toks, pos, ctx)?;
        acc = mat_hcat(&acc, &rhs)?;
    }
    Ok(acc)
}

fn parse_add(toks: &[MTok], pos: &mut usize, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    let mut acc = parse_mul(toks, pos, ctx)?;
    loop {
        let op = match toks.get(*pos) {
            Some(MTok::Plus | MTok::ColonPlus) => '+',
            Some(MTok::Minus | MTok::ColonMinus) => '-',
            _ => break,
        };
        *pos += 1;
        let rhs = parse_mul(toks, pos, ctx)?;
        acc = mat_elem_op(&acc, &rhs, op)?;
    }
    Ok(acc)
}

fn parse_mul(toks: &[MTok], pos: &mut usize, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    let mut acc = parse_pow(toks, pos, ctx)?;
    loop {
        match toks.get(*pos) {
            Some(MTok::Star) => {
                *pos += 1;
                let rhs = parse_pow(toks, pos, ctx)?;
                acc = mat_mul(&acc, &rhs)?;
            }
            Some(MTok::Slash) => {
                *pos += 1;
                let rhs = parse_pow(toks, pos, ctx)?;
                acc = mat_elem_op(&acc, &rhs, '/')?;
            }
            Some(MTok::ColonStar) => {
                *pos += 1;
                let rhs = parse_pow(toks, pos, ctx)?;
                acc = mat_elem_op(&acc, &rhs, '*')?;
            }
            Some(MTok::ColonSlash) => {
                *pos += 1;
                let rhs = parse_pow(toks, pos, ctx)?;
                acc = mat_elem_op(&acc, &rhs, '/')?;
            }
            _ => break,
        }
    }
    Ok(acc)
}

fn parse_pow(toks: &[MTok], pos: &mut usize, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    let mut acc = parse_unary(toks, pos, ctx)?;
    while matches!(toks.get(*pos), Some(MTok::Caret | MTok::ColonCaret)) {
        *pos += 1;
        let rhs = parse_unary(toks, pos, ctx)?;
        acc = mat_elem_op(&acc, &rhs, '^')?;
    }
    Ok(acc)
}

fn parse_unary(toks: &[MTok], pos: &mut usize, ctx: &mut MataContext<'_>) -> Result<MataVal, String> {
    if matches!(toks.get(*pos), Some(MTok::Minus)) {
        *pos += 1;
        let v = parse_unary(toks, pos, ctx)?;
        let (r, c, d) = v.as_mat()?;
        return Ok(MataVal::Mat {
            rows: r,
            cols: c,
            data: d.iter().map(|&x| -x).collect(),
        });
    }
    if matches!(toks.get(*pos), Some(MTok::Plus)) {
        *pos += 1;
        return parse_unary(toks, pos, ctx);
    }
    parse_postfix(toks, pos, ctx)
}

fn parse_postfix(
    toks: &[MTok],
    pos: &mut usize,
    ctx: &mut MataContext<'_>,
) -> Result<MataVal, String> {
    let mut val = parse_primary(toks, pos, ctx)?;
    loop {
        match toks.get(*pos) {
            Some(MTok::Quote) => {
                *pos += 1;
                val = mat_transpose(&val)?;
            }
            Some(MTok::LBracket) => {
                *pos += 1;
                let r_idx = if matches!(toks.get(*pos), Some(MTok::Dot)) {
                    *pos += 1;
                    None
                } else {
                    Some(parse_add(toks, pos, ctx)?.as_scalar()?.round() as usize)
                };
                if !matches!(toks.get(*pos), Some(MTok::Comma)) {
                    return Err("Mata: expected ',' in matrix index".to_string());
                }
                *pos += 1;
                let c_idx = if matches!(toks.get(*pos), Some(MTok::Dot)) {
                    *pos += 1;
                    None
                } else {
                    Some(parse_add(toks, pos, ctx)?.as_scalar()?.round() as usize)
                };
                if !matches!(toks.get(*pos), Some(MTok::RBracket)) {
                    return Err("Mata: expected ']' after matrix index".to_string());
                }
                *pos += 1;
                val = mat_slice(&val, r_idx, c_idx)?;
            }
            _ => break,
        }
    }
    Ok(val)
}

fn parse_primary(
    toks: &[MTok],
    pos: &mut usize,
    ctx: &mut MataContext<'_>,
) -> Result<MataVal, String> {
    let Some(tok) = toks.get(*pos).cloned() else {
        return Err("Mata: unexpected end of expression".to_string());
    };
    match tok {
        MTok::Num(v) => {
            *pos += 1;
            Ok(MataVal::scalar(v))
        }
        MTok::Dot => {
            *pos += 1;
            Ok(MataVal::scalar(f64::NAN))
        }
        MTok::Str(s) => {
            *pos += 1;
            Ok(MataVal::Str(s))
        }
        MTok::LParen => {
            *pos += 1;
            let v = parse_vcat(toks, pos, ctx)?;
            if !matches!(toks.get(*pos), Some(MTok::RParen)) {
                return Err("Mata: expected ')'".to_string());
            }
            *pos += 1;
            Ok(v)
        }
        MTok::Ident(name) => {
            *pos += 1;
            if matches!(toks.get(*pos), Some(MTok::LParen)) {
                *pos += 1;
                let mut args = Vec::new();
                if !matches!(toks.get(*pos), Some(MTok::RParen)) {
                    loop {
                        args.push(parse_add(toks, pos, ctx)?);
                        if matches!(toks.get(*pos), Some(MTok::Comma)) {
                            *pos += 1;
                        } else {
                            break;
                        }
                    }
                }
                if !matches!(toks.get(*pos), Some(MTok::RParen)) {
                    return Err(format!("Mata: expected ')' after {name}(...)"));
                }
                *pos += 1;
                return eval_mata_call(&name, &args, ctx);
            }
            ctx.vars
                .get(&name)
                .cloned()
                .ok_or_else(|| format!("Mata: undefined identifier '{name}'"))
        }
        other => Err(format!("Mata: unexpected token {other:?}")),
    }
}

fn eval_mata_call(
    name: &str,
    args: &[MataVal],
    ctx: &mut MataContext<'_>,
) -> Result<MataVal, String> {
    match name {
        "J" => {
            if args.len() != 3 {
                return Err("Mata J(r, c, val) requires 3 arguments".to_string());
            }
            let r = args[0].as_scalar()?.round().max(0.0) as usize;
            let c = args[1].as_scalar()?.round().max(0.0) as usize;
            let v = args[2].as_scalar()?;
            Ok(MataVal::Mat {
                rows: r,
                cols: c,
                data: vec![v; r * c],
            })
        }
        "I" => {
            if args.len() != 1 {
                return Err("Mata I(n) requires 1 argument".to_string());
            }
            let n = args[0].as_scalar()?.round().max(0.0) as usize;
            let mut data = vec![0.0; n * n];
            for i in 0..n {
                data[i * n + i] = 1.0;
            }
            Ok(MataVal::Mat {
                rows: n,
                cols: n,
                data,
            })
        }
        "rows" => {
            let (r, _, _) = args.first().ok_or("rows() requires 1 arg")?.as_mat()?;
            Ok(MataVal::scalar(r as f64))
        }
        "cols" => {
            let (_, c, _) = args.first().ok_or("cols() requires 1 arg")?.as_mat()?;
            Ok(MataVal::scalar(c as f64))
        }
        "sum" => {
            let (_, _, d) = args.first().ok_or("sum() requires 1 arg")?.as_mat()?;
            Ok(MataVal::scalar(d.iter().filter(|v| v.is_finite()).sum()))
        }
        "colsum" => {
            let (r, c, d) = args.first().ok_or("colsum() requires 1 arg")?.as_mat()?;
            let mut out = vec![0.0; c];
            for i in 0..r {
                for j in 0..c {
                    let v = d[i * c + j];
                    if v.is_finite() {
                        out[j] += v;
                    }
                }
            }
            Ok(MataVal::Mat {
                rows: 1,
                cols: c,
                data: out,
            })
        }
        "rowsum" => {
            let (r, c, d) = args.first().ok_or("rowsum() requires 1 arg")?.as_mat()?;
            let mut out = vec![0.0; r];
            for i in 0..r {
                for j in 0..c {
                    let v = d[i * c + j];
                    if v.is_finite() {
                        out[i] += v;
                    }
                }
            }
            Ok(MataVal::Mat {
                rows: r,
                cols: 1,
                data: out,
            })
        }
        "mean" => {
            let (r, c, d) = args.first().ok_or("mean() requires 1 arg")?.as_mat()?;
            let mut out = vec![0.0; c];
            for j in 0..c {
                let mut s = 0.0;
                let mut cnt = 0usize;
                for i in 0..r {
                    let v = d[i * c + j];
                    if v.is_finite() {
                        s += v;
                        cnt += 1;
                    }
                }
                out[j] = if cnt > 0 { s / (cnt as f64) } else { f64::NAN };
            }
            Ok(MataVal::Mat {
                rows: 1,
                cols: c,
                data: out,
            })
        }
        "cross" => {
            if args.len() != 2 {
                return Err("Mata cross(X, Z) requires 2 arguments".to_string());
            }
            let xt = mat_transpose(&args[0])?;
            mat_mul(&xt, &args[1])
        }
        "invsym" | "luinv" | "cholinv" => {
            let (r, c, d) = args.first().ok_or("invsym() requires 1 arg")?.as_mat()?;
            if r != c {
                return Err("Mata invsym() requires a square matrix".to_string());
            }
            let sq: Vec<Vec<f64>> = (0..r)
                .map(|i| d[i * c..(i + 1) * c].to_vec())
                .collect();
            let inv = invert_matrix(&sq)?;
            let flat: Vec<f64> = inv.into_iter().flatten().collect();
            Ok(MataVal::Mat {
                rows: r,
                cols: c,
                data: flat,
            })
        }
        "diagonal" => {
            let (r, c, d) = args.first().ok_or("diagonal() requires 1 arg")?.as_mat()?;
            let m = r.min(c);
            let out: Vec<f64> = (0..m).map(|i| d[i * c + i]).collect();
            Ok(MataVal::Mat {
                rows: m,
                cols: 1,
                data: out,
            })
        }
        "diag" => {
            let (r, c, d) = args.first().ok_or("diag() requires 1 arg")?.as_mat()?;
            let n = if r == 1 || c == 1 { d.len() } else { r.min(c) };
            let mut out = vec![0.0; n * n];
            for i in 0..n {
                out[i * n + i] = if r == 1 || c == 1 { d[i] } else { d[i * c + i] };
            }
            Ok(MataVal::Mat {
                rows: n,
                cols: n,
                data: out,
            })
        }
        "trace" => {
            let (r, c, d) = args.first().ok_or("trace() requires 1 arg")?.as_mat()?;
            let m = r.min(c);
            let tr: f64 = (0..m).map(|i| d[i * c + i]).sum();
            Ok(MataVal::scalar(tr))
        }
        "sqrt" | "exp" | "ln" | "log" | "abs" => {
            let (r, c, d) = args.first().ok_or("math fn requires 1 arg")?.as_mat()?;
            let out: Vec<f64> = d
                .iter()
                .map(|&v| match name {
                    "sqrt" => v.sqrt(),
                    "exp" => v.exp(),
                    "ln" | "log" => v.ln(),
                    "abs" => v.abs(),
                    _ => v,
                })
                .collect();
            Ok(MataVal::Mat {
                rows: r,
                cols: c,
                data: out,
            })
        }
        "st_data" => {
            if args.len() < 2 {
                return Err("Mata st_data(., \"varlist\") requires at least 2 arguments".to_string());
            }
            let ds = ctx
                .dataset
                .ok_or_else(|| "Mata st_data(): no dataset in memory".to_string())?;
            let varlist_str = args[1].as_str()?;
            let var_names: Vec<&str> = varlist_str.split_whitespace().collect();
            let cols: Vec<usize> = var_names
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let n_rows = ds.row_count();
            let n_cols = cols.len();
            let mut data = Vec::with_capacity(n_rows * n_cols);
            for row in &ds.rows {
                for &col in &cols {
                    data.push(row[col].as_number().unwrap_or(f64::NAN));
                }
            }
            Ok(MataVal::Mat {
                rows: n_rows,
                cols: n_cols,
                data,
            })
        }
        "st_matrix" => {
            if args.is_empty() {
                return Err("Mata st_matrix() requires at least 1 argument".to_string());
            }
            let mname = args[0].as_str()?;
            if args.len() == 1 {
                // Read Stata matrix (supports e(b), e(V), r(b), r(V), or named matrix)
                let mat = if let Some(inner) = mname.strip_prefix("e(").and_then(|s| s.strip_suffix(')')) {
                    ctx.e_matrices.get(inner)
                } else if let Some(inner) = mname.strip_prefix("r(").and_then(|s| s.strip_suffix(')')) {
                    ctx.r_matrices.get(inner)
                } else {
                    ctx.matrices.get(mname)
                }
                .ok_or_else(|| format!("Mata st_matrix(): matrix '{mname}' not found"))?;
                Ok(MataVal::Mat {
                    rows: mat.rows,
                    cols: mat.cols,
                    data: mat.data.clone(),
                })
            } else {
                let (r, c, d) = args[1].as_mat()?;
                let row_names = (1..=r).map(|i| format!("r{i}")).collect();
                let col_names = (1..=c).map(|j| format!("c{j}")).collect();
                ctx.matrices.insert(
                    mname.to_string(),
                    StataMatrix {
                        rows: r,
                        cols: c,
                        data: d.to_vec(),
                        row_names,
                        row_eqs: vec![String::new(); r],
                        col_names,
                        col_eqs: vec![String::new(); c],
                    },
                );
                Ok(MataVal::scalar(0.0))
            }
        }
        "st_numscalar" => {
            if args.is_empty() {
                return Err("Mata st_numscalar() requires at least 1 argument".to_string());
            }
            let sname = args[0].as_str()?;
            if args.len() == 1 {
                let v = ctx
                    .scalars
                    .get(sname)
                    .and_then(Cell::as_number)
                    .unwrap_or(f64::NAN);
                Ok(MataVal::scalar(v))
            } else {
                let v = args[1].as_scalar()?;
                ctx.scalars.insert(sname.to_string(), Cell::Number(v));
                Ok(MataVal::scalar(v))
            }
        }
        "st_local" => {
            if args.is_empty() {
                return Err("Mata st_local() requires at least 1 argument".to_string());
            }
            let lname = args[0].as_str()?;
            if args.len() == 1 {
                Ok(MataVal::Str(
                    ctx.locals.get(lname).cloned().unwrap_or_default(),
                ))
            } else {
                let s = match &args[1] {
                    MataVal::Str(st) => st.clone(),
                    MataVal::Mat { data, .. } if data.len() == 1 => format!("{}", data[0]),
                    _ => return Err("Mata st_local(): value must be string or scalar".to_string()),
                };
                ctx.locals.insert(lname.to_string(), s.clone());
                Ok(MataVal::Str(s))
            }
        }
        other => Err(format!("Mata: function '{other}()' is not implemented")),
    }
}

fn mat_transpose(v: &MataVal) -> Result<MataVal, String> {
    let (r, c, d) = v.as_mat()?;
    let mut out = vec![0.0; r * c];
    for i in 0..r {
        for j in 0..c {
            out[j * r + i] = d[i * c + j];
        }
    }
    Ok(MataVal::Mat {
        rows: c,
        cols: r,
        data: out,
    })
}

fn mat_mul(a: &MataVal, b: &MataVal) -> Result<MataVal, String> {
    let (ra, ca, da) = a.as_mat()?;
    let (rb, cb, db) = b.as_mat()?;
    if ra == 1 && ca == 1 {
        let s = da[0];
        return Ok(MataVal::Mat {
            rows: rb,
            cols: cb,
            data: db.iter().map(|&x| s * x).collect(),
        });
    }
    if rb == 1 && cb == 1 {
        let s = db[0];
        return Ok(MataVal::Mat {
            rows: ra,
            cols: ca,
            data: da.iter().map(|&x| x * s).collect(),
        });
    }
    if ca != rb {
        return Err(format!("Mata: conformability error ({ra}x{ca} * {rb}x{cb})"));
    }
    let mut out = vec![0.0; ra * cb];
    for i in 0..ra {
        for k in 0..ca {
            let aik = da[i * ca + k];
            for j in 0..cb {
                out[i * cb + j] += aik * db[k * cb + j];
            }
        }
    }
    Ok(MataVal::Mat {
        rows: ra,
        cols: cb,
        data: out,
    })
}

fn mat_elem_op(a: &MataVal, b: &MataVal, op: char) -> Result<MataVal, String> {
    let (ra, ca, da) = a.as_mat()?;
    let (rb, cb, db) = b.as_mat()?;
    let apply = |x: f64, y: f64| match op {
        '+' => x + y,
        '-' => x - y,
        '*' => x * y,
        '/' => x / y,
        '^' => x.powf(y),
        _ => f64::NAN,
    };
    if ra == rb && ca == cb {
        return Ok(MataVal::Mat {
            rows: ra,
            cols: ca,
            data: da.iter().zip(db).map(|(&x, &y)| apply(x, y)).collect(),
        });
    }
    if ra == 1 && ca == 1 {
        let s = da[0];
        return Ok(MataVal::Mat {
            rows: rb,
            cols: cb,
            data: db.iter().map(|&y| apply(s, y)).collect(),
        });
    }
    if rb == 1 && cb == 1 {
        let s = db[0];
        return Ok(MataVal::Mat {
            rows: ra,
            cols: ca,
            data: da.iter().map(|&x| apply(x, s)).collect(),
        });
    }
    Err(format!("Mata: elementwise conformability error ({ra}x{ca} {op} {rb}x{cb})"))
}

fn mat_hcat(a: &MataVal, b: &MataVal) -> Result<MataVal, String> {
    let (ra, ca, da) = a.as_mat()?;
    let (rb, cb, db) = b.as_mat()?;
    if ra != rb {
        return Err(format!("Mata: horizontal concat row mismatch ({ra} vs {rb})"));
    }
    let cols = ca + cb;
    let mut data = Vec::with_capacity(ra * cols);
    for i in 0..ra {
        data.extend_from_slice(&da[i * ca..(i + 1) * ca]);
        data.extend_from_slice(&db[i * cb..(i + 1) * cb]);
    }
    Ok(MataVal::Mat {
        rows: ra,
        cols,
        data,
    })
}

fn mat_vcat(a: &MataVal, b: &MataVal) -> Result<MataVal, String> {
    let (ra, ca, da) = a.as_mat()?;
    let (rb, cb, db) = b.as_mat()?;
    if ca != cb {
        return Err(format!("Mata: vertical concat col mismatch ({ca} vs {cb})"));
    }
    let mut data = Vec::with_capacity((ra + rb) * ca);
    data.extend_from_slice(da);
    data.extend_from_slice(db);
    Ok(MataVal::Mat {
        rows: ra + rb,
        cols: ca,
        data,
    })
}

fn mat_slice(v: &MataVal, r_idx: Option<usize>, c_idx: Option<usize>) -> Result<MataVal, String> {
    let (rows, cols, data) = v.as_mat()?;
    let r_range: Vec<usize> = match r_idx {
        Some(r) if r >= 1 && r <= rows => vec![r - 1],
        Some(r) => return Err(format!("Mata: row index {r} out of bounds (1..={rows})")),
        None => (0..rows).collect(),
    };
    let c_range: Vec<usize> = match c_idx {
        Some(c) if c >= 1 && c <= cols => vec![c - 1],
        Some(c) => return Err(format!("Mata: col index {c} out of bounds (1..={cols})")),
        None => (0..cols).collect(),
    };
    let mut out = Vec::with_capacity(r_range.len() * c_range.len());
    for &r in &r_range {
        for &c in &c_range {
            out.push(data[r * cols + c]);
        }
    }
    Ok(MataVal::Mat {
        rows: r_range.len(),
        cols: c_range.len(),
        data: out,
    })
}
