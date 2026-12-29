//! Minimal implementation of Stata's `._tab` table object used by community ado-files
//! (`.name = ._tab.new, col(#)`, `.name.width`, `.numfmt`, `.titles`, `.row`, `.sep`).
//!
//! Layout model (validated against real Stata output for csdid2's wild-bootstrap table):
//!   * every column has a fixed `width`; `|` before a width draws a vertical bar to the left;
//!   * a numeric cell is `pad` spaces followed by the number in `numfmt` (right-aligned in
//!     the format width), then right-filled with blanks up to the column width;
//!   * a string/title cell is formatted with `strfmt`/`titlefmt` (default `%{width-pad}s`),
//!     then right-filled to the column width (longer text just overflows);
//!   * `.titles` prints the title row followed by a middle separator.

use super::*;
use crate::output::println;

#[derive(Debug, Clone)]
pub(super) struct TabObj {
    widths: Vec<usize>,
    bar_before: Vec<bool>,
    pad: Vec<usize>,
    numfmt: Vec<String>,
    titlefmt: Vec<Option<String>>,
    strfmt: Vec<Option<String>>,
}

impl TabObj {
    fn new(cols: usize) -> Self {
        Self {
            widths: vec![10; cols],
            bar_before: vec![false; cols],
            pad: vec![0; cols],
            numfmt: vec!["%9.0g".to_string(); cols],
            titlefmt: vec![None; cols],
            strfmt: vec![None; cols],
        }
    }

    fn separator(&self, kind: char) -> String {
        let mut s = String::new();
        for (i, w) in self.widths.iter().enumerate() {
            if self.bar_before[i] {
                s.push(if kind == '-' { '-' } else { '+' });
            }
            s.push_str(&"-".repeat(*w));
        }
        s
    }

    fn assemble(&self, cells: &[String]) -> String {
        let mut line = String::new();
        let mut overflow = 0usize;
        for (i, w) in self.widths.iter().enumerate() {
            if self.bar_before[i] {
                line.push('|');
            }
            let cell = cells.get(i).cloned().unwrap_or_default();
            if overflow > 0 && cell.trim().is_empty() {
                overflow = overflow.saturating_sub(*w);
                continue;
            }
            overflow = 0;
            let len = cell.chars().count();
            line.push_str(&cell);
            if len < *w {
                line.push_str(&" ".repeat(w - len));
            } else {
                overflow = len - *w;
            }
        }
        line
    }

    fn default_str_width(&self, i: usize) -> usize {
        let default_pad = if i == 0 { 1 } else { self.pad[i] };
        self.widths[i].saturating_sub(default_pad)
    }
}

/// Apply a `%[-]w[.d]s` string format.
fn format_str(fmt: &str, s: &str) -> String {
    let body = fmt.trim().trim_start_matches('%');
    let left = body.starts_with('-');
    let digits: String = body.trim_start_matches('-').chars().take_while(|c| c.is_ascii_digit()).collect();
    let w: usize = digits.parse().unwrap_or(0);
    if left {
        format!("{s:<w$}")
    } else {
        format!("{s:>w$}")
    }
}

/// Apply a numeric Stata format (`%9.0g`, `%7.2f`, `%-10.3f`, ...).
fn format_number(fmt: &str, x: f64) -> String {
    let body = fmt.trim().trim_start_matches('%');
    let left = body.starts_with('-');
    let body = body.trim_start_matches('-');
    let conv = body.chars().last().unwrap_or('g');
    let spec = &body[..body.len().saturating_sub(1)];
    let (w_str, d_str) = spec.split_once('.').unwrap_or((spec, ""));
    let w: usize = w_str.parse().unwrap_or(0);
    let d: usize = d_str.parse().unwrap_or(0);
    let text = if !x.is_finite() || x >= 8.98e307 {
        ".".to_string()
    } else {
        match conv {
            'f' => format!("{x:.d$}"),
            'e' => format!("{x:.d$e}"),
            _ => {
                if d == 0 {
                    super::coef_table::fmt_g(x, w.max(1))
                } else {
                    let s = format!("{x:.d$}");
                    if s.contains('.') {
                        s.trim_end_matches('0').trim_end_matches('.').to_string()
                    } else {
                        s
                    }
                }
            }
        }
    };
    if left {
        format!("{text:<w$}")
    } else {
        format!("{text:>w$}")
    }
}

fn split_args(s: &str) -> Vec<String> {
    split_quoted_tokens(s)
}

impl Interpreter {
    /// Handle a Stata dot-command line (`.obj = ._tab.new, ...` or `.obj.method args`).
    pub(super) fn exec_dot_command(&mut self, line: &str, quiet: bool) -> Result<(), String> {
        let body = line.trim_start_matches('.');
        // construction: name = ._tab.new, col(6) lmargin(0)  or  name = {}
        if let Some(eq) = body.find('=').filter(|&eq| {
            let lhs = body[..eq].trim();
            !lhs.is_empty() && !lhs.contains(char::is_whitespace) && !lhs.contains('.')
        }) {
            let name = body[..eq].trim().to_string();
            let rhs = body[eq + 1..].trim();
            if rhs == "{}" {
                self.class_arrays.insert(name, Vec::new());
                return Ok(());
            }
            if let Some(rest) = rhs.strip_prefix("._tab.new") {
                let (_, opts) = split_comma(rest);
                let mut cols = 0usize;
                for opt in split_option_tokens(opts) {
                    if let Some(inner) = parse_paren_option(&opt, &["col"]) {
                        cols = inner.trim().parse().map_err(|_| rc_err(198, "invalid col()"))?;
                    }
                }
                if cols == 0 {
                    return Err(rc_err(198, "._tab.new requires col(#)"));
                }
                self.tab_objects.insert(name, TabObj::new(cols));
                return Ok(());
            }
            return Err(rc_err(199, format!("dot command is not implemented: .{body}")));
        }
        // method call: name.method[, options] [args]
        let (head, rest) = split_word(body);
        let Some(dot) = head.rfind('.') else {
            return Err(rc_err(199, format!("dot command is not implemented: .{body}")));
        };
        let name = head[..dot].to_string();
        let method = head[dot + 1..].trim_end_matches(',').to_ascii_lowercase();
        if method == "arrpush" {
            let trimmed = rest.trim();
            let item = if trimmed.len() >= 4
                && trimmed.starts_with("`\"")
                && trimmed.ends_with("\"'")
            {
                trimmed[2..trimmed.len() - 2].to_string()
            } else {
                trimmed.to_string()
            };
            self.class_arrays.entry(name).or_default().push(item);
            return Ok(());
        }
        if method == "arrpop" {
            if let Some(v) = self.class_arrays.get_mut(&name) {
                v.pop();
            }
            return Ok(());
        }
        if method == "arrdropall" {
            if let Some(v) = self.class_arrays.get_mut(&name) {
                v.clear();
            }
            return Ok(());
        }
        let rest_full = if head.ends_with(',') { format!(",{rest}") } else { rest.to_string() };
        let mut obj = self
            .tab_objects
            .get(&name)
            .cloned()
            .ok_or_else(|| rc_err(111, format!("object {name} not found")))?;
        let ncols = obj.widths.len();
        match method.as_str() {
            "width" => {
                let mut col = 0usize;
                for tok in split_args(&rest_full) {
                    let (bar, t) = match tok.strip_prefix('|') {
                        Some(r) => (true, r.to_string()),
                        None => (false, tok.clone()),
                    };
                    if t.is_empty() {
                        // a lone `|` applies to the next token
                        obj.bar_before[col.min(ncols - 1)] = true;
                        continue;
                    }
                    if col >= ncols {
                        break;
                    }
                    if bar {
                        obj.bar_before[col] = true;
                    }
                    if t != "." {
                        obj.widths[col] = t.parse().map_err(|_| rc_err(198, "invalid width"))?;
                    }
                    col += 1;
                }
            }
            "pad" | "numfmt" | "titlefmt" | "strfmt" => {
                for (col, tok) in split_args(&rest_full).into_iter().enumerate().take(ncols) {
                    if tok == "." {
                        continue;
                    }
                    match method.as_str() {
                        "pad" => obj.pad[col] = tok.parse().map_err(|_| rc_err(198, "invalid pad"))?,
                        "numfmt" => obj.numfmt[col] = tok,
                        "titlefmt" => obj.titlefmt[col] = Some(tok),
                        _ => obj.strfmt[col] = Some(tok),
                    }
                }
            }
            "strcolor" | "numcolor" | "titlecolor" | "sepcolor" | "lmargin" | "rmargin" => {}
            "sep" => {
                let (_, opts) = split_comma(&rest_full);
                let kind = opts.trim().to_ascii_lowercase();
                if !(quiet || self.options.quiet) {
                    match kind.as_str() {
                        "top" | "bottom" => println!("{}", obj.separator('-')),
                        _ => println!("{}", obj.separator('+')),
                    }
                }
            }
            "titles" | "row" => {
                let args = split_args(&rest_full);
                let mut cells: Vec<String> = Vec::new();
                for (i, tok) in args.iter().enumerate().take(ncols) {
                    if method == "titles" {
                        let fmt = obj
                            .titlefmt[i]
                            .clone()
                            .unwrap_or_else(|| format!("%{}s", obj.default_str_width(i)));
                        cells.push(format_str(&fmt, tok));
                    } else {
                        // numeric when it parses as a number or names a scalar
                        let env = self.scalar_env();
                        let as_num = evaluate(tok, &env).ok().and_then(|c| match c {
                            Cell::Number(x) => Some(x),
                            Cell::Missing | Cell::ExtendedMissing(_) => Some(f64::NAN),
                            Cell::String(_) => None,
                        });
                        match as_num {
                            Some(x) if tok.parse::<f64>().is_ok() || !tok.chars().next().is_some_and(char::is_alphabetic) || self.scalars.contains_key(tok.as_str()) => {
                                cells.push(format!("{}{}", " ".repeat(obj.pad[i]), format_number(&obj.numfmt[i], x)));
                            }
                            _ => {
                                let fmt = obj
                                    .strfmt[i]
                                    .clone()
                                    .unwrap_or_else(|| format!("%{}s", obj.default_str_width(i)));
                                cells.push(format_str(&fmt, tok));
                            }
                        }
                    }
                }
                if !(quiet || self.options.quiet) {
                    println!("{}", obj.assemble(&cells));
                }
            }
            other => return Err(rc_err(199, format!("._tab method .{other} is not implemented"))),
        }
        self.tab_objects.insert(name, obj);
        Ok(())
    }
}
