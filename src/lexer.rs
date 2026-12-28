//! Unified Stata source lexer and logical statement splitter.
//!
//! Handles:
//! - `*` full-line comments (including `* comment ///` continuations)
//! - `//` end-of-line comments (preserving `http://` / `https://` and strings)
//! - `/* ... */` multi-line block comments (preserving strings)
//! - `///` line continuations
//! - Double-quoted strings `"..."` and nested compound double quotes `` `"..."' ``
//! - `#delimit ;` and `#delimit cr` statement delimiters

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Delimiter {
    Cr,
    Semicolon,
}

/// Preprocess Stata do-file source into logical statements (comments stripped,
/// continuations joined, `#delimit ;` / `#delimit cr` honored).
pub fn prepare_lines(text: &str) -> Vec<String> {
    let mut statements = Vec::new();
    let mut current = String::new();
    let mut block_comment_depth = 0usize;
    let mut star_comment_continuation = false;
    let mut delimiter = Delimiter::Cr;
    let mut in_mata = false;

    for raw_line in text.lines() {
        let raw_line = raw_line.strip_suffix('\r').unwrap_or(raw_line);
        let trimmed_raw = raw_line.trim();

        // Check for #delimit directive when not inside a block comment.
        if block_comment_depth == 0 && !star_comment_continuation {
            if let Some(new_delim) = parse_delimit_directive(trimmed_raw) {
                let pending = current.trim().to_string();
                if !pending.is_empty() {
                    statements.push(pending);
                }
                current.clear();
                delimiter = new_delim;
                continue;
            }
        }

        let (cleaned, continuation) = clean_physical_line(raw_line, &mut block_comment_depth);
        if star_comment_continuation {
            star_comment_continuation = continuation;
            current.clear();
            continue;
        }
        if !in_mata
            && delimiter == Delimiter::Cr
            && current.trim().is_empty()
            && cleaned.trim_start().starts_with('*')
        {
            if !continuation {
                statements.push(cleaned.trim_start().to_string());
            }
            current.clear();
            star_comment_continuation = continuation;
            continue;
        }

        let trimmed = cleaned.trim_end();
        match delimiter {
            Delimiter::Cr => {
                if current.is_empty() {
                    current.push_str(trimmed);
                } else {
                    current.push_str(trimmed.trim_start());
                }
                if continuation || block_comment_depth > 0 {
                    if !current.is_empty() && !current.ends_with(' ') {
                        current.push(' ');
                    }
                    continue;
                }
                let line = current.trim().to_string();
                if !line.is_empty() {
                    if !in_mata && (line.eq_ignore_ascii_case("mata:") || line.eq_ignore_ascii_case("mata")) {
                        in_mata = true;
                    } else if in_mata && line.eq_ignore_ascii_case("end") {
                        in_mata = false;
                    }
                    statements.push(line);
                }
                current.clear();
            }
            Delimiter::Semicolon => {
                let piece = trimmed.trim_start();
                if !piece.is_empty() {
                    if !current.is_empty() && !current.ends_with(' ') {
                        current.push(' ');
                    }
                    current.push_str(piece);
                }
                // Split completed semicolon-terminated statements outside quotes.
                let (completed, remainder) = split_semicolon_statements(&current);
                for stmt in completed {
                    let s = stmt.trim().to_string();
                    if !s.is_empty() && (in_mata || !s.starts_with('*')) {
                        statements.push(s);
                    }
                }
                current = remainder;
            }
        }
    }

    if !star_comment_continuation {
        let line = current.trim().to_string();
        if !line.is_empty() && (in_mata || !line.starts_with('*')) {
            statements.push(line);
        }
    }
    statements
}

fn parse_delimit_directive(trimmed: &str) -> Option<Delimiter> {
    if !trimmed.starts_with('#') {
        return None;
    }
    let after_hash = &trimmed[1..];
    let cmd_end = after_hash
        .find(|c: char| c.is_whitespace() || c == ';')
        .unwrap_or(after_hash.len());
    let cmd = &after_hash[..cmd_end];
    if cmd.is_empty()
        || !matches!(
            cmd.to_ascii_lowercase().as_str(),
            "d" | "de" | "del" | "deli" | "delim" | "delimi" | "delimit"
        )
    {
        return None;
    }
    let rest = &after_hash[cmd_end..];
    let arg = rest.split_whitespace().next()?;
    if arg == ";" {
        Some(Delimiter::Semicolon)
    } else if arg.eq_ignore_ascii_case("cr") {
        Some(Delimiter::Cr)
    } else {
        None
    }
}

fn line_starts_with_shell_cmd(cleaned_prefix: &str) -> bool {
    let trimmed = cleaned_prefix.trim_start();
    if trimmed.starts_with('!') {
        return true;
    }
    for w in trimmed.split_whitespace() {
        let low = w.trim_end_matches(':').to_ascii_lowercase();
        if matches!(
            low.as_str(),
            "qui"
                | "quie"
                | "quiet"
                | "quietl"
                | "quietly"
                | "cap"
                | "capt"
                | "captu"
                | "captur"
                | "capture"
                | "noi"
                | "nois"
                | "noisi"
                | "noisil"
                | "noisily"
        ) {
            continue;
        }
        return low == "shell";
    }
    false
}

fn line_starts_with_file_or_shell_cmd(cleaned_prefix: &str) -> bool {
    if line_starts_with_shell_cmd(cleaned_prefix) {
        return true;
    }
    let trimmed = cleaned_prefix.trim_start();
    for w in trimmed.split_whitespace() {
        let low = w.trim_end_matches(':').to_ascii_lowercase();
        if matches!(
            low.as_str(),
            "qui"
                | "quie"
                | "quiet"
                | "quietl"
                | "quietly"
                | "cap"
                | "capt"
                | "captu"
                | "captur"
                | "capture"
                | "noi"
                | "nois"
                | "noisi"
                | "noisil"
                | "noisily"
        ) {
            continue;
        }
        return matches!(
            low.as_str(),
            "dir"
                | "ls"
                | "zipfile"
                | "copy"
                | "erase"
                | "rm"
                | "type"
                | "ty"
                | "typ"
                | "cat"
                | "cd"
                | "mkdir"
                | "rmdir"
                | "hexdump"
                | "checksum"
                | "changeeol"
                | "filefilter"
        );
    }
    false
}

fn clean_physical_line(line: &str, block_comment_depth: &mut usize) -> (String, bool) {
    let chars: Vec<char> = line.chars().collect();
    let mut output = String::with_capacity(line.len());
    let mut in_string = false;
    let mut compound_depth = 0usize;
    let mut index = 0usize;

    while index < chars.len() {
        let ch = chars[index];
        if *block_comment_depth > 0 {
            if ch == '/' && chars.get(index + 1) == Some(&'*') {
                *block_comment_depth += 1;
                index += 2;
            } else if ch == '*' && chars.get(index + 1) == Some(&'/') {
                *block_comment_depth -= 1;
                index += 2;
            } else {
                index += 1;
            }
            continue;
        }
        if compound_depth > 0 {
            if ch == '`' && chars.get(index + 1) == Some(&'"') {
                compound_depth += 1;
                output.push('`');
                output.push('"');
                index += 2;
                continue;
            }
            if ch == '"' && chars.get(index + 1) == Some(&'\'') {
                compound_depth -= 1;
                output.push('"');
                output.push('\'');
                index += 2;
                continue;
            }
            output.push(ch);
            index += 1;
            continue;
        }
        if in_string {
            output.push(ch);
            if ch == '"' {
                if chars.get(index + 1) == Some(&'"') {
                    output.push('"');
                    index += 2;
                    continue;
                }
                in_string = false;
            }
            index += 1;
            continue;
        }
        if ch == '`' && chars.get(index + 1) == Some(&'"') {
            compound_depth = 1;
            output.push('`');
            output.push('"');
            index += 2;
            continue;
        }
        if ch == '"' {
            in_string = true;
            output.push(ch);
            index += 1;
            continue;
        }
        if ch == '!' && compound_depth == 0 && !in_string && *block_comment_depth == 0 {
            let only_prefixes = output.split_whitespace().all(|w| {
                let low = w.trim_end_matches(':').to_ascii_lowercase();
                matches!(
                    low.as_str(),
                    "qui"
                        | "quie"
                        | "quiet"
                        | "quietl"
                        | "quietly"
                        | "cap"
                        | "capt"
                        | "captu"
                        | "captur"
                        | "capture"
                        | "noi"
                        | "nois"
                        | "noisi"
                        | "noisil"
                        | "noisily"
                )
            });
            if only_prefixes {
                // In Stata, `!` passes the rest of the physical line verbatim to the OS shell.
                output.extend(chars[index..].iter());
                return (output.trim_end().to_string(), false);
            }
        }
        if (ch.is_whitespace() || output.ends_with(char::is_whitespace))
            && line_starts_with_shell_cmd(&output)
            && chars[index..].iter().any(|c| !c.is_whitespace())
        {
            // `shell <cmd>` passes the remainder of the physical line verbatim to the OS shell.
            output.extend(chars[index..].iter());
            return (output.trim_end().to_string(), false);
        }
        if ch == '/' && chars.get(index + 1) == Some(&'*') {
            let preceded_by_path = *block_comment_depth == 0
                && index > 0
                && !chars[index - 1].is_whitespace()
                && (chars[index - 1].is_ascii_alphanumeric()
                    || matches!(chars[index - 1], '?' | '*' | '.' | '_' | '-'));
            if preceded_by_path {
                let tok_start = chars[..index]
                    .iter()
                    .rposition(|c| c.is_whitespace() || matches!(c, '(' | ',' | '=' | ';'))
                    .map(|p| p + 1)
                    .unwrap_or(0);
                let has_qmark = chars[tok_start..index].contains(&'?');
                let has_ext_after = chars.get(index + 2) == Some(&'.')
                    && chars.get(index + 3).is_some_and(|c| c.is_ascii_alphabetic());
                let is_file_cmd = line_starts_with_file_or_shell_cmd(&output);
                let has_close_on_line = chars[index + 2..].windows(2).any(|w| w == ['*', '/']);
                if is_file_cmd || (!has_close_on_line && (has_qmark || has_ext_after)) {
                    output.push(ch);
                    index += 1;
                    continue;
                }
            }
            *block_comment_depth += 1;
            index += 2;
            continue;
        }
        if ch == '/' && chars.get(index + 1) == Some(&'/') {
            let triple = chars.get(index + 2) == Some(&'/')
                && chars[index + 3..].iter().all(|c| c.is_whitespace());
            if triple {
                return (output.trim_end().to_string(), true);
            }
            // Also handle `/// comment text` continuation (Stata treats any `///` as line continuation).
            if chars.get(index + 2) == Some(&'/')
                && (index == 0 || chars[index - 1].is_whitespace())
            {
                return (output.trim_end().to_string(), true);
            }
            let previous_is_colon = index > 0 && chars[index - 1] == ':';
            if previous_is_colon {
                output.push('/');
                output.push('/');
                index += 2;
                continue;
            }
            break;
        }
        output.push(ch);
        index += 1;
    }

    (output, false)
}

fn split_semicolon_statements(buffer: &str) -> (Vec<String>, String) {
    let chars: Vec<char> = buffer.chars().collect();
    let mut completed = Vec::new();
    let mut current = String::new();
    let mut in_string = false;
    let mut compound_depth = 0usize;
    let mut i = 0usize;

    while i < chars.len() {
        let ch = chars[i];
        if compound_depth > 0 {
            if ch == '`' && chars.get(i + 1) == Some(&'"') {
                compound_depth += 1;
                current.push('`');
                current.push('"');
                i += 2;
                continue;
            }
            if ch == '"' && chars.get(i + 1) == Some(&'\'') {
                compound_depth -= 1;
                current.push('"');
                current.push('\'');
                i += 2;
                continue;
            }
            current.push(ch);
            i += 1;
            continue;
        }
        if in_string {
            current.push(ch);
            if ch == '"' {
                in_string = false;
            }
            i += 1;
            continue;
        }
        if ch == '`' && chars.get(i + 1) == Some(&'"') {
            compound_depth = 1;
            current.push('`');
            current.push('"');
            i += 2;
            continue;
        }
        if ch == '"' {
            in_string = true;
            current.push(ch);
            i += 1;
            continue;
        }
        if ch == ';' {
            completed.push(std::mem::take(&mut current));
            i += 1;
            continue;
        }
        current.push(ch);
        i += 1;
    }
    (completed, current)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn handles_delim_abbrev_and_star_comments_in_semicolon_mode() {
        let script = "\
#delim ;
*
 multi-line star comment
 *;
local a = 1;
* single line comment;
local b = 2;
#delimit cr
display `a'
";
        let stmts = prepare_lines(script);
        assert_eq!(stmts, vec!["local a = 1", "local b = 2", "display `a'"]);
    }

    #[test]
    fn handles_delimit_semicolon_and_cr() {
        let src = r#"
#delimit ;
gen x =
    1 + 2;
gen y = "a;b;c";
#delimit cr
gen z = 3
"#;
        let lines = prepare_lines(src);
        assert_eq!(lines, vec!["gen x = 1 + 2", "gen y = \"a;b;c\"", "gen z = 3"]);
    }

    #[test]
    fn preserves_compound_double_quotes_with_comments_and_semicolons() {
        let src = r#"
#delimit ;
local msg `"say "hello; // not comment /* nope */""';
#delimit cr
"#;
        let lines = prepare_lines(src);
        assert_eq!(
            lines,
            vec![r#"local msg `"say "hello; // not comment /* nope */""'"#]
        );
    }

    #[test]
    fn handles_triple_slash_continuation_with_trailing_comment() {
        let src = "gen x = 1 /// add one\n  + 2\n";
        let lines = prepare_lines(src);
        assert_eq!(lines, vec!["gen x = 1 + 2"]);
    }
}
