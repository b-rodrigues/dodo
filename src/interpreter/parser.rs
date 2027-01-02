use super::*;
use crate::output::println;


pub(crate) fn strip_windows_verbatim_str(s: &str) -> std::borrow::Cow<'_, str> {
    if let Some(rest) = s.strip_prefix(r"\\?\") {
        if rest.as_bytes().get(..4).is_some_and(|p| p.eq_ignore_ascii_case(br"UNC\")) {
            return std::borrow::Cow::Owned(format!(r"\\{}", &rest[4..]));
        }
        let bytes = rest.as_bytes();
        if bytes.len() >= 2 && bytes[0].is_ascii_alphabetic() && bytes[1] == b':' {
            return std::borrow::Cow::Borrowed(rest);
        }
    }
    std::borrow::Cow::Borrowed(s)
}

pub(crate) fn strip_windows_verbatim_prefix(path: PathBuf) -> PathBuf {
    let Some(s) = path.to_str() else {
        return path;
    };
    match strip_windows_verbatim_str(s) {
        std::borrow::Cow::Borrowed(stripped) if stripped.len() == s.len() => path,
        stripped => PathBuf::from(stripped.into_owned()),
    }
}

pub(super) fn normalize_and_canonicalize(path: &Path) -> Result<PathBuf, String> {
    use std::path::Component;
    let mut lex = PathBuf::new();
    for comp in path.components() {
        match comp {
            Component::CurDir => {}
            Component::ParentDir => {
                lex.pop();
            }
            other => lex.push(other.as_os_str()),
        }
    }
    // Canonicalize the deepest existing ancestor to defeat symlink escapes.
    let mut existing = lex.as_path();
    let mut tail: Vec<&std::ffi::OsStr> = Vec::new();
    while !existing.exists() {
        let Some(name) = existing.file_name() else {
            break;
        };
        tail.push(name);
        let Some(parent) = existing.parent() else {
            break;
        };
        existing = parent;
    }
    let mut resolved = if existing.exists() {
        existing
            .canonicalize()
            .map_err(|err| format!("{}: {err}", existing.display()))?
    } else {
        lex.clone()
    };
    for part in tail.into_iter().rev() {
        resolved.push(part);
    }
    Ok(strip_windows_verbatim_prefix(resolved))
}

fn brace_delta_mata(line: &str) -> i32 {
    let bytes = line.as_bytes();
    let mut i = 0;
    let mut depth = 0;
    let mut in_str = false;
    while i < bytes.len() {
        if !in_str && bytes[i] == b'/' && bytes.get(i + 1) == Some(&b'/') {
            break;
        }
        if bytes[i] == b'"' {
            in_str = !in_str;
            i += 1;
            continue;
        }
        if !in_str {
            if bytes[i] == b'{' {
                depth += 1;
            } else if bytes[i] == b'}' {
                depth -= 1;
            }
        }
        i += 1;
    }
    depth
}

pub(super) fn strip_if_prefix(s: &str) -> Option<&str> {
    let t = s.trim_start();
    if let Some(rest) = t.strip_prefix("if") {
        if rest.starts_with(['(', '!', '~']) {
            return Some(rest);
        }
        if rest.starts_with(|c: char| c.is_ascii_whitespace()) {
            return Some(rest.trim_start());
        }
    }
    None
}

pub(super) fn strip_forvalues_prefix(s: &str) -> Option<&str> {
    let (word, rest) = split_word(s.trim_start());
    if matches!(
        word,
        "forv" | "forva" | "forval" | "forvalu" | "forvalue" | "forvalues"
    ) && !rest.is_empty()
    {
        Some(rest.trim_start())
    } else {
        None
    }
}

pub(super) fn parse_statements(
    lines: &[String],
    index: &mut usize,
    inside_block: bool,
    depth: usize,
) -> Result<Vec<Stmt>, String> {
    parse_statements_inner(lines, index, inside_block, depth, false)
}

pub(super) type SpannedStmts = (Vec<Stmt>, std::ops::Range<usize>);

pub(super) fn parse_top_level_with_spans(
    lines: &[String],
) -> Result<Vec<SpannedStmts>, String> {
    let mut index = 0usize;
    let mut out = Vec::new();
    while index < lines.len() {
        while index < lines.len() && lines[index].trim().is_empty() {
            index += 1;
        }
        if index >= lines.len() {
            break;
        }
        let start = index;
        let stmts = parse_statements_inner(lines, &mut index, false, 0, true)?;
        if index == start {
            index += 1;
        }
        let end = index;
        if !stmts.is_empty() {
            out.push((stmts, start..end));
        }
    }
    Ok(out)
}

fn parse_statements_inner(
    lines: &[String],
    index: &mut usize,
    inside_block: bool,
    depth: usize,
    single: bool,
) -> Result<Vec<Stmt>, String> {
    if depth > MAX_NESTING_DEPTH {
        return Err(format!("if block nesting limit ({MAX_NESTING_DEPTH}) exceeded"));
    }
    let mut statements = Vec::new();
    let mut consumed_empty_block = false;
    while *index < lines.len() {
        if single && (!statements.is_empty() || consumed_empty_block) {
            return Ok(statements);
        }
        let line = lines[*index].trim().to_string();
        if line.is_empty() {
            *index += 1;
            continue;
        }
        if line == "}" {
            *index += 1;
            if inside_block {
                return Ok(statements);
            }
            let prev = lines.get((*index).saturating_sub(2)).map(String::as_str).unwrap_or("");
            return Err(format!("unexpected '}}' at statement {} (after: {prev})", *index));
        }
        if line.starts_with('}') {
            return Err(format!(
                "syntax error: Stata requires '}}' alone on a line and 'else' on the next line: {line}"
            ));
        }
        if line.starts_with("foreach ") || strip_forvalues_prefix(&line).is_some() {
            let is_forvalues = strip_forvalues_prefix(&line).is_some();
            let open = line
                .rfind('{')
                .ok_or_else(|| format!("foreach/forvalues requires '{{' on the same line: {line}"))?;
            if !line[open + 1..].trim().is_empty() {
                return Err(format!("unexpected text after '{{': {line}"));
            }
            let header = line[..open].trim().to_string();
            *index += 1;
            let body = parse_statements(lines, index, true, depth + 1)?;
            if is_forvalues {
                statements.push(Stmt::ForValues { header, body });
            } else {
                statements.push(Stmt::ForEach { header, body });
            }
            continue;
        }
        if line.eq_ignore_ascii_case("mata")
            || (line.len() >= 5
                && line.is_char_boundary(4)
                && line[..4].eq_ignore_ascii_case("mata")
                && line[4..].trim() == ":")
        {
            *index += 1;
            let mut mata_lines = Vec::new();
            while *index < lines.len() {
                let current = lines[*index].trim();
                *index += 1;
                let mut words = current.split_whitespace();
                let is_end_mata = words.next().is_some_and(|w| w.eq_ignore_ascii_case("end"))
                    && words
                        .next()
                        .is_none_or(|w| w.eq_ignore_ascii_case("mata"));
                if is_end_mata {
                    break;
                }
                if !current.is_empty() {
                    mata_lines.push(current.to_string());
                }
            }
            statements.push(Stmt::MataBlock(mata_lines));
            continue;
        }
        // Inline `[capture] [quietly|noisily] m { ... }` or `mata { ... }` compound Mata block.
        let is_mata_brace = {
            let mut stripped = line.as_str();
            loop {
                let (w, rest) = split_word(stripped);
                let wl = w.trim_end_matches(':').to_ascii_lowercase();
                if matches!(
                    wl.as_str(),
                    "cap" | "capt" | "captu" | "captur" | "capture"
                        | "qui" | "quie" | "quiet" | "quietl" | "quietly"
                        | "noi" | "nois" | "noisi" | "noisil" | "noisily"
                ) {
                    stripped = rest.trim_start();
                } else {
                    break;
                }
            }
            stripped.strip_suffix('{').is_some_and(|h| {
                matches!(h.trim().to_ascii_lowercase().as_str(), "m" | "mata")
            })
        };
        if is_mata_brace {
            *index += 1;
            let mut mata_lines = Vec::new();
            let mut bdepth: i32 = 1;
            while *index < lines.len() && bdepth > 0 {
                let current = lines[*index].trim();
                *index += 1;
                if current.is_empty() {
                    continue;
                }
                let d = brace_delta_mata(current);
                bdepth += d;
                if bdepth <= 0 {
                    // Strip the closing `}` of the `m { ... }` wrapper if anything precedes it
                    let before_close = current.rsplit_once('}').map(|(l, _)| l.trim()).unwrap_or("");
                    if !before_close.is_empty() {
                        mata_lines.push(before_close.to_string());
                    }
                    break;
                }
                mata_lines.push(current.to_string());
            }
            statements.push(Stmt::MataBlock(mata_lines));
            continue;
        }
        // Colon-less `mata <func_header> { ... }` (used inside Stata loops, terminated by `}` instead of `end`).
        if let Some(header) = line
            .get(..5)
            .filter(|h| h.eq_ignore_ascii_case("mata "))
            .map(|_| line[5..].trim())
        {
            let first_word = header.split_whitespace().next().unwrap_or("").to_ascii_lowercase();
            let is_mata_cmd = matches!(
                first_word.as_str(),
                "set" | "drop" | "clear" | "describe" | "which" | "memory" | "mlib" | "mosave" | "rename" | "save" | "use" | "matuse" | "matsave"
            );
            let next_nonempty = lines.get(*index + 1..).and_then(|rest| {
                rest.iter().find(|l| !l.trim().is_empty()).map(|l| l.trim())
            });
            let header_has_open_brace = brace_delta_mata(header) > 0;
            let next_opens_brace = header.contains('(')
                && !header.contains('{')
                && next_nonempty.is_some_and(|l| l.starts_with('{'));
            if !is_mata_cmd && (header_has_open_brace || next_opens_brace) {
                let mut mata_lines = vec![header.to_string()];
                let mut bdepth = brace_delta_mata(header);
                let mut saw_open = bdepth > 0;
                *index += 1;
                while *index < lines.len() {
                    let current = lines[*index].trim();
                    *index += 1;
                    if !current.is_empty() {
                        let d = brace_delta_mata(current);
                        if d > 0 {
                            saw_open = true;
                        }
                        bdepth += d;
                        mata_lines.push(current.to_string());
                        if saw_open && bdepth <= 0 {
                            break;
                        }
                    }
                }
                statements.push(Stmt::MataBlock(mata_lines));
                continue;
            }
        }
        let lower_line = line.to_ascii_lowercase();
        if lower_line == "input"
            || lower_line.starts_with("input ")
            || lower_line.starts_with("input,")
        {
            let header = line[5..].trim().to_string();
            *index += 1;
            let mut data_lines = Vec::new();
            while *index < lines.len() {
                let current = lines[*index].trim();
                let cur_low = current.to_ascii_lowercase();
                if cur_low == "input"
                    || cur_low.starts_with("input ")
                    || cur_low.starts_with("input,")
                {
                    break;
                }
                *index += 1;
                let mut words = current.split_whitespace();
                let is_end_mata = words.next().is_some_and(|w| w.eq_ignore_ascii_case("end"))
                    && words
                        .next()
                        .is_none_or(|w| w.eq_ignore_ascii_case("mata"));
                if is_end_mata {
                    break;
                }
                if !current.is_empty() {
                    data_lines.push(current.to_string());
                }
            }
            statements.push(Stmt::Input { header, data_lines });
            continue;
        }
        if is_program_define_line(&line) {
            let (name, rclass, eclass, sclass, sortpreserve) = parse_program_define_header(&line)?;
            *index += 1;
            let mut body_lines = Vec::new();
            let mut found_end = false;
            while *index < lines.len() {
                let current = lines[*index].trim();
                *index += 1;
                if current.eq_ignore_ascii_case("end")
                    || current
                        .get(..4)
                        .is_some_and(|h| h.eq_ignore_ascii_case("end ") || h.eq_ignore_ascii_case("end\t"))
                {
                    found_end = true;
                    break;
                }
                body_lines.push(current.to_string());
            }
            if !found_end {
                return Err(format!("program '{name}' is missing 'end'"));
            }
            let mut body_idx = 0usize;
            let body = parse_statements(&body_lines, &mut body_idx, false, depth + 1)?;
            statements.push(Stmt::ProgramDefine {
                name,
                rclass,
                eclass,
                sclass,
                sortpreserve,
                body,
            });
            continue;
        }
        if line == "{" {
            *index += 1;
            let body = parse_statements(lines, index, true, depth + 1)?;
            statements.extend(body);
            consumed_empty_block = true;
            continue;
        }
        if line.starts_with("while ") && line.ends_with('{') {
            let open = line
                .rfind('{')
                .ok_or_else(|| format!("while requires '{{' on the same line: {line}"))?;
            if !line[open + 1..].trim().is_empty() {
                return Err(format!("unexpected text after '{{': {line}"));
            }
            let condition = line[..open]
                .trim()
                .strip_prefix("while ")
                .ok_or_else(|| format!("invalid while line: {line}"))?
                .trim()
                .to_string();
            *index += 1;
            let body = parse_statements(lines, index, true, depth + 1)?;
            statements.push(Stmt::While { condition, body });
            continue;
        }
        if let Some((capture, quiet)) = parse_prefix_block_opener(&line) {
            *index += 1;
            let body = parse_statements(lines, index, true, depth + 1)?;
            statements.push(Stmt::PrefixBlock {
                capture,
                quiet,
                body,
            });
            continue;
        }
        // Handle `frame <name>: { ... }`, `frame <name> { ... }`, or `frame <name>: foreach/forvalues/if/while ... {`
        if line.ends_with('{') && line.starts_with("frame ") {
            if let Some(colon) = line.find(':') {
                let frame_name = line["frame ".len()..colon].trim().to_string();
                let after_colon = line[colon + 1..].trim();
                if !frame_name.is_empty() && !frame_name.contains(char::is_whitespace) {
                    if after_colon == "{" {
                        *index += 1;
                        let body = parse_statements(lines, index, true, depth + 1)?;
                        statements.push(Stmt::FrameBlock { frame_name, body });
                        continue;
                    }
                    let saved_idx = *index + 1;
                    let mut inner_stmt_opt = None;
                    if strip_if_prefix(after_colon).is_some() {
                        *index = saved_idx;
                        inner_stmt_opt = Some(parse_if_block(after_colon, lines, index, depth + 1)?);
                    } else if after_colon.starts_with("foreach ")
                        || strip_forvalues_prefix(after_colon).is_some()
                    {
                        let is_forvalues = strip_forvalues_prefix(after_colon).is_some();
                        let open = after_colon.rfind('{').unwrap();
                        let header = after_colon[..open].trim().to_string();
                        *index = saved_idx;
                        let body = parse_statements(lines, index, true, depth + 1)?;
                        inner_stmt_opt = Some(if is_forvalues {
                            Stmt::ForValues { header, body }
                        } else {
                            Stmt::ForEach { header, body }
                        });
                    } else if after_colon.starts_with("while ") {
                        let open = after_colon.rfind('{').unwrap();
                        let condition = after_colon[..open]
                            .trim()
                            .strip_prefix("while ")
                            .unwrap()
                            .trim()
                            .to_string();
                        *index = saved_idx;
                        let body = parse_statements(lines, index, true, depth + 1)?;
                        inner_stmt_opt = Some(Stmt::While { condition, body });
                    }
                    if let Some(inner_stmt) = inner_stmt_opt {
                        statements.push(Stmt::FrameBlock {
                            frame_name,
                            body: vec![inner_stmt],
                        });
                        continue;
                    }
                }
            } else {
                // Stata 18+ colon-less syntax: `frame <name> { ... }`
                let frame_name = line["frame ".len()..line.len() - 1].trim().to_string();
                if !frame_name.is_empty() && !frame_name.contains(char::is_whitespace) {
                    *index += 1;
                    let body = parse_statements(lines, index, true, depth + 1)?;
                    statements.push(Stmt::FrameBlock { frame_name, body });
                    continue;
                }
            }
        }
        if let Some(by_prefix) = parse_dyngen_opener(&line) {
            *index += 1;
            let mut body = Vec::new();
            let mut qualifiers = String::new();
            let mut found_close = false;
            while *index < lines.len() {
                let current = lines[*index].trim();
                *index += 1;
                if let Some(after_brace) = current.strip_prefix('}') {
                    qualifiers = after_brace.trim().to_string();
                    found_close = true;
                    break;
                }
                if !current.is_empty() {
                    body.push(Stmt::Command(current.to_string()));
                }
            }
            if !found_close {
                return Err("dyngen block is missing closing '}'".to_string());
            }
            statements.push(Stmt::DyngenBlock {
                body,
                qualifiers,
                by_prefix,
            });
            continue;
        }
        // Handle prefixed compound block openers like `quietly if ... {`, `qui foreach ... {`, `cap forvalues ... {`, `qui frame <name> {`
        if line.ends_with('{') {
            if let Some((capture, quiet, inner_line)) = strip_prefix_before_block(&line) {
                let mut tmp_lines = vec![inner_line];
                let saved_idx = *index + 1;
                // Re-parse inner opener + remaining lines
                let mut inner_stmt_opt = None;
                let il = &tmp_lines[0];
                if strip_if_prefix(il).is_some() {
                    *index = saved_idx;
                    inner_stmt_opt = Some(parse_if_block(il, lines, index, depth + 1)?);
                } else if il.starts_with("frame ") {
                    let frame_name = if let Some(colon) = il.find(':') {
                        if il[colon + 1..].trim() == "{" {
                            il["frame ".len()..colon].trim().to_string()
                        } else {
                            String::new()
                        }
                    } else {
                        il["frame ".len()..il.len() - 1].trim().to_string()
                    };
                    if !frame_name.is_empty() && !frame_name.contains(char::is_whitespace) {
                        *index = saved_idx;
                        let body = parse_statements(lines, index, true, depth + 1)?;
                        inner_stmt_opt = Some(Stmt::FrameBlock { frame_name, body });
                    }
                } else if il.starts_with("foreach ") || strip_forvalues_prefix(il).is_some() {
                    let is_forvalues = strip_forvalues_prefix(il).is_some();
                    let open = il.rfind('{').unwrap();
                    let header = il[..open].trim().to_string();
                    *index = saved_idx;
                    let body = parse_statements(lines, index, true, depth + 1)?;
                    inner_stmt_opt = Some(if is_forvalues {
                        Stmt::ForValues { header, body }
                    } else {
                        Stmt::ForEach { header, body }
                    });
                } else if il.starts_with("while ") {
                    let open = il.rfind('{').unwrap();
                    let condition = il[..open].trim().strip_prefix("while ").unwrap().trim().to_string();
                    *index = saved_idx;
                    let body = parse_statements(lines, index, true, depth + 1)?;
                    inner_stmt_opt = Some(Stmt::While { condition, body });
                } else if let Some(by_prefix) = parse_dyngen_opener(il) {
                    *index = saved_idx;
                    let mut body = Vec::new();
                    let mut qualifiers = String::new();
                    let mut found_close = false;
                    while *index < lines.len() {
                        let current = lines[*index].trim();
                        *index += 1;
                        if let Some(after_brace) = current.strip_prefix('}') {
                            qualifiers = after_brace.trim().to_string();
                            found_close = true;
                            break;
                        }
                        if !current.is_empty() {
                            body.push(Stmt::Command(current.to_string()));
                        }
                    }
                    if !found_close {
                        return Err("dyngen block is missing closing '}'".to_string());
                    }
                    inner_stmt_opt = Some(Stmt::DyngenBlock {
                        body,
                        qualifiers,
                        by_prefix,
                    });
                }
                let _ = &mut tmp_lines;
                if let Some(inner_stmt) = inner_stmt_opt {
                    statements.push(Stmt::PrefixBlock {
                        capture,
                        quiet,
                        body: vec![inner_stmt],
                    });
                    continue;
                }
            }
            // Handle macro-prefixed block openers such as `` `quiet_prefix' foreach ... { ``
            // or `` `qui' if ... { `` or `` `qui' { ``.
            if let Some((prefix_expr, inner_line)) = strip_macro_prefix_before_block(&line) {
                let saved_idx = *index + 1;
                let il = inner_line.as_str();
                let mut inner_stmt_opt = None;
                if il == "{" {
                    *index = saved_idx;
                    let body = parse_statements(lines, index, true, depth + 1)?;
                    statements.push(Stmt::MacroPrefixedBlock {
                        prefix: prefix_expr,
                        body,
                    });
                    continue;
                } else if strip_if_prefix(il).is_some() {
                    *index = saved_idx;
                    inner_stmt_opt = Some(parse_if_block(il, lines, index, depth + 1)?);
                } else if il.starts_with("foreach ") || strip_forvalues_prefix(il).is_some() {
                    let is_forvalues = strip_forvalues_prefix(il).is_some();
                    let open = il.rfind('{').unwrap();
                    let header = il[..open].trim().to_string();
                    *index = saved_idx;
                    let body = parse_statements(lines, index, true, depth + 1)?;
                    inner_stmt_opt = Some(if is_forvalues {
                        Stmt::ForValues { header, body }
                    } else {
                        Stmt::ForEach { header, body }
                    });
                } else if il.starts_with("while ") {
                    let open = il.rfind('{').unwrap();
                    let condition = il[..open]
                        .trim()
                        .strip_prefix("while ")
                        .unwrap()
                        .trim()
                        .to_string();
                    *index = saved_idx;
                    let body = parse_statements(lines, index, true, depth + 1)?;
                    inner_stmt_opt = Some(Stmt::While { condition, body });
                } else if il.starts_with("frame ") {
                    let frame_name = if let Some(colon) = il.find(':') {
                        if il[colon + 1..].trim() == "{" {
                            il["frame ".len()..colon].trim().to_string()
                        } else {
                            String::new()
                        }
                    } else {
                        il["frame ".len()..il.len() - 1].trim().to_string()
                    };
                    if !frame_name.is_empty() && !frame_name.contains(char::is_whitespace) {
                        *index = saved_idx;
                        let body = parse_statements(lines, index, true, depth + 1)?;
                        inner_stmt_opt = Some(Stmt::FrameBlock { frame_name, body });
                    }
                }
                if let Some(inner_stmt) = inner_stmt_opt {
                    statements.push(Stmt::MacroPrefixedBlock {
                        prefix: prefix_expr,
                        body: vec![inner_stmt],
                    });
                    continue;
                }
            }
        }
        if strip_if_prefix(&line).is_some() && line.ends_with('{') {
            // Handle `if <cond> foreach/forvalues/while ... {` (single-line if guarding a loop block).
            if let Some((cond, cmd)) = split_single_line_if(&line) {
                let ct = cmd.trim();
                if ct.starts_with("foreach ") || strip_forvalues_prefix(ct).is_some() {
                    let is_forvalues = strip_forvalues_prefix(ct).is_some();
                    let open = ct.rfind('{').unwrap();
                    let header = ct[..open].trim().to_string();
                    *index += 1;
                    let loop_body = parse_statements(lines, index, true, depth + 1)?;
                    let else_body = parse_else_chain(lines, index, depth + 1)?;
                    let loop_stmt = if is_forvalues {
                        Stmt::ForValues { header, body: loop_body }
                    } else {
                        Stmt::ForEach { header, body: loop_body }
                    };
                    statements.push(Stmt::If {
                        condition: cond,
                        then_body: vec![loop_stmt],
                        else_body,
                    });
                    continue;
                }
            }
            *index += 1;
            let statement = parse_if_block(&line, lines, index, depth + 1)?;
            statements.push(statement);
            continue;
        }
        if strip_if_prefix(&line).is_some() {
            if let Some((cond, cmd)) = split_single_line_if(&line) {
                *index += 1;
                let else_body = parse_else_chain(lines, index, depth + 1)?;
                let mut inner = Stmt::Command(cmd);
                let mut stack = vec![cond];
                while let Stmt::Command(ref c) = inner {
                    if strip_if_prefix(c).is_some()
                        && split_single_line_if(c).is_some()
                    {
                        let (c2, cmd2) = split_single_line_if(c).unwrap();
                        stack.push(c2);
                        inner = Stmt::Command(cmd2);
                    } else {
                        break;
                    }
                }
                let mut cur = inner;
                while let Some(c_cond) = stack.pop() {
                    let eb = if stack.is_empty() {
                        else_body.clone()
                    } else {
                        Vec::new()
                    };
                    cur = Stmt::If {
                        condition: c_cond,
                        then_body: vec![cur],
                        else_body: eb,
                    };
                }
                statements.push(cur);
                continue;
            }
        }
        // Single-line prefixed `if`, e.g. `qui if _rc levels ...` or `cap noi if x==1 di "hi"`.
        if !line.ends_with('{') {
            if let Some((capture, quiet, inner_line)) = strip_prefix_before_block(&line) {
                if strip_if_prefix(&inner_line).is_some() {
                    if let Some((cond, cmd)) = split_single_line_if(&inner_line) {
                        *index += 1;
                        let else_body = parse_else_chain(lines, index, depth + 1)?;
                        let mut inner = Stmt::Command(cmd);
                        let mut stack = vec![cond];
                        while let Stmt::Command(ref c) = inner {
                            if strip_if_prefix(c).is_some()
                                && split_single_line_if(c).is_some()
                            {
                                let (c2, cmd2) = split_single_line_if(c).unwrap();
                                stack.push(c2);
                                inner = Stmt::Command(cmd2);
                            } else {
                                break;
                            }
                        }
                        let mut cur = inner;
                        while let Some(c_cond) = stack.pop() {
                            let eb = if stack.is_empty() {
                                else_body.clone()
                            } else {
                                Vec::new()
                            };
                            cur = Stmt::If {
                                condition: c_cond,
                                then_body: vec![cur],
                                else_body: eb,
                            };
                        }
                        statements.push(Stmt::PrefixBlock {
                            capture,
                            quiet,
                            body: vec![cur],
                        });
                        continue;
                    }
                }
            }
        }
        if let Some(after_else) = line.strip_prefix("else").filter(|r| r.starts_with(char::is_whitespace)).map(str::trim_start) {
            if strip_if_prefix(after_else).is_some() && line.ends_with('{') {
                let nested_line = after_else.to_string();
                *index += 1;
                let statement = parse_if_block(&nested_line, lines, index, depth + 1)?;
                statements.push(statement);
                continue;
            }
            if strip_if_prefix(after_else).is_some() {
                if let Some((cond, cmd)) = split_single_line_if(after_else) {
                    *index += 1;
                    let else_body = parse_else_chain(lines, index, depth + 1)?;
                    statements.push(Stmt::If {
                        condition: cond,
                        then_body: vec![Stmt::Command(cmd)],
                        else_body,
                    });
                    continue;
                }
            }
        }
        if line == "else"
            || line
                .strip_prefix("else")
                .is_some_and(|r| r.starts_with(char::is_whitespace))
        {
            if line.contains('{') {
                return Err(format!(
                    "syntax error: Stata requires 'else' on its own line after '}}': {line}"
                ));
            }
            if line == "else" {
                return Err(format!("unexpected else: {line}"));
            }
            // In Stata, an orphan single-line `else <cmd>` inside a block is a no-op when
            // no preceding `if` evaluated to false (e.g. Ben Jann's kmatch.ado:3615).
            *index += 1;
            continue;
        }
        statements.push(Stmt::Command(line));
        *index += 1;
    }

    if inside_block {
        Err("unclosed if block".to_string())
    } else {
        Ok(statements)
    }
}

pub(super) fn parse_else_chain(
    lines: &[String],
    index: &mut usize,
    depth: usize,
) -> Result<Vec<Stmt>, String> {
    let is_blank_or_comment = |l: &str| {
        let t = l.trim();
        t.is_empty() || t.starts_with('*') || t.starts_with("//")
    };
    let mut scan = *index;
    while scan < lines.len() && is_blank_or_comment(&lines[scan]) {
        scan += 1;
    }
    if scan >= lines.len() {
        return Ok(Vec::new());
    }
    let next = lines[scan].trim().to_string();
    let after_else_opt = next
        .strip_prefix("else")
        .filter(|r| r.starts_with(char::is_whitespace))
        .map(str::trim_start);
    if let Some(after_else) = after_else_opt {
        if strip_if_prefix(after_else).is_some() && next.ends_with('{') {
            let nested_line = after_else.to_string();
            *index = scan + 1;
            let nested = parse_if_block(&nested_line, lines, index, depth + 1)?;
            return Ok(vec![nested]);
        }
        if after_else.starts_with("if ") || after_else.starts_with("if(") {
            if let Some((econd, ecmd)) = split_single_line_if(after_else) {
                *index = scan + 1;
                let rest_else = parse_else_chain(lines, index, depth + 1)?;
                return Ok(vec![Stmt::If {
                    condition: econd,
                    then_body: vec![Stmt::Command(ecmd)],
                    else_body: rest_else,
                }]);
            }
            return Ok(Vec::new());
        }
    }
    if next == "else{"
        || (next.ends_with('{')
            && next
                .strip_prefix("else")
                .is_some_and(|r| r.starts_with(char::is_whitespace)))
    {
        *index = scan + 1;
        parse_statements(lines, index, true, depth + 1)
    } else if next == "else" {
        // Bare `else` followed by a command or `{` block on the next non-empty line
        // (e.g. `if cond /// \n cmd1 \n else \n cmd2`).
        let mut scan2 = scan + 1;
        while scan2 < lines.len() && is_blank_or_comment(&lines[scan2]) {
            scan2 += 1;
        }
        if scan2 >= lines.len() {
            *index = scan + 1;
            return Ok(Vec::new());
        }
        let body_line = lines[scan2].trim().to_string();
        if body_line == "{" {
            *index = scan2 + 1;
            parse_statements(lines, index, true, depth + 1)
        } else {
            *index = scan2 + 1;
            Ok(vec![Stmt::Command(body_line)])
        }
    } else if let Some(after_else) = next
        .strip_prefix("else")
        .filter(|r| r.starts_with(char::is_whitespace))
    {
        let ecmd = after_else.trim().to_string();
        *index = scan + 1;
        Ok(vec![Stmt::Command(ecmd)])
    } else {
        Ok(Vec::new())
    }
}

pub(super) fn parse_if_block(
    first_line: &str,
    lines: &[String],
    index: &mut usize,
    depth: usize,
) -> Result<Stmt, String> {
    let condition = condition_from_if_line(first_line)?;
    let then_body = parse_statements(lines, index, true, depth)?;
    let else_body = parse_else_chain(lines, index, depth)?;

    Ok(Stmt::If {
        condition,
        then_body,
        else_body,
    })
}

pub(super) fn condition_from_if_line(line: &str) -> Result<String, String> {
    let open = line
        .rfind('{')
        .ok_or_else(|| format!("invalid if line: {line}"))?;
    if !line[open + 1..].trim().is_empty() {
        return Err(format!("unexpected text after '{{': {line}"));
    }
    let before = line[..open].trim();
    let condition = strip_if_prefix(before)
        .ok_or_else(|| format!("invalid if line: {line}"))?
        .trim();
    if condition.is_empty() {
        return Err(format!("empty if condition: {line}"));
    }
    Ok(condition.to_string())
}

/// Extract `level(#)` from a command line's options (text after the first top-level
/// comma). Returns an error (rc 198) for values outside Stata's 10-99.99 range.
pub(super) fn parse_level_option(line: &str) -> Result<Option<f64>, String> {
    let Some((_, opts)) = line.split_once(',') else {
        return Ok(None);
    };
    let lower = opts.to_ascii_lowercase();
    let Some(pos) = lower.find("level(") else {
        return Ok(None);
    };
    // must be a whole word: preceded by start or non-identifier character
    if pos > 0 {
        let prev = lower.as_bytes()[pos - 1];
        if prev.is_ascii_alphanumeric() || prev == b'_' {
            return Ok(None);
        }
    }
    let after = &opts[pos + "level(".len()..];
    let Some(end) = after.find(')') else {
        return Ok(None);
    };
    match after[..end].trim().parse::<f64>() {
        Ok(v) if (10.0..=99.99).contains(&v) => Ok(Some(v)),
        _ => Err(crate::errors::rc_err(
            198,
            format!(
                "level() must be between 10 and 99.99 (got level({}))",
                after[..end].trim()
            ),
        )),
    }
}

/// Stata-style coefficient table with z/t statistics, p-values and CIs at `level`%.
/// `t_df = Some(df)` uses the t distribution; `None` uses the normal (z).
/// `eform = Some(label)` exponentiates coefficients/SEs/CIs (odds ratio, IRR, ...).
pub(super) fn print_coef_table(
    fitted: &crate::regression::FittedRegression,
    depvar: &str,
    t_df: Option<f64>,
    eform: Option<&str>,
    level: f64,
) {
    for line in format_coef_table(fitted, depvar, t_df, eform, level) {
        println!("{line}");
    }
}

/// Pure formatter behind [`print_coef_table`] (header line followed by one line per
/// coefficient) so the table layout and numbers can be unit-tested.
pub(super) fn format_coef_table(
    fitted: &crate::regression::FittedRegression,
    depvar: &str,
    t_df: Option<f64>,
    eform: Option<&str>,
    level: f64,
) -> Vec<String> {
    let mut lines = Vec::new();
    let names = fitted.param_names();
    let n = names.len().min(fitted.coefs.len()).min(fitted.ses.len());
    let stat = if t_df.is_some() { "t" } else { "z" };
    let first = eform.unwrap_or("Coefficient");
    let level_txt = if (level - level.round()).abs() < 1e-9 {
        format!("{}", level.round() as i64)
    } else {
        format!("{level}")
    };
    lines.push(format!(
        "{depvar:>12} | {first:>11} {:>10} {stat:>7} {:>8}    [{level_txt}% conf. interval]",
        "Std. err.",
        format!("P>|{stat}|")
    ));
    let alpha = 1.0 - level / 100.0;
    let crit = match t_df {
        Some(df) => crate::regression::t_inv_two_sided(alpha, df),
        None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
    };
    for (i, name) in names.iter().enumerate().take(n) {
        let b = fitted.coefs[i];
        let se = fitted.ses[i];
        let s = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
        let p = if s.is_finite() {
            match t_df {
                Some(df) => crate::regression::t_two_sided_p(s.abs(), df),
                None => 2.0 * (1.0 - crate::regression::normal_cdf(s.abs())),
            }
        } else {
            f64::NAN
        };
        let (lo, hi) = (b - crit * se, b + crit * se);
        let apply_eform = eform.is_some()
            && !name.starts_with('/')
            && !name.starts_with("inflate:")
            && !name.ends_with(":_cons");
        let (c, e, l, h) = if apply_eform {
            let eb = b.exp();
            (eb, eb * se, lo.exp(), hi.exp())
        } else {
            (b, se, lo, hi)
        };
        lines.push(format!(
            "{name:>12} | {c:>11.6} {e:>10.6} {s:>7.2} {p:>8.3} {l:>11.6} {h:>11.6}"
        ));
    }
    lines
}

/// Detect obviously malformed `display` arguments (Stata: r(198) "invalid syntax")
/// instead of echoing the raw text: unbalanced parentheses outside quotes, or an
/// expression that ends in a binary operator.
pub(super) fn display_syntax_problem(text: &str) -> Option<&'static str> {
    let mut depth: i32 = 0;
    let mut in_quote = false;
    for ch in text.chars() {
        match ch {
            '"' => in_quote = !in_quote,
            '(' if !in_quote => depth += 1,
            ')' if !in_quote => {
                depth -= 1;
                if depth < 0 {
                    return Some("unmatched )");
                }
            }
            _ => {}
        }
    }
    if depth > 0 {
        return Some("unmatched (");
    }
    if !in_quote {
        if let Some(last) = text.trim_end().chars().last() {
            if matches!(last, '+' | '-' | '*' | '/' | '^' | '&' | '|' | '=' | '<' | '>' | '!') {
                return Some("expression ends with an operator");
            }
        }
    }
    None
}

/// Moments reported by `summarize`, optionally weighted (`[fw|aw|pw|iw=wvar]`).
///
/// * unweighted: `N` = count, variance denominator `N - 1`
/// * `fweight` / `iweight`: `N` = sum of weights (each observation counts `w` times),
///   variance denominator `sum(w) - 1`
/// * `aweight` / `pweight`: `N` = number of observations, weights are normalised to
///   sum to `N`, so the variance is `sum(w (x - mean)^2) / sum(w) * N / (N - 1)`
pub(super) struct SummaryStats {
    pub(super) n: f64,
    pub(super) sum_w: f64,
    pub(super) sum: f64,
    pub(super) mean: f64,
    pub(super) var: Option<f64>,
    pub(super) min: f64,
    pub(super) max: f64,
    pub(super) skew: Option<f64>,
    pub(super) kurt: Option<f64>,
}

pub(super) fn summary_stats(values: &[f64], weights: Option<&[f64]>, kind: Option<WeightKind>) -> SummaryStats {
    let count = values.len() as f64;
    let w_at = |i: usize| weights.map(|w| w[i]).unwrap_or(1.0);
    let sum_w: f64 = (0..values.len()).map(w_at).sum();
    let n = match kind {
        Some(WeightKind::FWeight) | Some(WeightKind::IWeight) => sum_w,
        _ => count,
    };
    let sum: f64 = values.iter().enumerate().map(|(i, v)| w_at(i) * v).sum();
    let mean = if sum_w > 0.0 { sum / sum_w } else { f64::NAN };
    let min = values.iter().copied().fold(f64::INFINITY, f64::min);
    let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let ss: f64 = values
        .iter()
        .enumerate()
        .map(|(i, v)| w_at(i) * (v - mean).powi(2))
        .sum();
    let var = match kind {
        Some(WeightKind::AWeight) | Some(WeightKind::PWeight) => {
            if count > 1.0 {
                Some(ss / sum_w * count / (count - 1.0))
            } else {
                None
            }
        }
        _ => {
            if n > 1.0 {
                Some(ss / (n - 1.0))
            } else {
                None
            }
        }
    };
    let m2 = ss / sum_w;
    let (skew, kurt) = if m2 > 0.0 && m2.is_finite() {
        let m3: f64 = values
            .iter()
            .enumerate()
            .map(|(i, v)| w_at(i) * (v - mean).powi(3))
            .sum::<f64>()
            / sum_w;
        let m4: f64 = values
            .iter()
            .enumerate()
            .map(|(i, v)| w_at(i) * (v - mean).powi(4))
            .sum::<f64>()
            / sum_w;
        (Some(m3 / m2.powf(1.5)), Some(m4 / (m2 * m2)))
    } else {
        (None, None)
    };
    SummaryStats { n, sum_w, sum, mean, var, min, max, skew, kurt }
}

pub(super) fn strip_prefix_word<'a>(text: &'a str, word: &str) -> Option<&'a str> {
    if text.len() <= word.len() {
        return None;
    }
    // `get` returns None when `word.len()` falls inside a multi-byte character
    // (e.g. accented identifiers), instead of panicking like direct slicing.
    let head = text.get(..word.len())?;
    if !head.eq_ignore_ascii_case(word) {
        return None;
    }
    let tail = text.get(word.len()..)?;
    let well_formed_prefix = word.len() == 3;
    let next = tail.chars().next()?;
    if well_formed_prefix {
        // Short aliases such as "qui" require the next character to be
        // whitespace so we do not accidentally match "quickly".
        if next.is_whitespace() {
            Some(tail.trim_start())
        } else {
            None
        }
    } else if next.is_whitespace() || word == "capture" && next == ',' {
        Some(tail.trim_start())
    } else {
        None
    }
}

pub(super) fn print_group_header(dataset: &Dataset, key_columns: &[usize], rows: &[usize]) {
    if key_columns.is_empty() {
        return;
    }
    let Some(&first_row) = rows.first() else {
        return;
    };
    let mut parts = Vec::new();
    for &column in key_columns {
        let value = match &dataset.rows[first_row][column] {
            Cell::Missing => ".".to_string(),
            Cell::ExtendedMissing(value) => value.to_string(),
            Cell::Number(value) => {
                let lname = dataset.variables[column].value_label.as_str();
                if !lname.is_empty() && value.is_finite() && value.fract() == 0.0 {
                    let code = *value as i32;
                    dataset
                        .value_labels
                        .iter()
                        .find(|s| s.name() == lname)
                        .and_then(|s| s.entries().iter().find(|e| e.value() == code))
                        .map(|e| e.label().to_string())
                        .unwrap_or_else(|| format_stata_number(*value))
                } else {
                    format_stata_number(*value)
                }
            }
            Cell::String(value) => value.clone(),
        };
        parts.push(format!("{} = {value}", dataset.variables[column].name));
    }
    println!("-> {}", parts.join("  "));
}

pub(super) fn find_top_level_char(text: &str, target: char) -> Option<usize> {
    let mut depth = 0usize;
    let mut bdepth = 0usize;
    let mut in_string = false;
    for (index, ch) in text.char_indices() {
        if ch == '"' {
            in_string = !in_string;
            continue;
        }
        if in_string {
            continue;
        }
        if ch == ')' {
            depth = depth.saturating_sub(1);
            continue;
        }
        if ch == '(' {
            if target == '(' && depth == 0 && bdepth == 0 {
                return Some(index);
            }
            depth += 1;
            continue;
        }
        if ch == ']' {
            bdepth = bdepth.saturating_sub(1);
            continue;
        }
        if ch == '[' {
            if target == '[' && depth == 0 && bdepth == 0 {
                return Some(index);
            }
            bdepth += 1;
            continue;
        }
        if depth == 0 && bdepth == 0 && ch == target {
            return Some(index);
        }
    }
    None
}

#[allow(dead_code)]
pub(super) fn command_word(line: &str) -> String {
    let mut rest = line.trim();
    loop {
        if let Some(after) = strip_prefix_word(rest, "capture")
            .or_else(|| strip_prefix_word(rest, "captur"))
            .or_else(|| strip_prefix_word(rest, "captu"))
            .or_else(|| strip_prefix_word(rest, "capt"))
            .or_else(|| strip_prefix_word(rest, "cap"))
        {
            rest = after;
            continue;
        }
        if let Some(after) = strip_prefix_word(rest, "quietly")
            .or_else(|| strip_prefix_word(rest, "quietl"))
            .or_else(|| strip_prefix_word(rest, "quiet"))
            .or_else(|| strip_prefix_word(rest, "quie"))
            .or_else(|| strip_prefix_word(rest, "qui"))
        {
            rest = after;
            continue;
        }
        if let Some(after) = strip_prefix_word(rest, "noisily")
            .or_else(|| strip_prefix_word(rest, "noisil"))
            .or_else(|| strip_prefix_word(rest, "noisi"))
            .or_else(|| strip_prefix_word(rest, "nois"))
            .or_else(|| strip_prefix_word(rest, "noi"))
            .or_else(|| strip_prefix_word(rest, "no"))
            .or_else(|| strip_prefix_word(rest, "n"))
        {
            rest = after;
            continue;
        }
        break;
    }
    split_word(rest).0.to_ascii_lowercase()
}

pub(super) fn cell_group_key(cell: &Cell) -> String {
    match cell {
        Cell::Missing => "m".to_string(),
        Cell::ExtendedMissing(value) => format!("e{}", value.code()),
        Cell::Number(value) => {
            let bits = if *value == 0.0 { 0u64 } else { value.to_bits() };
            format!("n{bits:x}")
        }
        Cell::String(value) => format!("s{}:{}", value.len(), value),
    }
}

pub(super) fn row_group_key(dataset: &Dataset, row: usize, columns: &[usize]) -> String {
    let mut key = String::new();
    for (position, &column) in columns.iter().enumerate() {
        if position > 0 {
            key.push('\u{1f}');
        }
        key.push_str(&cell_group_key(&dataset.rows[row][column]));
    }
    key
}

pub(super) fn compute_grouping(dataset: &Dataset, key_columns: &[usize], sort_keys: bool) -> Grouping {
    let row_count = dataset.row_count();
    let mut group_of_row = vec![0usize; row_count];
    let mut position = vec![0usize; row_count];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    if key_columns.is_empty() {
        groups.push((0..row_count).collect());
        for (row, slot) in position.iter_mut().enumerate() {
            *slot = row;
        }
        return Grouping {
            key_columns: Vec::new(),
            group_of_row,
            groups,
            position,
        };
    }
    if sort_keys {
        let mut order: Vec<usize> = (0..row_count).collect();
        order.sort_by(|&left, &right| {
            for &column in key_columns {
                let ordering = crate::dataset::compare_cells(
                    &dataset.rows[left][column],
                    &dataset.rows[right][column],
                );
                if ordering != std::cmp::Ordering::Equal {
                    return ordering;
                }
            }
            std::cmp::Ordering::Equal
        });
        let mut previous_key: Option<Vec<Cell>> = None;
        for row in order {
            let key: Vec<Cell> = key_columns
                .iter()
                .map(|&column| dataset.rows[row][column].clone())
                .collect();
            let same = previous_key
                .as_ref()
                .map(|previous| {
                    previous.len() == key.len()
                        && previous
                            .iter()
                            .zip(&key)
                            .all(|(left, right)| {
                                crate::dataset::compare_cells(left, right)
                                    == std::cmp::Ordering::Equal
                            })
                })
                .unwrap_or(false);
            if !same {
                groups.push(Vec::new());
                previous_key = Some(key);
            }
            let group_id = groups.len() - 1;
            position[row] = groups[group_id].len();
            groups[group_id].push(row);
            group_of_row[row] = group_id;
        }
    } else {
        let mut map: HashMap<String, usize> = HashMap::new();
        for row in 0..row_count {
            let key = row_group_key(dataset, row, key_columns);
            let group_id = *map.entry(key).or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            position[row] = groups[group_id].len();
            groups[group_id].push(row);
            group_of_row[row] = group_id;
        }
    }
    Grouping {
        key_columns: key_columns.to_vec(),
        group_of_row,
        groups,
        position,
    }
}

pub(in crate::interpreter) fn expand_grouped_ts_tokens(tokens: &[String]) -> Result<Vec<String>, String> {
    // First rejoin tokens that were split inside `OP(numlist).(v1 v2 ...)`
    let mut joined: Vec<String> = Vec::new();
    let mut i = 0;
    while i < tokens.len() {
        let mut cur = tokens[i].clone();
        let mut depth = cur.chars().filter(|&c| c == '(').count() as isize
            - cur.chars().filter(|&c| c == ')').count() as isize;
        while depth > 0 && i + 1 < tokens.len() {
            i += 1;
            cur.push(' ');
            cur.push_str(&tokens[i]);
            depth += tokens[i].chars().filter(|&c| c == '(').count() as isize
                - tokens[i].chars().filter(|&c| c == ')').count() as isize;
        }
        joined.push(cur);
        i += 1;
    }

    let mut out = Vec::new();
    for tok in joined {
        let bytes = tok.as_bytes();
        if bytes.len() >= 5
            && matches!(bytes[0], b'L' | b'l' | b'F' | b'f' | b'D' | b'd' | b'S' | b's')
            && bytes[1] == b'('
        {
            if let Some(close_num) = tok[2..].find(").") {
                let op_ch = (bytes[0] as char).to_ascii_uppercase();
                let num_spec = &tok[2..2 + close_num];
                let after_dot = tok[2 + close_num + 2..].trim();
                let vars: Vec<&str> = if after_dot.starts_with('(') && after_dot.ends_with(')') {
                    after_dot[1..after_dot.len() - 1].split_whitespace().collect()
                } else {
                    vec![after_dot]
                };
                let nums = parse_numlist(num_spec)?;
                for v in vars {
                    for n_str in &nums {
                        if let Ok(k) = n_str.parse::<usize>() {
                            if k == 0 && (op_ch == 'L' || op_ch == 'F') {
                                out.push(v.to_string());
                            } else {
                                out.push(format!("{op_ch}{k}.{v}"));
                            }
                        }
                    }
                }
                continue;
            }
        }
        // Also normalize L0.x / F0.x -> x
        if let Some((prefix, base)) = tok.split_once('.') {
            if prefix.eq_ignore_ascii_case("L0") || prefix.eq_ignore_ascii_case("F0") {
                out.push(base.to_string());
                continue;
            }
        }
        out.push(tok);
    }
    Ok(out)
}

pub(super) fn expand_varlist_columns(dataset: &Dataset, text: &str) -> Result<Vec<usize>, String> {
    let mut columns = Vec::new();
    for name in split_names(text) {
        if name == "_all" || name == "*" {
            for idx in 0..dataset.variables.len() {
                if !columns.contains(&idx) {
                    columns.push(idx);
                }
            }
        } else if let Some((start_name, end_name)) = name.split_once('-') {
            if !start_name.is_empty() && !end_name.is_empty() && !end_name.contains('-') {
                let start_idx = dataset.column_index(start_name)?;
                let end_idx = dataset.column_index(end_name)?;
                if start_idx > end_idx {
                    return Err(format!("variables out of order in varlist range: {name}"));
                }
                for idx in start_idx..=end_idx {
                    if !columns.contains(&idx) {
                        columns.push(idx);
                    }
                }
            } else {
                let index = dataset.column_index(&name)?;
                if !columns.contains(&index) {
                    columns.push(index);
                }
            }
        } else if name.contains('*') || name.contains('?') {
            for (index, variable) in dataset.variables.iter().enumerate() {
                if wildcard_match(&name, &variable.name) && !columns.contains(&index) {
                    columns.push(index);
                }
            }
        } else {
            let index = dataset.column_index(&name)?;
            if !columns.contains(&index) {
                columns.push(index);
            }
        }
    }
    Ok(columns)
}

pub(super) fn expand_varlist_columns_allow_dups(
    dataset: &Dataset,
    text: &str,
) -> Result<Vec<usize>, String> {
    let mut columns = Vec::new();
    for name in split_names(text) {
        if name == "_all" || name == "*" {
            columns.extend(0..dataset.variables.len());
        } else if let Some((start_name, end_name)) = name.split_once('-') {
            if !start_name.is_empty() && !end_name.is_empty() && !end_name.contains('-') {
                let start_idx = dataset.column_index(start_name)?;
                let end_idx = dataset.column_index(end_name)?;
                if start_idx > end_idx {
                    return Err(format!("variables out of order in varlist range: {name}"));
                }
                columns.extend(start_idx..=end_idx);
            } else {
                columns.push(dataset.column_index(&name)?);
            }
        } else if name.contains('*') || name.contains('?') {
            for (index, variable) in dataset.variables.iter().enumerate() {
                if wildcard_match(&name, &variable.name) {
                    columns.push(index);
                }
            }
        } else {
            columns.push(dataset.column_index(&name)?);
        }
    }
    Ok(columns)
}

#[derive(Default)]
pub(super) struct EgenOptions {
    pub(super) by: Option<String>,
    pub(super) strok: bool,
    pub(super) missing: bool,
    pub(super) prop: bool,
    pub(super) field: bool,
    pub(super) track: bool,
    pub(super) unique: bool,
    pub(super) label: bool,
    pub(super) lname: Option<String>,
    pub(super) truncate: Option<usize>,
    pub(super) at: Option<String>,
    pub(super) icodes: bool,
    pub(super) group: Option<usize>,
    pub(super) mean: Option<f64>,
    pub(super) std: Option<f64>,
    pub(super) p: Option<f64>,
}

pub(super) fn parse_egen_options(text: &str) -> Result<EgenOptions, String> {
    let mut opts = EgenOptions::default();
    for tok in split_option_tokens(text) {
        if tok.eq_ignore_ascii_case("strok") {
            opts.strok = true;
        } else if tok.eq_ignore_ascii_case("missing") || tok.eq_ignore_ascii_case("m") {
            opts.missing = true;
        } else if tok.eq_ignore_ascii_case("prop") {
            opts.prop = true;
        } else if tok.eq_ignore_ascii_case("field") {
            opts.field = true;
        } else if tok.eq_ignore_ascii_case("track") {
            opts.track = true;
        } else if tok.eq_ignore_ascii_case("unique") {
            opts.unique = true;
        } else if tok.eq_ignore_ascii_case("label") || tok.eq_ignore_ascii_case("l") {
            opts.label = true;
        } else if matches!(tok.to_ascii_lowercase().as_str(), "ic" | "ico" | "icod" | "icode" | "icodes") {
            opts.icodes = true;
        } else if let Some(inner) = parse_paren_option(&tok, &["at"]) {
            opts.at = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&tok, &["group", "g"]) {
            let g = inner
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid egen group({inner})")))?;
            opts.group = Some(g);
        } else if let Some(inner) = parse_paren_option(&tok, &["mean", "me", "mea"]) {
            let m = inner
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid egen mean({inner})")))?;
            opts.mean = Some(m);
        } else if let Some(inner) = parse_paren_option(&tok, &["std", "st"]) {
            let s = inner
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid egen std({inner})")))?;
            if s <= 0.0 || !s.is_finite() {
                return Err(rc_err(198, format!("egen std({inner}) must be positive")));
            }
            opts.std = Some(s);
        } else if let Some(inner) = parse_paren_option(&tok, &["p"]) {
            let pv = inner
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid egen p({inner})")))?;
            if !(pv > 0.0 && pv < 100.0) {
                return Err(rc_err(198, format!("egen p({inner}) must be strictly between 0 and 100")));
            }
            opts.p = Some(pv);
        } else if let Some(inner) = parse_paren_option(&tok, &["lname"]) {
            opts.label = true;
            opts.lname = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&tok, &["truncate", "t"]) {
            opts.truncate = inner.trim().parse::<usize>().ok();
        } else if let Some(inner) = parse_paren_option(&tok, &["by"]) {
            if inner.trim().is_empty() {
                return Err("egen by() requires variables".to_string());
            }
            opts.by = Some(inner);
        } else {
            return Err(format!("egen option is not implemented: {tok}"));
        }
    }
    Ok(opts)
}

pub(super) fn parse_merge_result_codes(spec: &str) -> Result<Vec<u8>, String> {
    let mut codes = Vec::new();
    for tok in spec.split_whitespace() {
        let code = match tok.to_ascii_lowercase().as_str() {
            "1" | "master" | "masters" => 1,
            "2" | "using" | "usings" => 2,
            "3" | "match" | "matches" | "matched" => 3,
            "4" | "match_update" | "match_updates" => 4,
            "5" | "match_conflict" | "match_conflicts" => 5,
            other => return Err(format!("invalid merge result code '{other}'")),
        };
        if !codes.contains(&code) {
            codes.push(code);
        }
    }
    if codes.is_empty() {
        return Err("merge assert()/keep() requires at least one result code".to_string());
    }
    Ok(codes)
}

pub(super) fn coerce_number_to_type(v: f64, target: VariableType) -> Cell {
    match target {
        VariableType::Byte => {
            let r = v.trunc();
            if (-127.0..=100.0).contains(&r) {
                Cell::Number(r)
            } else {
                Cell::Missing
            }
        }
        VariableType::Int => {
            let r = v.trunc();
            if (-32767.0..=32740.0).contains(&r) {
                Cell::Number(r)
            } else {
                Cell::Missing
            }
        }
        VariableType::Long => {
            let r = v.trunc();
            if (-2_147_483_647.0..=2_147_483_620.0).contains(&r) {
                Cell::Number(r)
            } else {
                Cell::Missing
            }
        }
        VariableType::Float => {
            let f = v as f32;
            if f.is_finite() {
                Cell::Number(f as f64)
            } else {
                Cell::Missing
            }
        }
        VariableType::Double => {
            if v.is_finite() {
                Cell::Number(v)
            } else {
                Cell::Missing
            }
        }
        _ => Cell::Missing,
    }
}

pub(super) fn parse_foreach_list(text: &str) -> Result<Vec<String>, String> {
    let chars: Vec<char> = text.chars().collect();
    let mut items = Vec::new();
    let mut index = 0usize;
    while index < chars.len() {
        while index < chars.len() && chars[index].is_whitespace() {
            index += 1;
        }
        if index >= chars.len() {
            break;
        }
        if chars[index] == '`' && chars.get(index + 1) == Some(&'"') {
            index += 2;
            let mut value = String::new();
            let mut depth = 1usize;
            while index < chars.len() {
                if chars[index] == '`' && chars.get(index + 1) == Some(&'"') {
                    depth += 1;
                    value.push('`');
                    value.push('"');
                    index += 2;
                } else if chars[index] == '"' && chars.get(index + 1) == Some(&'\'') {
                    depth -= 1;
                    index += 2;
                    if depth == 0 {
                        break;
                    }
                    value.push('"');
                    value.push('\'');
                } else {
                    value.push(chars[index]);
                    index += 1;
                }
            }
            items.push(value);
            continue;
        }
        if chars[index] == '"' {
            index += 1;
            let mut value = String::new();
            let mut closed = false;
            while index < chars.len() {
        if chars[index] == '"' {
                    if chars.get(index + 1) == Some(&'"') {
                        value.push('"');
                        index += 2;
                        continue;
                    }
                    index += 1;
                    closed = true;
                    break;
                }
                value.push(chars[index]);
                index += 1;
            }
            if !closed {
                return Err("unterminated string in foreach list".to_string());
            }
            items.push(value);
        } else {
            let start = index;
            while index < chars.len() && !chars[index].is_whitespace() {
                index += 1;
            }
            let raw: String = chars[start..index].iter().collect();
            if !raw.is_empty() {
                items.push(raw);
            }
        }
    }
    Ok(items)
}

pub(super) fn split_top_level_slash(text: &str) -> Option<(&str, &str)> {
    let mut depth = 0usize;
    let mut in_string = false;
    for (index, ch) in text.char_indices() {
        if ch == '"' {
            in_string = !in_string;
            continue;
        }
        if in_string {
            continue;
        }
        match ch {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            '/' if depth == 0 => return Some((&text[..index], &text[index + 1..])),
            _ => {}
        }
    }
    None
}

fn eval_numlist_real(expr: &str) -> Result<f64, String> {
    let env = EvalEnv::scalar("", Path::new("."));
    match evaluate(expr.trim(), &env)? {
        Cell::Number(value) if value.is_finite() => Ok(value),
        _ => Err(format!("invalid numlist value: {expr}")),
    }
}

fn format_numlist_elem(v: f64) -> String {
    if v.fract() == 0.0 && v.abs() < 1e15 {
        (v as i64).to_string()
    } else {
        format_stata_number(v)
    }
}

pub(super) fn parse_numlist(text: &str) -> Result<Vec<String>, String> {
    parse_numlist_mode(text, true, false)
}

pub(super) fn parse_numlist_with_missing(text: &str, missingok: bool) -> Result<Vec<String>, String> {
    parse_numlist_mode(text, true, missingok)
}

pub(super) fn parse_forvalues_range(text: &str) -> Result<Vec<String>, String> {
    parse_numlist_mode(text, false, false)
}

fn is_stata_missing_token(tok: &str) -> bool {
    tok == "."
        || (tok.len() == 2
            && tok.starts_with('.')
            && tok.as_bytes()[1].is_ascii_lowercase())
}

fn parse_numlist_mode(
    text: &str,
    allow_reverse_slash: bool,
    missingok: bool,
) -> Result<Vec<String>, String> {
    // Collapse whitespace around `/`, before `(`, and after `)` so
    // `1 / 4`, `1 (-1) 1`, and `1 (2) 10` parse as single range tokens.
    let mut norm = String::with_capacity(text.len());
    let chars: Vec<char> = text.chars().collect();
    let mut ci = 0usize;
    while ci < chars.len() {
        if chars[ci] == '/' || chars[ci] == '(' {
            while norm.ends_with(|c: char| c.is_whitespace()) {
                norm.pop();
            }
            norm.push(chars[ci]);
            ci += 1;
            while ci < chars.len() && chars[ci].is_whitespace() {
                ci += 1;
            }
        } else if chars[ci] == ')' {
            while norm.ends_with(|c: char| c.is_whitespace()) {
                norm.pop();
            }
            norm.push(')');
            ci += 1;
            while ci < chars.len() && chars[ci].is_whitespace() {
                ci += 1;
            }
        } else {
            norm.push(chars[ci]);
            ci += 1;
        }
    }
    let mut values = Vec::new();
    for token in norm.split(|c: char| c.is_whitespace() || c == ',') {
        if token.is_empty() {
            continue;
        }
        if missingok && is_stata_missing_token(token) {
            values.push(token.to_string());
            continue;
        }
        if let Some((left, right)) = split_top_level_slash(token) {
            let start = eval_numlist_real(left)?;
            let end = eval_numlist_real(right)?;
            if !allow_reverse_slash && start > end {
                continue;
            }
            let step = if start <= end { 1.0 } else { -1.0 };
            let eps = 1e-12;
            let mut k = 0usize;
            loop {
                let current = start + (k as f64) * step;
                if (step > 0.0 && current > end + eps) || (step < 0.0 && current < end - eps) {
                    break;
                }
                values.push(format_numlist_elem(current));
                k += 1;
                if k > 1_000_000 {
                    break;
                }
            }
            continue;
        }
        let open = token.find('(');
        if let Some(open) = open {
            if open > 0 {
                if let Some(close) = token.rfind(')') {
                    if close > open && close + 1 < token.len() {
                        let start = eval_numlist_real(&token[..open])?;
                        let step = eval_numlist_real(&token[open + 1..close])?;
                        let end = eval_numlist_real(&token[close + 1..])?;
                        if step == 0.0 {
                            return Err("numlist step cannot be zero".to_string());
                        }
                        let eps = step.abs() * 1e-10;
                        let mut k = 0usize;
                        loop {
                            let current = start + (k as f64) * step;
                            if (step > 0.0 && current > end + eps)
                                || (step < 0.0 && current < end - eps)
                            {
                                break;
                            }
                            values.push(format_numlist_elem(current));
                            k += 1;
                            if k > 1_000_000 {
                                break;
                            }
                        }
                        continue;
                    }
                }
            }
        }
        if missingok
            && token
                .parse::<f64>()
                .is_ok_and(|x| !x.is_finite())
        {
            values.push(".".to_string());
            continue;
        }
        values.push(format_numlist_elem(eval_numlist_real(token)?));
    }
    Ok(values)
}

#[cfg(test)]
mod numlist_step_tests {
    use super::*;

    #[test]
    fn parses_parenthesized_step_with_spaces() {
        assert_eq!(parse_forvalues_range("1 (-1) 1").unwrap(), vec!["1"]);
        assert_eq!(
            parse_forvalues_range("1 (2) 7").unwrap(),
            vec!["1", "3", "5", "7"]
        );
        assert_eq!(
            parse_forvalues_range("5 (-2) 1").unwrap(),
            vec!["5", "3", "1"]
        );
    }
}

pub(super) fn collect_rename_pairs(
    dataset: &Dataset,
    old_pattern: &str,
    new_pattern: &str,
    pairs: &mut Vec<(String, String)>,
) -> Result<(), String> {
    if old_pattern.contains('#') {
        // Stata rule 12: `#` matches one or more ASCII digits.
        let hash_pos = old_pattern.find('#').unwrap();
        let prefix = &old_pattern[..hash_pos];
        let suffix = &old_pattern[hash_pos + 1..];
        let mut matched = false;
        for variable in &dataset.variables {
            let vn = &variable.name;
            if vn.len() > prefix.len() + suffix.len()
                && vn.starts_with(prefix)
                && vn.ends_with(suffix)
            {
                let digits = &vn[prefix.len()..vn.len() - suffix.len()];
                if !digits.is_empty() && digits.bytes().all(|b| b.is_ascii_digit()) {
                    let new_name = if new_pattern.contains('#') {
                        new_pattern.replacen('#', digits, 1)
                    } else if new_pattern.contains('=') {
                        new_pattern.replacen('=', vn, 1)
                    } else {
                        new_pattern.to_string()
                    };
                    pairs.push((vn.clone(), new_name));
                    matched = true;
                }
            }
        }
        if !matched {
            return Err(format!("no variables match rename pattern '{old_pattern}'"));
        }
        Ok(())
    } else if old_pattern.contains('*') || old_pattern.contains('?') {
        let mut matched = false;
        for variable in &dataset.variables {
            if wildcard_match(old_pattern, &variable.name) {
                let new_name = apply_wildcard_rename(old_pattern, &variable.name, new_pattern);
                pairs.push((variable.name.clone(), new_name));
                matched = true;
            }
        }
        if !matched {
            return Err(format!("no variables match rename pattern '{old_pattern}'"));
        }
        Ok(())
    } else {
        if new_pattern.contains('*') || new_pattern.contains('?') {
            return Err(format!(
                "rename new name cannot contain wildcards unless the old name does: {new_pattern}"
            ));
        }
        if dataset.variable_index(old_pattern).is_none() {
            return Err(format!("variable '{old_pattern}' not found"));
        }
        pairs.push((old_pattern.to_string(), new_pattern.to_string()));
        Ok(())
    }
}

pub(super) fn apply_wildcard_rename(old_pattern: &str, matched_name: &str, new_pattern: &str) -> String {
    let Some(star) = old_pattern.find('*') else {
        return new_pattern.to_string();
    };
    let prefix = &old_pattern[..star];
    let suffix = &old_pattern[star + 1..];
    if matched_name.len() < prefix.len() + suffix.len() {
        return new_pattern.to_string();
    }
    let capture = &matched_name[prefix.len()..matched_name.len() - suffix.len()];
    if let Some(new_star) = new_pattern.find('*') {
        format!(
            "{}{}{}",
            &new_pattern[..new_star],
            capture,
            &new_pattern[new_star + 1..]
        )
    } else {
        new_pattern.to_string()
    }
}

pub(super) fn wildcard_match(pattern: &str, text: &str) -> bool {
    fn matches(pattern: &[char], text: &[char]) -> bool {
        if pattern.is_empty() {
            return text.is_empty();
        }
        match pattern[0] {
            '*' => matches(&pattern[1..], text) || (!text.is_empty() && matches(pattern, &text[1..])),
            '?' => !text.is_empty() && matches(&pattern[1..], &text[1..]),
            ch => {
                !text.is_empty()
                    && ch.eq_ignore_ascii_case(&text[0])
                    && matches(&pattern[1..], &text[1..])
            }
        }
    }
    let pattern: Vec<char> = pattern.chars().collect();
    let text: Vec<char> = text.chars().collect();
    matches(&pattern, &text)
}

pub(super) fn is_macro_char(ch: char) -> bool {
    ch.is_ascii_alphanumeric() || ch == '_'
}

pub(super) fn is_macro_name(name: &str) -> bool {
    !name.is_empty() && name.chars().all(is_macro_char)
}

pub(super) fn split_word(text: &str) -> (&str, &str) {
    let trimmed = text.trim_start();
    if let Some(position) = trimmed.find(char::is_whitespace) {
        (&trimmed[..position], &trimmed[position..])
    } else {
        (trimmed, "")
    }
}

pub(super) fn split_optional_using(main: &str) -> (&str, Option<&str>) {
    let bytes = main.as_bytes();
    let mut in_quotes = false;
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            in_quotes = !in_quotes;
            i += 1;
            continue;
        }
        if !in_quotes && i + 5 <= bytes.len() {
            let prev_ok = i == 0 || bytes[i - 1].is_ascii_whitespace();
            let next_ok = i + 5 == bytes.len() || bytes[i + 5].is_ascii_whitespace();
            if prev_ok && next_ok && main[i..i + 5].eq_ignore_ascii_case("using") {
                let left = main[..i].trim();
                let right = main[i + 5..].trim();
                return (left, if right.is_empty() { None } else { Some(right) });
            }
        }
        i += 1;
    }
    (main.trim(), None)
}

pub(super) fn split_syntax_comma(text: &str) -> (&str, &str) {
    let mut in_string = false;
    let mut paren_depth = 0usize;
    for (index, ch) in text.char_indices() {
        if ch == '"' {
            in_string = !in_string;
            continue;
        }
        if in_string {
            continue;
        }
        match ch {
            '(' => paren_depth += 1,
            ')' => paren_depth = paren_depth.saturating_sub(1),
            ',' if paren_depth == 0 => {
                return (&text[..index], &text[index + 1..]);
            }
            _ => {}
        }
    }
    (text, "")
}

pub(crate) fn split_comma(text: &str) -> (&str, &str) {
    let bytes = text.as_bytes();
    let mut in_string = false;
    let mut comp_depth = 0usize;
    let mut paren_depth = 0usize;
    let mut bracket_depth = 0usize;
    let mut i = 0usize;
    while i < bytes.len() {
        if comp_depth > 0 {
            if bytes[i] == b'`' && bytes.get(i + 1) == Some(&b'"') {
                comp_depth += 1;
                i += 2;
                continue;
            }
            if bytes[i] == b'"' && bytes.get(i + 1) == Some(&b'\'') {
                comp_depth -= 1;
                i += 2;
                continue;
            }
            i += 1;
            continue;
        }
        if !in_string && bytes[i] == b'`' && bytes.get(i + 1) == Some(&b'"') {
            comp_depth = 1;
            i += 2;
            continue;
        }
        if bytes[i] == b'"' {
            in_string = !in_string;
            i += 1;
            continue;
        }
        if in_string {
            i += 1;
            continue;
        }
        match bytes[i] {
            b'(' => paren_depth += 1,
            b')' => paren_depth = paren_depth.saturating_sub(1),
            b'[' => bracket_depth += 1,
            b']' => bracket_depth = bracket_depth.saturating_sub(1),
            b',' if paren_depth == 0 && bracket_depth == 0 => {
                return (&text[..i], &text[i + 1..]);
            }
            _ => {}
        }
        i += 1;
    }
    (text, "")
}

pub(super) fn strip_macro_quotes(text: &str) -> &str {
    let trimmed = text.trim();
    if trimmed.len() >= 4
        && trimmed.starts_with("`\"")
        && trimmed.ends_with("\"'")
        && skip_compound_quote(trimmed.as_bytes(), 0) == Some(trimmed.len())
    {
        return &trimmed[2..trimmed.len() - 2];
    }
    if trimmed.len() >= 2 && trimmed.starts_with('"') && trimmed.ends_with('"') {
        return &trimmed[1..trimmed.len() - 1];
    }
    trimmed
}

/// Normalize the unquoted RHS of `local name text` / `global name text`:
/// - If enclosed in outer `"..."` or `` `"..."' ``, strip the outer quotes and preserve inner text verbatim.
/// - Otherwise (unquoted macro text), collapse runs of unquoted whitespace to a single space, matching Stata `[P] macro`.
pub(super) fn normalize_macro_rhs(text: &str) -> String {
    let trimmed = text.trim();
    let stripped = strip_macro_quotes(trimmed);
    if stripped.len() != trimmed.len() {
        return stripped.to_string();
    }
    let bytes = trimmed.as_bytes();
    let mut out = String::with_capacity(trimmed.len());
    let mut i = 0usize;
    let mut in_quote = false;
    let mut compound_depth = 0usize;
    let mut prev_ws = false;
    while i < bytes.len() {
        if !in_quote && i + 1 < bytes.len() && bytes[i] == b'`' && bytes[i + 1] == b'"' {
            compound_depth += 1;
            out.push_str("`\"");
            i += 2;
            prev_ws = false;
            continue;
        }
        if compound_depth > 0 && i + 1 < bytes.len() && bytes[i] == b'"' && bytes[i + 1] == b'\'' {
            compound_depth -= 1;
            out.push_str("\"'");
            i += 2;
            prev_ws = false;
            continue;
        }
        if compound_depth == 0 && bytes[i] == b'"' {
            in_quote = !in_quote;
            out.push('"');
            i += 1;
            prev_ws = false;
            continue;
        }
        if !in_quote && compound_depth == 0 && matches!(bytes[i], b' ' | b'\t') {
            if !prev_ws {
                out.push(' ');
                prev_ws = true;
            }
            i += 1;
            continue;
        }
        let ch = trimmed[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
        prev_ws = false;
    }
    out
}

pub(super) fn strip_quotes(text: &str) -> &str {
    let trimmed = text.trim();
    if trimmed.len() >= 4 && trimmed.starts_with("`\"") && trimmed.ends_with("\"'") {
        // Only strip outer compound quotes if they actually wrap the entire string.
        if skip_compound_quote(trimmed.as_bytes(), 0) == Some(trimmed.len()) {
            return &trimmed[2..trimmed.len() - 2];
        }
        return trimmed;
    }
    if trimmed.len() >= 2 && trimmed.starts_with('"') && trimmed.ends_with('"') {
        // Strip outer double quotes when the opening quote matches the final quote,
        // skipping balanced nested compound double quotes (`"..."').
        let bytes = trimmed.as_bytes();
        let mut i = 1;
        let mut closed_early = false;
        while i + 1 < bytes.len() {
            if bytes[i] == b'`' && bytes[i + 1] == b'"' {
                if let Some(next_i) = skip_compound_quote(bytes, i) {
                    i = next_i;
                    continue;
                }
            }
            if bytes[i] == b'"' {
                closed_early = true;
                break;
            }
            i += 1;
        }
        if !closed_early && i == bytes.len() - 1 {
            return &trimmed[1..trimmed.len() - 1];
        }
        return trimmed;
    }
    trimmed
}

pub(super) fn parse_postfile_varlist(spec: &str) -> Result<Vec<VariableMeta>, String> {
    let mut vars = Vec::new();
    let chars: Vec<char> = spec.chars().collect();
    let mut i = 0usize;
    let mut pending_type: Option<VariableType> = None;

    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        let start = i;
        while i < chars.len() && !chars[i].is_whitespace() && chars[i] != '(' {
            i += 1;
        }
        let tok: String = chars[start..i].iter().collect();
        if i < chars.len() && chars[i] == '(' {
            // Grouped typed list: e.g. double(a b c)
            let st = storage_type_from_name(Some(&tok))?;
            i += 1;
            let inner_start = i;
            while i < chars.len() && chars[i] != ')' {
                i += 1;
            }
            let inner: String = chars[inner_start..i].iter().collect();
            i += 1;
            for name in split_names(&inner) {
                vars.push(VariableMeta {
                    name,
                    storage_type: st,
                    format: default_format(st).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
            }
            pending_type = None;
        } else if is_type_name(&tok) {
            pending_type = Some(storage_type_from_name(Some(&tok))?);
        } else {
            let st = pending_type.take().unwrap_or(VariableType::Float);
            vars.push(VariableMeta {
                name: tok,
                storage_type: st,
                format: default_format(st).to_string(),
                label: String::new(),
                value_label: String::new(),
            });
        }
    }
    if vars.is_empty() {
        return Err("postfile requires at least one variable".to_string());
    }
    Ok(vars)
}

pub(super) fn build_r_table(fitted: &FittedRegression) -> StataMatrix {
    build_r_table_with_level(fitted, 95.0)
}

pub(super) fn build_r_table_with_level(fitted: &FittedRegression, level: f64) -> StataMatrix {
    let col_names = fitted.param_names();
    let k = col_names.len();
    let use_t = matches!(
        fitted.kind,
        ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg | ModelKind::Qreg
    ) && fitted.df_r > 0;
    let alpha = 1.0 - level / 100.0;
    let crit = if use_t {
        t_inv_two_sided(alpha, fitted.df_r as f64)
    } else {
        normal_inv_cdf(1.0 - alpha / 2.0)
    };
    let mut data = vec![f64::NAN; 6 * k];
    for j in 0..k {
        let b = fitted.coefs[j];
        let se = fitted.ses[j];
        let stat = if se > 0.0 { b / se } else { f64::NAN };
        let pval = if stat.is_finite() {
            if use_t {
                t_two_sided_p(stat.abs(), fitted.df_r as f64)
            } else {
                2.0 * (1.0 - normal_cdf(stat.abs()))
            }
        } else {
            f64::NAN
        };
        let ll = if se > 0.0 { b - crit * se } else { f64::NAN };
        let ul = if se > 0.0 { b + crit * se } else { f64::NAN };
        data[j] = b;
        data[k + j] = se;
        data[2 * k + j] = stat;
        data[3 * k + j] = pval;
        data[4 * k + j] = ll;
        data[5 * k + j] = ul;
    }
    StataMatrix {
        rows: 6,
        cols: k,
        data,
        row_names: vec![
            "b".to_string(),
            "se".to_string(),
            if use_t { "t" } else { "z" }.to_string(),
            "pvalue".to_string(),
            "ll".to_string(),
            "ul".to_string(),
        ],
        row_eqs: vec![String::new(); 6],
        col_names,
        col_eqs: vec![String::new(); k],
    }
}

pub(super) fn sanitize_stat_varname(prefix: &str, param: &str) -> String {
    let trimmed = param.trim_start_matches('_');
    let clean: String = trimmed
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    format!("{prefix}_{clean}")
}

pub(super) fn parse_exp_list(spec: &str) -> Result<Vec<(String, String)>, String> {
    let mut out = Vec::new();
    let chars: Vec<char> = spec.chars().collect();
    let mut i = 0usize;
    let mut auto_idx = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        // Check for unnamed parenthesized expression `(expr)`
        if chars[i] == '(' {
            let start = i + 1;
            let mut depth = 1usize;
            i += 1;
            let mut in_quote = false;
            while i < chars.len() && depth > 0 {
                if chars[i] == '"' {
                    in_quote = !in_quote;
                } else if !in_quote {
                    if chars[i] == '(' {
                        depth += 1;
                    } else if chars[i] == ')' {
                        depth -= 1;
                    }
                }
                if depth > 0 {
                    i += 1;
                }
            }
            if depth != 0 {
                return Err("unmatched '(' in exp_list".to_string());
            }
            let expr: String = chars[start..i].iter().collect();
            i += 1;
            auto_idx += 1;
            out.push((format!("_stat_{auto_idx}"), expr.trim().to_string()));
            continue;
        }
        // Scan a token up to top-level whitespace, respecting parens and brackets
        let start = i;
        let mut depth = 0usize;
        let mut bdepth = 0usize;
        let mut in_quote = false;
        while i < chars.len() {
            let ch = chars[i];
            if ch == '"' {
                in_quote = !in_quote;
            } else if !in_quote {
                match ch {
                    '(' => depth += 1,
                    ')' => depth = depth.saturating_sub(1),
                    '[' => bdepth += 1,
                    ']' => bdepth = bdepth.saturating_sub(1),
                    c if c.is_whitespace() && depth == 0 && bdepth == 0 => break,
                    _ => {}
                }
            }
            i += 1;
        }
        let mut item: String = chars[start..i].iter().collect();
        // Handle whitespace around `=` in `name = expr`, `name= expr`, `name =expr`.
        let mut peek = i;
        while peek < chars.len() && chars[peek].is_whitespace() {
            peek += 1;
        }
        let need_rhs = if item.ends_with('=') {
            i = peek;
            true
        } else if !item.contains('=') && peek < chars.len() && chars[peek] == '=' {
            item.push('=');
            i = peek + 1;
            while i < chars.len() && chars[i].is_whitespace() {
                i += 1;
            }
            true
        } else {
            false
        };
        if need_rhs && i < chars.len() {
            let rhs_start = i;
            let mut rdepth = 0usize;
            let mut rbdepth = 0usize;
            let mut rin_quote = false;
            while i < chars.len() {
                let ch = chars[i];
                if ch == '"' {
                    rin_quote = !rin_quote;
                } else if !rin_quote {
                    match ch {
                        '(' => rdepth += 1,
                        ')' => rdepth = rdepth.saturating_sub(1),
                        '[' => rbdepth += 1,
                        ']' => rbdepth = rbdepth.saturating_sub(1),
                        c if c.is_whitespace() && rdepth == 0 && rbdepth == 0 => break,
                        _ => {}
                    }
                }
                i += 1;
            }
            let rhs_tok: String = chars[rhs_start..i].iter().collect();
            item.push_str(&rhs_tok);
        }
        if let Some(eq_pos) = item.find('=') {
            let lhs = item[..eq_pos].trim().to_string();
            let rhs = item[eq_pos + 1..].trim();
            let rhs_clean = if rhs.starts_with('(') && rhs.ends_with(')') {
                rhs[1..rhs.len() - 1].trim().to_string()
            } else {
                rhs.to_string()
            };
            out.push((lhs, rhs_clean));
        } else {
            auto_idx += 1;
            out.push((format!("_stat_{auto_idx}"), item.trim().to_string()));
        }
    }
    Ok(out)
}

pub(super) fn split_parenthesized_exprs(s: &str) -> Result<Vec<String>, String> {
    let chars: Vec<char> = s.chars().collect();
    let mut out = Vec::new();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        if chars[i] != '(' {
            return Err(format!("post expressions must be parenthesized: {s}"));
        }
        i += 1;
        let start = i;
        let mut depth = 1usize;
        let mut in_str = false;
        while i < chars.len() && depth > 0 {
            let ch = chars[i];
            if ch == '"' {
                in_str = !in_str;
            } else if !in_str {
                if ch == '(' {
                    depth += 1;
                } else if ch == ')' {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
            }
            i += 1;
        }
        if depth != 0 {
            return Err(format!("unclosed '(' in post: {s}"));
        }
        out.push(chars[start..i].iter().collect::<String>().trim().to_string());
        i += 1;
    }
    Ok(out)
}

pub(super) fn split_names(text: &str) -> Vec<String> {
    let mut raw = Vec::new();
    let mut current = String::new();
    let mut in_string = false;
    let mut paren_depth = 0usize;
    for ch in text.chars() {
        if ch == '"' {
            in_string = !in_string;
        } else if !in_string && ch == '(' {
            paren_depth += 1;
            current.push(ch);
        } else if !in_string && ch == ')' {
            paren_depth = paren_depth.saturating_sub(1);
            current.push(ch);
        } else if !in_string && paren_depth == 0 && (ch.is_whitespace() || ch == ',') {
            if !current.is_empty() {
                raw.push(std::mem::take(&mut current));
            }
        } else {
            current.push(ch);
        }
    }
    if !current.is_empty() {
        raw.push(current);
    }
    // Expand Stata grouped factor interactions: `A##(b c)` -> `A b c A#b A#c`, `A#(b c)` -> `A#b A#c`
    let mut names = Vec::with_capacity(raw.len());
    for tok in raw {
        if let Some(pos) = tok.find("##(") {
            if let Some(end) = tok.rfind(')') {
                let lhs = tok[..pos].trim();
                let inner = tok[pos + 3..end].trim();
                let rhs = split_names(inner);
                if !lhs.is_empty() && !rhs.is_empty() {
                    names.push(lhs.to_string());
                    for r in &rhs {
                        names.push(r.clone());
                    }
                    for r in &rhs {
                        names.push(format!("{lhs}#{r}"));
                    }
                    continue;
                }
            }
        } else if let Some(pos) = tok.find("#(") {
            if let Some(end) = tok.rfind(')') {
                let lhs = tok[..pos].trim();
                let inner = tok[pos + 2..end].trim();
                let rhs = split_names(inner);
                if !lhs.is_empty() && !rhs.is_empty() {
                    for r in &rhs {
                        names.push(format!("{lhs}#{r}"));
                    }
                    continue;
                }
            }
        }
        names.push(tok);
    }
    names
}

pub(super) fn parse_assignment(
    rest: &str,
) -> Result<(Option<String>, String, String, Qualifiers), String> {
    let trimmed = rest.trim();
    let (first, after_first) = split_word(trimmed);
    let (type_name, after_type) = if is_type_name(first) {
        (Some(first.to_string()), after_first.trim_start())
    } else {
        (None, trimmed)
    };
    let eq_pos = after_type
        .find('=')
        .ok_or_else(|| format!("generate '{}' requires '='", after_type.trim()))?;
    let name = after_type[..eq_pos].trim();
    if name.is_empty() {
        return Err("generate requires a variable name".to_string());
    }
    let after_eq = after_type[eq_pos + 1..].trim();
    let (expression, qualifiers) = split_qualifiers(after_eq)?;
    Ok((type_name, name.to_string(), expression, qualifiers))
}

pub(super) fn parse_replace(rest: &str) -> Result<(String, String, Qualifiers), String> {
    let trimmed = rest.trim();
    let mut bracket_depth = 0usize;
    let mut eq_pos = None;
    for (idx, ch) in trimmed.char_indices() {
        match ch {
            '[' => bracket_depth += 1,
            ']' => bracket_depth = bracket_depth.saturating_sub(1),
            '=' if bracket_depth == 0 => {
                eq_pos = Some(idx);
                break;
            }
            _ => {}
        }
    }
    let eq_pos = eq_pos.ok_or_else(|| format!("replace '{trimmed}' requires '='"))?;
    let name = trimmed[..eq_pos].trim();
    if name.is_empty() {
        return Err("replace requires a variable name".to_string());
    }
    let after_eq = trimmed[eq_pos + 1..].trim();
    let (expression, qualifiers) = split_qualifiers(after_eq)?;
    Ok((name.to_string(), expression, qualifiers))
}

pub(crate) fn split_qualifiers(text: &str) -> Result<(String, Qualifiers), String> {
    let bytes = text.as_bytes();
    let mut words: Vec<(usize, usize)> = Vec::new();
    let mut in_string = false;
    let mut compound_depth = 0usize;
    let mut paren_depth = 0usize;
    let mut bracket_depth = 0usize;
    let mut index = 0usize;
    while index < bytes.len() {
        if !in_string && index + 1 < bytes.len() && bytes[index] == b'`' && bytes[index + 1] == b'"' {
            compound_depth += 1;
            index += 2;
            continue;
        }
        if compound_depth > 0 {
            if index + 1 < bytes.len() && bytes[index] == b'"' && bytes[index + 1] == b'\'' {
                compound_depth -= 1;
                index += 2;
                continue;
            }
            index += 1;
            continue;
        }
        let ch = bytes[index] as char;
        if ch == '"' {
            in_string = !in_string;
            index += 1;
            continue;
        }
        if in_string {
            index += 1;
            continue;
        }
        match ch {
            '(' => paren_depth += 1,
            ')' => paren_depth = paren_depth.saturating_sub(1),
            '[' => bracket_depth += 1,
            ']' => bracket_depth = bracket_depth.saturating_sub(1),
            _ => {}
        }
        let is_word_start = ch.is_ascii_alphabetic() || ch == '_';
        let preceded_ok = index == 0 || bytes[index - 1].is_ascii_whitespace();
        if paren_depth == 0 && bracket_depth == 0 && is_word_start && preceded_ok {
            let start = index;
            while index < bytes.len() {
                let current = bytes[index] as char;
                if current.is_ascii_alphanumeric() || current == '_' {
                    index += 1;
                } else {
                    break;
                }
            }
            let word = &text[start..index];
            // Stata keywords `if` and `in` are strictly lowercase; Stata also accepts
            // `if(cond)`, `if!(cond)` and `if~(cond)` with no space after `if`.
            let followed_ok = index == bytes.len()
                || bytes[index].is_ascii_whitespace()
                || (matches!(bytes[index], b'(' | b'!' | b'~') && word == "if");
            if followed_ok && (word == "if" || word == "in") {
                words.push((start, index));
            }
            continue;
        }
        index += 1;
    }

    if words.is_empty() {
        return Ok((text.trim().to_string(), Qualifiers::default()));
    }
    let expression = text[..words[0].0].trim().to_string();
    let mut qualifiers = Qualifiers::default();
    for (position, &(start, end)) in words.iter().enumerate() {
        let word = text[start..end].to_ascii_lowercase();
        let value_end = words
            .get(position + 1)
            .map(|&(next_start, _)| next_start)
            .unwrap_or(text.len());
        let value = text[end..value_end].trim().to_string();
        if word == "if" {
            if qualifiers.condition.is_some() {
                return Err("duplicate if qualifier".to_string());
            }
            qualifiers.condition = Some(value);
        } else {
            if qualifiers.in_range.is_some() {
                return Err("duplicate in qualifier".to_string());
            }
            qualifiers.in_range = Some(value);
        }
    }
    Ok((expression, qualifiers))
}

pub(super) fn parse_in_range(spec: &str, row_count: usize) -> Result<(usize, usize), String> {
    let spec = spec.trim();
    if spec.is_empty() {
        return Err("in qualifier requires a row range".to_string());
    }
    let resolve = |raw: &str| -> Result<usize, String> {
        let trimmed = raw.trim();
        if trimmed.eq_ignore_ascii_case("f") {
            if row_count == 0 {
                return Err("observation number f is out of range".to_string());
            }
            return Ok(0);
        }
        if trimmed.eq_ignore_ascii_case("l") {
            if row_count == 0 {
                return Err("observation number l is out of range".to_string());
            }
            return Ok(row_count - 1);
        }
        let number: i64 = trimmed
            .parse()
            .map_err(|_| format!("invalid observation number '{raw}'"))?;
        if number == 0 {
            return Err("observation numbers start at 1".to_string());
        }
        let resolved = if number > 0 {
            number - 1
        } else {
            row_count as i64 + number
        };
        if resolved < 0 || resolved >= row_count as i64 {
            return Err(format!("observation number {number} is out of range"));
        }
        Ok(resolved as usize)
    };
    let (start, end) = if let Some((left, right)) = spec.split_once('/') {
        (resolve(left)?, resolve(right)?)
    } else {
        let single = resolve(spec)?;
        (single, single)
    };
    if start > end {
        return Err(format!("invalid observation range '{spec}'"));
    }
    Ok((start, end))
}

pub(super) fn parse_label_pairs(text: &str) -> Result<Vec<(i32, String)>, String> {
    let chars: Vec<char> = text.chars().collect();
    let mut index = 0usize;
    let mut pairs = Vec::new();
    while index < chars.len() {
        while index < chars.len() && chars[index].is_whitespace() {
            index += 1;
        }
        if index >= chars.len() {
            break;
        }
        let value_start = index;
        while index < chars.len()
            && !chars[index].is_whitespace()
            && chars[index] != '"'
            && !(chars[index] == '`' && index + 1 < chars.len() && chars[index + 1] == '"')
        {
            index += 1;
        }
        let raw_value: String = chars[value_start..index].iter().collect();
        let value: i32 = raw_value
            .parse()
            .map_err(|_| format!("invalid label value '{raw_value}'"))?;
        while index < chars.len() && chars[index].is_whitespace() {
            index += 1;
        }
        let mut label = String::new();
        let mut closed = false;
        if index + 1 < chars.len() && chars[index] == '`' && chars[index + 1] == '"' {
            // Compound double-quoted label: `"..."' (supports nesting)
            index += 2;
            let mut depth = 1usize;
            while index < chars.len() {
                if index + 1 < chars.len() && chars[index] == '`' && chars[index + 1] == '"' {
                    depth += 1;
                    label.push('`');
                    label.push('"');
                    index += 2;
                } else if index + 1 < chars.len() && chars[index] == '"' && chars[index + 1] == '\'' {
                    depth -= 1;
                    index += 2;
                    if depth == 0 {
                        closed = true;
                        break;
                    }
                    label.push('"');
                    label.push('\'');
                } else {
                    label.push(chars[index]);
                    index += 1;
                }
            }
        } else if index < chars.len() && chars[index] == '"' {
            index += 1;
            while index < chars.len() {
                if chars[index] == '"' {
                    if index + 1 < chars.len() && chars[index + 1] == '"' {
                        label.push('"');
                        index += 2;
                        continue;
                    }
                    index += 1;
                    closed = true;
                    break;
                }
                label.push(chars[index]);
                index += 1;
            }
        } else {
            // Stata allows single-word unquoted value labels (e.g., `label define x 1 yes 2 no`).
            while index < chars.len() && !chars[index].is_whitespace() {
                label.push(chars[index]);
                index += 1;
            }
            if label.is_empty() {
                return Err(format!("label define value {value} requires a label"));
            }
            closed = true;
        }
        if !closed {
            return Err("unterminated string in label define".to_string());
        }
        pairs.push((value, label));
    }
    Ok(pairs)
}

pub(super) fn temp_save_path(target: &Path) -> PathBuf {
    let parent = target.parent().unwrap_or_else(|| Path::new("."));
    let stamp = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|duration| duration.as_nanos())
        .unwrap_or(0);
    parent.join(format!(
        ".dodo-save-{}-{stamp}.tmp",
        std::process::id()
    ))
}

pub(super) fn is_type_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    matches!(
        lower.as_str(),
        "byte" | "int" | "long" | "float" | "double" | "strl"
    ) || (lower.starts_with("str") && lower[3..].chars().all(|ch| ch.is_ascii_digit()))
}

/// Parse Stata's `%21x` hexadecimal floating-point literal (e.g. `+1.921fb54442d18X+001`).
pub(crate) fn parse_stata_hex_float(raw: &str) -> Option<f64> {
    let s = raw.trim();
    let (neg, rest) = if let Some(r) = s.strip_prefix('-') {
        (true, r)
    } else if let Some(r) = s.strip_prefix('+') {
        (false, r)
    } else {
        (false, s)
    };
    let x_pos = rest.find('X').or_else(|| rest.find('x'))?;
    let mant = &rest[..x_pos];
    let exp_part = &rest[x_pos + 1..];
    let (int_part, frac_part) = mant.split_once('.')?;
    if int_part.len() != 1 || !(int_part == "0" || int_part == "1") {
        return None;
    }
    if frac_part.is_empty() || frac_part.len() > 13 || !frac_part.chars().all(|c| c.is_ascii_hexdigit()) {
        return None;
    }
    let (exp_neg, exp_digits) = if let Some(r) = exp_part.strip_prefix('-') {
        (true, r)
    } else if let Some(r) = exp_part.strip_prefix('+') {
        (false, r)
    } else {
        (false, exp_part)
    };
    if exp_digits.is_empty() || !exp_digits.chars().all(|c| c.is_ascii_hexdigit()) {
        return None;
    }
    let exp_mag = i32::from_str_radix(exp_digits, 16).ok()?;
    let exp = if exp_neg { -exp_mag } else { exp_mag };
    // Pad right with zeros to 13 hex digits (52 fraction bits)
    let mut padded = String::with_capacity(13);
    padded.push_str(frac_part);
    while padded.len() < 13 {
        padded.push('0');
    }
    let frac = u64::from_str_radix(&padded, 16).ok()?;
    let sign_bit = if neg { 1u64 << 63 } else { 0u64 };
    if int_part == "0" {
        if frac == 0 {
            return Some(f64::from_bits(sign_bit));
        }
        // Subnormal
        return Some(f64::from_bits(sign_bit | (frac & 0x000f_ffff_ffff_ffff)));
    }
    let biased = exp + 1023;
    if !(1..=2046).contains(&biased) {
        return None;
    }
    Some(f64::from_bits(
        sign_bit | ((biased as u64) << 52) | (frac & 0x000f_ffff_ffff_ffff),
    ))
}

pub(super) fn storage_type_from_name(name: Option<&str>) -> Result<VariableType, String> {
    match name.map(|value| value.to_ascii_lowercase()) {
        None => Ok(VariableType::Float),
        Some(name) => match name.as_str() {
            "byte" => Ok(VariableType::Byte),
            "int" => Ok(VariableType::Int),
            "long" => Ok(VariableType::Long),
            "float" => Ok(VariableType::Float),
            "double" => Ok(VariableType::Double),
            "str" => Ok(VariableType::FixedString(1)),
            "strl" => Ok(VariableType::LongString),
            other if other.starts_with("str") => {
                let width = other[3..]
                    .parse::<u16>()
                    .map_err(|_| format!("invalid string type '{other}'"))?;
                Ok(VariableType::FixedString(width))
            }
            other => Err(format!("unsupported variable type '{other}'")),
        },
    }
}

pub(crate) fn render_smcl(input: &str) -> String {
    if !input.contains('{') {
        return input.to_string();
    }
    let chars: Vec<char> = input.chars().collect();
    let mut out = String::with_capacity(input.len());
    let mut i = 0usize;
    while i < chars.len() {
        if chars[i] == '{' {
            if let Some(rel_end) = chars[i + 1..].iter().position(|&c| c == '}') {
                let tag: String = chars[i + 1..i + 1 + rel_end].iter().collect();
                let t = tag.trim();
                let low = t.to_ascii_lowercase();
                if matches!(
                    low.as_str(),
                    "txt" | "res" | "err" | "inp" | "text" | "result" | "error" | "input"
                        | "bf" | "it" | "sf" | "ul" | "ul off" | "ul on" | "smcl" | "asis"
                        | "p_end" | "reset" | "com"
                ) {
                    i += rel_end + 2;
                    continue;
                }
                if low == ".-" {
                    for _ in 0..78 {
                        out.push('-');
                    }
                    i += rel_end + 2;
                    continue;
                }
                if low == "p" || low.starts_with("p ") {
                    // SMCL paragraph directive `{p #1 #2 #3}`: indent first line by #1 spaces.
                    let indent: usize = low
                        .split_whitespace()
                        .nth(1)
                        .and_then(|s| s.parse::<usize>().ok())
                        .unwrap_or(0)
                        .min(40);
                    for _ in 0..indent {
                        out.push(' ');
                    }
                    i += rel_end + 2;
                    continue;
                }
                if let Some(n_str) = low.strip_prefix("hline") {
                    let n: usize = n_str.trim().parse().unwrap_or(78).min(200);
                    for _ in 0..n {
                        out.push('-');
                    }
                    i += rel_end + 2;
                    continue;
                }
                if let Some(n_str) = low.strip_prefix("space") {
                    let n: usize = n_str.trim().parse().unwrap_or(1).min(200);
                    for _ in 0..n {
                        out.push(' ');
                    }
                    i += rel_end + 2;
                    continue;
                }
                if let Some(n_str) = low.strip_prefix("col") {
                    if let Ok(target) = n_str.trim().parse::<usize>() {
                        let cur = out.rsplit('\n').next().map(|l| l.chars().count()).unwrap_or(0);
                        if target > cur + 1 {
                            for _ in 0..(target - 1 - cur) {
                                out.push(' ');
                            }
                        }
                        i += rel_end + 2;
                        continue;
                    }
                }
                if let Some(code) = t.strip_prefix("c ").or_else(|| t.strip_prefix("C ")) {
                    let glyph = match code.trim() {
                        "|" | "S|" => "|",
                        "-" => "-",
                        "+" | "TT" | "BT" | "LT" | "RT" | "TLC" | "TRC" | "BLC" | "BRC" => "+",
                        other => other,
                    };
                    out.push_str(glyph);
                    i += rel_end + 2;
                    continue;
                }
                let colon_split = if low.starts_with("browse ") || low.starts_with("stata ") || low.starts_with("help ") {
                    t.rsplit_once(':')
                } else {
                    t.split_once(':')
                };
                if let Some(rest_after_colon) = colon_split.and_then(|(k, v)| {
                    let kl = k.trim().to_ascii_lowercase();
                    if let Some(n_str) = kl.strip_prefix("dup") {
                        let n: usize = n_str.trim().parse().unwrap_or(1).min(200);
                        return Some(v.repeat(n));
                    }
                    if kl.starts_with("ralign")
                        || kl.starts_with("lalign")
                        || kl.starts_with("center")
                        || kl.starts_with("stata")
                        || kl.starts_with("help")
                        || kl.starts_with("browse")
                        || matches!(kl.as_str(), "bf" | "it" | "txt" | "res" | "err" | "inp")
                    {
                        Some(v.to_string())
                    } else {
                        None
                    }
                }) {
                    out.push_str(&rest_after_colon);
                    i += rel_end + 2;
                    continue;
                }
                if low.starts_with("ralign") || low.starts_with("lalign") || low.starts_with("center") {
                    i += rel_end + 2;
                    continue;
                }
            }
        }
        out.push(chars[i]);
        i += 1;
    }
    out
}

pub(super) fn display_text(rest: &str) -> String {
    // Stata display has formatting directives; for the initial runner, show
    // quoted literals and basic tokens in a readable form.
    let mut output = String::new();
    let mut in_string = false;
    let mut current = String::new();
    for ch in rest.chars() {
        if ch == '"' {
            if in_string {
                output.push_str(&current);
                current.clear();
            }
            in_string = !in_string;
        } else if in_string {
            current.push(ch);
        }
    }
    if output.is_empty() {
        rest.to_string()
    } else {
        output
    }
}

#[derive(Debug, Clone)]
pub(super) enum RecodeMatcher {
    Value(f64),
    Range(f64, f64),
    Missing,
    NonMissing,
    Else,
}

#[derive(Debug, Clone)]
pub(super) struct RecodeRule {
    pub(super) matchers: Vec<RecodeMatcher>,
    pub(super) target: Cell,
}

pub(super) fn parse_recode_spec(text: &str) -> Result<(Vec<String>, Vec<RecodeRule>), String> {
    let Some(first_paren) = text.find('(') else {
        // Support unparenthesized Stata recode rules such as `recode age3 1/2=1 3/4=2 5/6=3`.
        let toks = split_names(text.trim());
        let Some(first_rule) = toks.iter().position(|t| t.contains('=')) else {
            return Err("recode requires rules such as (1=2) or 1=2".to_string());
        };
        let var_names = toks[..first_rule].to_vec();
        let mut rules = Vec::new();
        for tok in &toks[first_rule..] {
            rules.push(parse_single_recode_rule(tok)?);
        }
        return Ok((var_names, rules));
    };
    let var_names = split_names(text[..first_paren].trim());
    let rules_str = &text[first_paren..];

    let mut rules = Vec::new();
    let mut depth = 0usize;
    let mut start = None;
    for (i, ch) in rules_str.char_indices() {
        if ch == '(' {
            if depth == 0 {
                start = Some(i + 1);
            }
            depth += 1;
        } else if ch == ')' {
            depth = depth.saturating_sub(1);
            if depth == 0 {
                if let Some(s) = start.take() {
                    rules.push(parse_single_recode_rule(rules_str[s..i].trim())?);
                }
            }
        }
    }
    Ok((var_names, rules))
}

pub(super) fn parse_single_recode_rule(rule: &str) -> Result<RecodeRule, String> {
    let eq = rule
        .find('=')
        .ok_or_else(|| format!("invalid recode rule (missing '='): ({rule})"))?;
    let lhs = rule[..eq].trim();
    let rhs_raw = rule[eq + 1..].trim();
    // Ignore optional trailing value label in quotes on RHS.
    let (rhs_tok, _) = split_word(rhs_raw);
    let target = if rhs_tok == "." {
        Cell::Missing
    } else if rhs_tok.len() == 2
        && rhs_tok.starts_with('.')
        && rhs_tok.as_bytes()[1].is_ascii_lowercase()
    {
        evaluate(rhs_tok, &EvalEnv::scalar("", Path::new(".")))
            .map_err(|_| format!("invalid recode target '{rhs_tok}'"))?
    } else {
        let num = rhs_tok
            .parse::<f64>()
            .map_err(|_| format!("invalid recode target '{rhs_tok}'"))?;
        Cell::Number(num)
    };

    let mut matchers = Vec::new();
    for tok in lhs.split_whitespace() {
        let lower = tok.to_ascii_lowercase();
        if lower == "missing" || lower == "miss" || lower == "." {
            matchers.push(RecodeMatcher::Missing);
        } else if lower == "nonmissing" || lower == "nonmiss" {
            matchers.push(RecodeMatcher::NonMissing);
        } else if lower == "else" {
            matchers.push(RecodeMatcher::Else);
        } else if let Some(slash) = tok.find('/') {
            let lo_str = tok[..slash].trim().to_ascii_lowercase();
            let hi_str = tok[slash + 1..].trim().to_ascii_lowercase();
            let lo = if lo_str == "min" {
                f64::NEG_INFINITY
            } else {
                lo_str
                    .parse::<f64>()
                    .map_err(|_| format!("invalid recode bound '{lo_str}'"))?
            };
            let hi = if hi_str == "max" {
                f64::INFINITY
            } else {
                hi_str
                    .parse::<f64>()
                    .map_err(|_| format!("invalid recode bound '{hi_str}'"))?
            };
            matchers.push(RecodeMatcher::Range(lo, hi));
        } else {
            let val = tok
                .parse::<f64>()
                .map_err(|_| format!("invalid recode value '{tok}'"))?;
            matchers.push(RecodeMatcher::Value(val));
        }
    }
    Ok(RecodeRule { matchers, target })
}

pub(super) fn apply_recode_rules(cell: &Cell, rules: &[RecodeRule]) -> Cell {
    for rule in rules {
        let matched = rule.matchers.iter().any(|m| match m {
            RecodeMatcher::Value(v) => cell.as_number().is_some_and(|n| (n - *v).abs() == 0.0),
            RecodeMatcher::Range(lo, hi) => cell.as_number().is_some_and(|n| n >= *lo && n <= *hi),
            RecodeMatcher::Missing => cell.is_missing(),
            RecodeMatcher::NonMissing => !cell.is_missing(),
            RecodeMatcher::Else => true,
        });
        if matched {
            return rule.target.clone();
        }
    }
    cell.clone()
}

pub(super) fn is_program_define_line(line: &str) -> bool {
    let (first, rest) = split_word(line.trim());
    if !matches!(
        first.to_ascii_lowercase().as_str(),
        "program" | "progra" | "progr" | "prog" | "pro" | "pr"
    ) {
        return false;
    }
    let (second, _) = split_word(rest.trim());
    // Stata subcommands `drop`/`dir`/`list` are strictly lowercase; capitalized
    // names such as `program Drop` define a program named `Drop`.
    !second.is_empty() && !matches!(second, "drop" | "dir" | "list" | "l")
}

/// Strip leading macro/prefix tokens (e.g. `` `quiet_prefix' ``, `` `qui' cap ``)
/// before a `{`-terminated block opener (`foreach`, `forvalues`, `while`, `if`, `frame`, or `{`).
pub(super) fn strip_macro_prefix_before_block(line: &str) -> Option<(String, String)> {
    let trimmed = line.trim();
    if !trimmed.ends_with('{') {
        return None;
    }
    let mut cur = trimmed;
    let mut prefix_tokens: Vec<&str> = Vec::new();
    let mut saw_macro = false;
    loop {
        let (tok, rest) = split_word(cur);
        if tok.is_empty() {
            break;
        }
        let is_macro = (tok.starts_with('`') && tok.ends_with('\''))
            || tok.starts_with('$');
        let is_prefix_kw = matches!(
            tok.to_ascii_lowercase().as_str(),
            "cap" | "capt" | "captu" | "captur" | "capture"
                | "qui" | "quie" | "quiet" | "quietl" | "quietly"
                | "n" | "no" | "noi" | "nois" | "noisi" | "noisil" | "noisily"
        );
        if is_macro {
            saw_macro = true;
            prefix_tokens.push(tok);
            cur = rest.trim_start();
            continue;
        }
        if saw_macro && is_prefix_kw {
            prefix_tokens.push(tok);
            cur = rest.trim_start();
            continue;
        }
        break;
    }
    if !saw_macro || cur.is_empty() {
        return None;
    }
    let is_block = cur == "{"
        || cur.starts_with("foreach ")
        || strip_forvalues_prefix(cur).is_some()
        || cur.starts_with("while ")
        || strip_if_prefix(cur).is_some()
        || cur.starts_with("frame ");
    if is_block {
        Some((prefix_tokens.join(" "), cur.to_string()))
    } else {
        None
    }
}

pub(super) fn split_single_line_if(line: &str) -> Option<(String, String)> {
    let trimmed = line.trim();
    let rest = strip_if_prefix(trimmed)?.trim();
    let bytes = rest.as_bytes();
    let len = bytes.len();
    let mut i = 0usize;
    let mut expect_operand = true;
    let mut saw_operand = false;

    while i < len {
        while i < len && bytes[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= len {
            return None;
        }
        if !expect_operand {
            // Check two-character binary operators first.
            let two = if i + 2 <= len { &rest[i..i + 2] } else { "" };
            if matches!(two, "==" | "!=" | "~=" | "<=" | ">=") {
                i += 2;
                expect_operand = true;
                continue;
            }
            if matches!(
                bytes[i],
                b'<' | b'>' | b'&' | b'|' | b'+' | b'-' | b'*' | b'/' | b'^'
            ) {
                i += 1;
                expect_operand = true;
                continue;
            }
            if saw_operand {
                let cond = rest[..i].trim().to_string();
                let mut cmd = rest[i..].trim();
                if cmd.starts_with('{') && cmd.ends_with('}') && cmd.len() >= 2 {
                    cmd = cmd[1..cmd.len() - 1].trim();
                }
                if !cond.is_empty() && !cmd.is_empty() {
                    return Some((cond, cmd.to_string()));
                }
            }
            return None;
        }

        // expect_operand == true
        if matches!(bytes[i], b'!' | b'~' | b'+' | b'-') {
            i += 1;
            continue;
        }
        if bytes[i] == b'(' {
            i = skip_balanced_delims(bytes, i, b'(', b')')?;
            saw_operand = true;
            expect_operand = false;
            continue;
        }
        if bytes[i] == b'`' && i + 1 < len && bytes[i + 1] == b'"' {
            i = skip_compound_quote(bytes, i)?;
            saw_operand = true;
            expect_operand = false;
            continue;
        }
        if bytes[i] == b'"' {
            i += 1;
            while i < len && bytes[i] != b'"' {
                i += 1;
            }
            if i >= len {
                return None;
            }
            i += 1;
            saw_operand = true;
            expect_operand = false;
            continue;
        }
        if bytes[i] == b'`' {
            i = skip_macro_ref(bytes, i)?;
            // Macro could be immediately followed by more of the same operand (e.g. `a'==1 or `a'b)
            while i < len && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_' || bytes[i] == b'`') {
                if bytes[i] == b'`' {
                    i = skip_macro_ref(bytes, i)?;
                } else {
                    i += 1;
                }
            }
            while i < len && (bytes[i] == b'(' || bytes[i] == b'[') {
                if bytes[i] == b'(' {
                    i = skip_balanced_delims(bytes, i, b'(', b')')?;
                } else {
                    i = skip_balanced_delims(bytes, i, b'[', b']')?;
                }
            }
            saw_operand = true;
            expect_operand = false;
            continue;
        }
        // Identifier, number, global macro (`$x` or `${x}`), or function call
        let start = i;
        while i < len {
            if bytes[i] == b'$' && i + 1 < len && bytes[i + 1] == b'{' {
                i = skip_balanced_delims(bytes, i + 1, b'{', b'}')?;
            } else if bytes[i].is_ascii_alphanumeric() || matches!(bytes[i], b'_' | b'.' | b'$') {
                i += 1;
            } else {
                break;
            }
        }
        if i == start {
            return None;
        }
        // Consume call parens or subscript brackets attached to identifier (e.g. r(N), _b[x], substr(...))
        while i < len && (bytes[i] == b'(' || bytes[i] == b'[') {
            if bytes[i] == b'(' {
                i = skip_balanced_delims(bytes, i, b'(', b')')?;
            } else {
                i = skip_balanced_delims(bytes, i, b'[', b']')?;
            }
        }
        saw_operand = true;
        expect_operand = false;
    }
    None
}

pub(super) fn skip_compound_quote(bytes: &[u8], start: usize) -> Option<usize> {
    let mut i = start + 2;
    let mut depth = 1usize;
    while i < bytes.len() {
        if bytes[i] == b'`' && i + 1 < bytes.len() && bytes[i + 1] == b'"' {
            depth += 1;
            i += 2;
        } else if bytes[i] == b'"' && i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
            depth -= 1;
            i += 2;
            if depth == 0 {
                return Some(i);
            }
        } else {
            i += 1;
        }
    }
    None
}

pub(super) fn skip_macro_ref(bytes: &[u8], start: usize) -> Option<usize> {
    let mut i = start + 1;
    let mut depth = 1usize;
    while i < bytes.len() {
        if bytes[i] == b'`' {
            depth += 1;
        } else if bytes[i] == b'\'' {
            depth -= 1;
            if depth == 0 {
                return Some(i + 1);
            }
        }
        i += 1;
    }
    None
}

pub(super) fn skip_balanced_delims(bytes: &[u8], start: usize, open: u8, close: u8) -> Option<usize> {
    let mut i = start + 1;
    let mut depth = 1usize;
    while i < bytes.len() {
        if bytes[i] == b'`' && i + 1 < bytes.len() && bytes[i + 1] == b'"' {
            i = skip_compound_quote(bytes, i)?;
            continue;
        }
        if bytes[i] == b'"' {
            i += 1;
            while i < bytes.len() && bytes[i] != b'"' {
                i += 1;
            }
            if i >= bytes.len() {
                return None;
            }
            i += 1;
            continue;
        }
        if bytes[i] == open {
            depth += 1;
        } else if bytes[i] == close {
            depth -= 1;
            if depth == 0 {
                return Some(i + 1);
            }
        }
        i += 1;
    }
    None
}

pub(super) fn parse_program_define_header(
    line: &str,
) -> Result<(String, bool, bool, bool, bool), String> {
    let (_, after_prog) = split_word(line.trim());
    let (main, options) = split_comma(after_prog.trim());
    let (first, after_first) = split_word(main.trim());
    let name = if first.eq_ignore_ascii_case("define") || first.eq_ignore_ascii_case("def") {
        split_word(after_first.trim()).0
    } else {
        first
    };
    if name.is_empty() {
        return Err(format!("program define requires a name: {line}"));
    }
    let opts = split_option_tokens(options);
    let rclass = opts.iter().any(|opt| opt.eq_ignore_ascii_case("rclass"));
    let eclass = opts.iter().any(|opt| opt.eq_ignore_ascii_case("eclass"));
    let sclass = opts.iter().any(|opt| opt.eq_ignore_ascii_case("sclass"));
    let sortpreserve = opts.iter().any(|opt| {
        let low = opt.to_ascii_lowercase();
        low.len() >= 4 && "sortpreserve".starts_with(&low)
    });
    Ok((name.to_string(), rclass, eclass, sclass, sortpreserve))
}

pub(super) fn split_weight_clause(main: &str) -> Result<(String, Option<(WeightKind, String)>), String> {
    let mut search_from = 0usize;
    while let Some(rel_open) = main[search_from..].find('[') {
        let open = search_from + rel_open;
        let Some(rel_close) = main[open..].find(']') else {
            break;
        };
        let close = open + rel_close;
        let inside = main[open + 1..close].trim();
        if inside.is_empty() {
            let rest = format!("{} {}", main[..open].trim(), main[close + 1..].trim());
            return Ok((rest.trim().to_string(), None));
        }
        if let Some(eq) = inside.find('=') {
            let wtype = inside[..eq].trim().to_ascii_lowercase();
            let wvar = inside[eq + 1..].trim();
            let kind = match wtype.as_str() {
                "aw" | "aweight" | "w" | "weight" => Some(WeightKind::AWeight),
                "fw" | "fweight" => Some(WeightKind::FWeight),
                "pw" | "pweight" => Some(WeightKind::PWeight),
                "iw" | "iweight" => Some(WeightKind::IWeight),
                _ => None,
            };
            if let Some(k) = kind {
                if wvar.is_empty() {
                    return Err("weight clause requires a variable name".to_string());
                }
                let rest = format!("{} {}", main[..open].trim(), main[close + 1..].trim());
                return Ok((rest.trim().to_string(), Some((k, wvar.to_string()))));
            }
        }
        search_from = close + 1;
    }
    Ok((main.to_string(), None))
}

pub(super) struct SyntaxOptSpec {
    pub(super) full_lower: String,
    pub(super) local_name: String,
    pub(super) min_abbrev: usize,
    pub(super) arg_kind: Option<String>,
    pub(super) default: Option<String>,
    pub(super) required: bool,
}

pub(super) fn parse_prefix_block_opener(line: &str) -> Option<(bool, Option<bool>)> {
    let before_brace = line.strip_suffix('{')?.trim();
    if before_brace.is_empty() {
        return None;
    }
    let mut capture = false;
    let mut quiet: Option<bool> = None;
    for tok in before_brace.split_whitespace() {
        let lower = tok.trim_end_matches(':').to_ascii_lowercase();
        match lower.as_str() {
            "capture" | "captur" | "captu" | "capt" | "cap" => capture = true,
            "quietly" | "quietl" | "quiet" | "quie" | "qui" => quiet = Some(true),
            "noisily" | "noisil" | "noisi" | "nois" | "noi" | "no" | "n" => quiet = Some(false),
            "nobreak" | "break" => {}
            _ => return None,
        }
    }
    Some((capture, quiet))
}

fn parse_dyngen_opener(line: &str) -> Option<Option<String>> {
    let t = line.trim();
    if !t.ends_with('{') {
        return None;
    }
    if t.eq_ignore_ascii_case("dyngen {") || strip_prefix_word(t, "dyngen").is_some() {
        return Some(None);
    }
    if let Some(colon) = find_top_level_char(t, ':') {
        let lhs = t[..colon].trim();
        let rhs = t[colon + 1..].trim();
        let (first, _) = split_word(lhs);
        if matches!(
            first.to_ascii_lowercase().as_str(),
            "by" | "bys" | "byso" | "bysor" | "bysort"
        ) && (rhs.eq_ignore_ascii_case("dyngen {") || strip_prefix_word(rhs, "dyngen").is_some())
        {
            return Some(Some(lhs.to_string()));
        }
    }
    None
}

pub(super) fn strip_prefix_before_block(line: &str) -> Option<(bool, Option<bool>, String)> {
    let mut capture = false;
    let mut quiet: Option<bool> = None;
    let mut rest = line.trim();
    let mut saw_prefix = false;
    loop {
        let (word, after) = split_word(rest);
        let lower = word.trim_end_matches(':').to_ascii_lowercase();
        match lower.as_str() {
            "capture" | "captur" | "captu" | "capt" | "cap" => {
                capture = true;
                saw_prefix = true;
                rest = after.trim();
            }
            "quietly" | "quietl" | "quiet" | "quie" | "qui" => {
                quiet = Some(true);
                saw_prefix = true;
                rest = after.trim();
            }
            "noisily" | "noisil" | "noisi" | "nois" | "noi" | "no" | "n" => {
                quiet = Some(false);
                saw_prefix = true;
                rest = after.trim();
            }
            "nobreak" | "break" => {
                saw_prefix = true;
                rest = after.trim();
            }
            _ => break,
        }
    }
    if saw_prefix
        && (strip_if_prefix(rest).is_some()
            || rest.starts_with("foreach ")
            || strip_forvalues_prefix(rest).is_some()
            || rest.starts_with("while ")
            || parse_dyngen_opener(rest).is_some())
    {
        Some((capture, quiet, rest.to_string()))
    } else {
        None
    }
}

pub(super) fn split_syntax_tokens(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut bracket_depth = 0usize;
    let mut paren_depth = 0usize;
    for ch in s.chars() {
        match ch {
            '[' => {
                bracket_depth += 1;
                cur.push(ch);
            }
            ']' => {
                bracket_depth = bracket_depth.saturating_sub(1);
                cur.push(ch);
            }
            '(' => {
                paren_depth += 1;
                cur.push(ch);
            }
            ')' => {
                paren_depth = paren_depth.saturating_sub(1);
                cur.push(ch);
            }
            c if c.is_whitespace() && bracket_depth == 0 && paren_depth == 0 => {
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

pub(super) fn parse_syntax_option_specs(
    spec_opts: &str,
    starts_optional: bool,
) -> Result<(Vec<SyntaxOptSpec>, bool), String> {
    // Strip outer [...] if the whole options section is wrapped, and track required vs optional.
    let mut out = Vec::new();
    let mut allow_star = false;
    let mut required = !starts_optional;
    let chars: Vec<char> = spec_opts.chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        if chars[i] == '[' {
            required = false;
            i += 1;
            continue;
        }
        if chars[i] == ']' {
            required = true;
            i += 1;
            continue;
        }
        let start = i;
        let mut paren = 0usize;
        while i < chars.len() {
            let c = chars[i];
            if c == '(' {
                paren += 1;
            } else if c == ')' {
                paren = paren.saturating_sub(1);
            } else if paren == 0 && (c.is_whitespace() || c == '[' || c == ']') {
                break;
            }
            i += 1;
        }
        let tok: String = chars[start..i].iter().collect();
        if tok.is_empty() {
            continue;
        }
        if tok == "*" {
            allow_star = true;
            continue;
        }
        let (name_raw, arg_kind, default) = if let Some(open) = tok.find('(') {
            if !tok.ends_with(')') {
                return Err(format!("unclosed '(' in syntax option: {tok}"));
            }
            let inner = tok[open + 1..tok.len() - 1].trim();
            let (kind, rest) = split_word(inner);
            let kind_lower = kind.to_ascii_lowercase();
            let rest_trimmed = rest.trim();
            let def = if kind_lower == "cilevel" {
                Some(if rest_trimmed.is_empty() {
                    "95".to_string()
                } else {
                    strip_quotes(rest_trimmed).to_string()
                })
            } else if rest_trimmed.is_empty() {
                None
            } else if matches!(kind_lower.as_str(), "real" | "integer" | "int")
                || (matches!(kind_lower.as_str(), "string" | "str")
                    && !rest_trimmed.eq_ignore_ascii_case("asis"))
            {
                Some(strip_quotes(rest_trimmed).to_string())
            } else {
                None
            };
            let is_str_asis = matches!(kind_lower.as_str(), "string" | "str")
                && rest_trimmed.eq_ignore_ascii_case("asis");
            let has_fv_ts = matches!(kind_lower.as_str(), "varlist" | "varname")
                && rest_trimmed.split_whitespace().any(|w| {
                    let wl = w.to_ascii_lowercase();
                    wl == "fv" || wl == "ts"
                });
            let is_numlist_sort = kind_lower == "numlist"
                && rest_trimmed
                    .split_whitespace()
                    .any(|w| w.eq_ignore_ascii_case("sort"));
            let is_numlist_miss = kind_lower == "numlist"
                && rest_trimmed.split_whitespace().any(|w| {
                    let wl = w.to_ascii_lowercase();
                    matches!(
                        wl.as_str(),
                        "miss" | "missi" | "missin" | "missing" | "missingo" | "missingok" | "missingoka" | "missingokay"
                    )
                });
            let eff_kind = if is_str_asis {
                "string_asis".to_string()
            } else if has_fv_ts {
                format!("{kind_lower}_fv")
            } else if is_numlist_miss && is_numlist_sort {
                "numlist_miss_sort".to_string()
            } else if is_numlist_miss {
                "numlist_miss".to_string()
            } else if is_numlist_sort {
                "numlist_sort".to_string()
            } else {
                kind_lower
            };
            (&tok[..open], Some(eff_kind), def)
        } else {
            (tok.as_str(), None, None)
        };
        let full_lower = name_raw.to_ascii_lowercase();
        let (local_name, min_abbrev) = if arg_kind.is_none()
            && name_raw.starts_with("no")
            && name_raw.len() > 2
        {
            let upper_after = name_raw[2..]
                .chars()
                .take_while(|c| c.is_ascii_uppercase())
                .count();
            let (lname, min_a) = if upper_after > 0 {
                (full_lower[2..].to_string(), 2 + upper_after)
            } else {
                (name_raw[2..].to_string(), full_lower.len())
            };
            (lname, min_a)
        } else {
            let lead_us = name_raw.chars().take_while(|&c| c == '_').count();
            let upper_after_us = name_raw[lead_us..]
                .chars()
                .take_while(|c| c.is_ascii_uppercase())
                .count();
            let (lname, min_a) = if upper_after_us > 0 {
                (full_lower.clone(), lead_us + upper_after_us)
            } else {
                // Stata [P] syntax: option names whose first letter is lowercase preserve exact
                // case in the generated local macro (e.g. `minT0(integer 5)` -> `` `minT0' ``).
                (name_raw.to_string(), full_lower.len())
            };
            (lname, min_a)
        };
        out.push(SyntaxOptSpec {
            full_lower,
            local_name,
            min_abbrev,
            arg_kind,
            default,
            required,
        });
    }
    Ok((out, allow_star))
}

pub(super) fn find_param_index(param_names: &[String], name: &str) -> Result<usize, String> {
    let cleaned = name
        .strip_prefix("_b[")
        .and_then(|s| s.strip_suffix(']'))
        .unwrap_or(name)
        .trim();
    // Normalize Stata `[eq]var` syntax into `eq:var`, and allow `/name` and `name:_cons`
    // to match each other since estimators may store ancillary/cutpoint parameters either way.
    let normalized = if let Some(rest) = cleaned.strip_prefix('[') {
        if let Some(close) = rest.find(']') {
            let eq = rest[..close].trim();
            let raw_var = rest[close + 1..].trim().trim_start_matches(':').trim();
            let var = raw_var
                .strip_prefix("_b[")
                .and_then(|s| s.strip_suffix(']'))
                .unwrap_or(raw_var)
                .trim();
            if !eq.is_empty() && !var.is_empty() {
                Some(format!("{eq}:{var}"))
            } else if !eq.is_empty() {
                Some(eq.to_string())
            } else {
                None
            }
        } else {
            None
        }
    } else {
        None
    };
    let target = normalized.as_deref().unwrap_or(cleaned);
    let alt_target = if let Some(eq) = target.strip_prefix('/') {
        let eq = eq.trim();
        (!eq.is_empty() && !eq.contains(':') && !eq.contains('#')).then(|| format!("{eq}:_cons"))
    } else if let Some((eq, var)) = target.split_once(':') {
        let eq = eq.trim();
        let var = var.trim();
        (!eq.is_empty() && var.eq_ignore_ascii_case("_cons")).then(|| format!("/{eq}"))
    } else {
        None
    };
    let canon_factor = |s: &str| -> String {
        let st = s.trim();
        let (eq_opt, body) = if let Some((e, b)) = st.split_once(':') {
            (Some(e.trim().to_ascii_lowercase()), b.trim())
        } else if st.starts_with('/') {
            if let Some((e, b)) = st.split_once('#') {
                (Some(e.trim().to_ascii_lowercase()), b.trim())
            } else {
                (None, st)
            }
        } else {
            (None, st)
        };
        let mut parts: Vec<String> = body
            .split('#')
            .map(|part| {
                let p = part.trim();
                if let Some((op, v)) = p.split_once('.') {
                    let ol = op.to_ascii_lowercase();
                    if let Some(num) = ol.strip_suffix("bn").or_else(|| ol.strip_suffix('b')).or_else(|| ol.strip_suffix('o')) {
                        if !num.is_empty() && num.parse::<f64>().is_ok() {
                            return format!("{num}.{}", v.to_ascii_lowercase());
                        }
                    }
                    // Normalize `l1.` <-> `l.`, `d1.` <-> `d.`, `f1.` <-> `f.`, `s1.` <-> `s.`.
                    match ol.as_str() {
                        "l1" => return format!("l.{}", v.to_ascii_lowercase()),
                        "d1" => return format!("d.{}", v.to_ascii_lowercase()),
                        "f1" => return format!("f.{}", v.to_ascii_lowercase()),
                        "s1" => return format!("s.{}", v.to_ascii_lowercase()),
                        _ => {}
                    }
                }
                p.to_ascii_lowercase()
            })
            .collect();
        parts.sort();
        let joined = parts.join("#");
        if let Some(eq) = eq_opt {
            format!("{eq}:{joined}")
        } else {
            joined
        }
    };
    let target_canon = canon_factor(target);
    if let Some(pos) = param_names
        .iter()
        .position(|p| p.eq_ignore_ascii_case(target) || canon_factor(p) == target_canon)
    {
        return Ok(pos);
    }
    if let Some(bare) = target.strip_prefix('/') {
        let bare = bare.trim();
        if let Some(pos) = param_names
            .iter()
            .position(|p| p.eq_ignore_ascii_case(bare))
        {
            return Ok(pos);
        }
    }
    if let Some(alt) = alt_target.as_deref() {
        let alt_canon = canon_factor(alt);
        if let Some(pos) = param_names
            .iter()
            .position(|p| p.eq_ignore_ascii_case(alt) || canon_factor(p) == alt_canon)
        {
            return Ok(pos);
        }
    }
    // Also match `#` interactions regardless of part order and optional `c.` prefix
    // (e.g. `smokes#3.agecat` matching `3.agecat#c.smokes`), preserving equation prefix.
    if target_canon.contains('#') {
        let sorted_eq_parts = |s: &str| -> (Option<String>, Vec<String>) {
            let cf = canon_factor(s);
            let (eq_opt, body) = match cf.split_once(':') {
                Some((e, b)) => (Some(e.to_string()), b),
                None => (None, cf.as_str()),
            };
            let mut v: Vec<String> = body
                .split('#')
                .map(|part| part.strip_prefix("c.").unwrap_or(part).to_string())
                .collect();
            v.sort();
            (eq_opt, v)
        };
        let t_parts = sorted_eq_parts(target);
        if let Some(pos) = param_names
            .iter()
            .position(|p| sorted_eq_parts(p) == t_parts)
        {
            return Ok(pos);
        }
    }
    // If no equation was specified (`1.cc`, `1.cc#1.tv`, `1.south`), match against the
    // bare term name within the first equation (e.g., `thk:1.cc`, `union:1.south`, ERM eq #1).
    if !target.contains(':') {
        let first_eq = param_names.iter().find_map(|p| {
            let (eq, _) = p.split_once(':')?;
            (!eq.is_empty() && !eq.starts_with('/')).then(|| eq.to_string())
        });
        if let Some(feq) = first_eq {
            let t_eq = format!("{feq}:{target}");
            let t_eq_canon = canon_factor(&t_eq);
            if let Some(pos) = param_names
                .iter()
                .position(|p| p.eq_ignore_ascii_case(&t_eq) || canon_factor(p) == t_eq_canon)
            {
                return Ok(pos);
            }
            if target.contains('#') {
                let eq_lc = feq.to_ascii_lowercase();
                let norm_parts = |s: &str| -> Vec<String> {
                    let mut v: Vec<String> = canon_factor(s)
                        .split('#')
                        .map(|part| part.strip_prefix("c.").unwrap_or(part).to_string())
                        .collect();
                    v.sort();
                    v
                };
                let t_parts = norm_parts(target);
                if let Some(pos) = param_names.iter().position(|p| {
                    p.split_once(':').is_some_and(|(pe, pb)| {
                        pe.to_ascii_lowercase() == eq_lc
                            && pb.contains('#')
                            && norm_parts(pb) == t_parts
                    })
                }) {
                    return Ok(pos);
                }
            }
        }
    }
    // Support Stata `var@lvl.overvar` syntax (e.g. `heartatk@1.sex` after `total ..., over(sex)`).
    if let Some((lhs_var, rhs_over)) = target.split_once('@') {
        let lvl = rhs_over
            .split_once('.')
            .map(|(l, _)| l)
            .unwrap_or(rhs_over)
            .trim();
        let eq_lvl = format!("{}:{lvl}", lhs_var.trim());
        if let Some(pos) = param_names
            .iter()
            .position(|p| p.eq_ignore_ascii_case(&eq_lvl) || p.eq_ignore_ascii_case(lvl))
        {
            return Ok(pos);
        }
        // Also try matching `c.var@lvl.overvar`
        let c_pref = format!("c.{target}");
        let c_canon = canon_factor(&c_pref);
        if let Some(pos) = param_names
            .iter()
            .position(|p| p.eq_ignore_ascii_case(&c_pref) || canon_factor(p) == c_canon)
        {
            return Ok(pos);
        }
    }
    // Fall back to unambiguous variable-name abbreviation (e.g. `educ` -> `education`
    // and equation-qualified `price:displ` -> `price:displacement`).
    if let Some((eq_q, bare_q)) = target.split_once(':') {
        if !bare_q.contains('.') && !bare_q.contains('#') {
            let bl = bare_q.to_ascii_lowercase();
            let matches: Vec<usize> = param_names
                .iter()
                .enumerate()
                .filter_map(|(idx, p)| {
                    let (peq, pbare) = p.split_once(':')?;
                    if peq.eq_ignore_ascii_case(eq_q) && pbare.to_ascii_lowercase().starts_with(&bl) {
                        Some(idx)
                    } else {
                        None
                    }
                })
                .collect();
            if matches.len() == 1 {
                return Ok(matches[0]);
            }
        }
    }
    if !target.contains(':') && !target.contains('.') && !target.contains('#') {
        let tl = target.to_ascii_lowercase();
        let matches: Vec<usize> = param_names
            .iter()
            .enumerate()
            .filter_map(|(idx, p)| {
                let bare = p.split_once(':').map(|(_, b)| b).unwrap_or(p.as_str());
                if !bare.starts_with('/')
                    && !bare.contains('.')
                    && !bare.contains('#')
                    && bare.to_ascii_lowercase().starts_with(&tl)
                {
                    Some(idx)
                } else {
                    None
                }
            })
            .collect();
        if matches.len() == 1 {
            return Ok(matches[0]);
        }
    }
    if let Some(bare) = target.strip_prefix('/') {
        let with_colon = format!("/:{bare}");
        if let Some(idx) = param_names.iter().position(|p| p == &with_colon) {
            return Ok(idx);
        }
    }
    Err(format!("parameter '{target}' not found in active estimation"))
}

fn split_top_level_mul_div(expr: &str) -> Vec<(char, String)> {
    let mut parts = Vec::new();
    let mut op = '*';
    let mut cur = String::new();
    let mut bdepth = 0usize;
    let mut pdepth = 0usize;
    for ch in expr.chars() {
        match ch {
            '[' => {
                bdepth += 1;
                cur.push(ch);
            }
            ']' => {
                bdepth = bdepth.saturating_sub(1);
                cur.push(ch);
            }
            '(' => {
                pdepth += 1;
                cur.push(ch);
            }
            ')' => {
                pdepth = pdepth.saturating_sub(1);
                cur.push(ch);
            }
            '*' | '/' if bdepth == 0 && pdepth == 0 => {
                let t = cur.trim();
                if ch == '/' && t.is_empty() {
                    cur.push(ch);
                } else if !t.is_empty() {
                    parts.push((op, t.to_string()));
                    cur.clear();
                    op = ch;
                }
            }
            _ => cur.push(ch),
        }
    }
    let last = cur.trim();
    if !last.is_empty() {
        parts.push((op, last.to_string()));
    }
    parts
}

fn strip_outer_parens(s: &str) -> Option<&str> {
    let t = s.trim();
    if !(t.starts_with('(') && t.ends_with(')')) {
        return None;
    }
    let mut depth = 0usize;
    let chars: Vec<char> = t.chars().collect();
    for (i, &ch) in chars.iter().enumerate() {
        if ch == '(' {
            depth += 1;
        } else if ch == ')' {
            depth = depth.saturating_sub(1);
            if depth == 0 && i + 1 < chars.len() {
                return None;
            }
        }
    }
    Some(t[1..t.len() - 1].trim())
}

pub(super) fn parse_linear_combination(
    expr: &str,
    param_names: &[String],
) -> Result<(Vec<f64>, f64), String> {
    let expr = expr.trim();
    if let Some(inner) = strip_outer_parens(expr) {
        return parse_linear_combination(inner, param_names);
    }
    let mut weights = vec![0.0_f64; param_names.len()];
    let mut constant = 0.0_f64;
    // Split top-level '+' and '-' terms.
    let mut terms: Vec<(f64, String)> = Vec::new();
    let mut sign = 1.0_f64;
    let mut cur = String::new();
    let mut bracket_depth = 0usize;
    let mut paren_depth = 0usize;
    for ch in expr.chars() {
        match ch {
            '[' => {
                bracket_depth += 1;
                cur.push(ch);
            }
            ']' => {
                bracket_depth = bracket_depth.saturating_sub(1);
                cur.push(ch);
            }
            '(' => {
                paren_depth += 1;
                cur.push(ch);
            }
            ')' => {
                paren_depth = paren_depth.saturating_sub(1);
                cur.push(ch);
            }
            '+' | '-' if bracket_depth == 0 && paren_depth == 0 => {
                let t = cur.trim();
                if !t.is_empty() {
                    terms.push((sign, t.to_string()));
                    cur.clear();
                    sign = if ch == '-' { -1.0 } else { 1.0 };
                } else if ch == '-' {
                    sign = -sign;
                }
            }
            _ => cur.push(ch),
        }
    }
    let last = cur.trim();
    if !last.is_empty() {
        terms.push((sign, last.to_string()));
    }
    if terms.is_empty() {
        return Err("empty linear combination".to_string());
    }
    for (sgn, term) in terms {
        if let Ok(num) = term.parse::<f64>() {
            constant += sgn * num;
            continue;
        }
        let factors = split_top_level_mul_div(&term);
        if factors.len() > 1 {
            let mut scale = sgn;
            let mut lin_part: Option<(Vec<f64>, f64)> = None;
            for (op, fac) in factors {
                if let Ok(num) = fac.parse::<f64>() {
                    if op == '/' {
                        if num == 0.0 {
                            return Err("division by zero in linear combination".to_string());
                        }
                        scale /= num;
                    } else {
                        scale *= num;
                    }
                    continue;
                }
                if op == '/' {
                    return Err(crate::errors::rc_err(131, "not possible with test"));
                }
                let sub = parse_linear_combination(&fac, param_names)?;
                if lin_part.is_some() {
                    return Err(format!("nonlinear product in linear combination: {term}"));
                }
                lin_part = Some(sub);
            }
            if let Some((sw, sc)) = lin_part {
                for (w, s) in weights.iter_mut().zip(sw.iter()) {
                    *w += scale * *s;
                }
                constant += scale * sc;
            } else {
                constant += scale;
            }
            continue;
        }
        if let Some(inner) = strip_outer_parens(&term) {
            let (sw, sc) = parse_linear_combination(inner, param_names)?;
            for (w, s) in weights.iter_mut().zip(sw.iter()) {
                *w += sgn * *s;
            }
            constant += sgn * sc;
            continue;
        }
        let idx = find_param_index(param_names, &term)?;
        weights[idx] += sgn;
    }
    Ok((weights, constant))
}

/// Parse single or chained linear equality constraints (e.g. `a=b=c=0` or `a=b=c`).
pub(super) fn parse_test_equations(eq: &str, param_names: &[String]) -> Result<Vec<(Vec<f64>, f64)>, String> {
    let normalized = eq.replace("==", "=");
    let parts: Vec<&str> = normalized.split('=').collect();
    if parts.len() < 2 {
        return Err(format!("test constraint must have '=': {eq}"));
    }
    let mut parsed = Vec::with_capacity(parts.len());
    for part in &parts {
        parsed.push(parse_linear_combination(part.trim(), param_names)?);
    }
    let (ref w0, c0) = parsed[0];
    let mut out = Vec::with_capacity(parsed.len() - 1);
    for (wk, ck) in &parsed[1..] {
        let row: Vec<f64> = w0.iter().zip(wk.iter()).map(|(a, b)| a - b).collect();
        out.push((row, *ck - c0));
    }
    Ok(out)
}

pub(super) fn compute_tabstat_value(stat: &str, cells: &[&Cell]) -> Result<Cell, String> {
    match stat {
        "n" | "count" => compute_collapse_stat("count", cells, None),
        "v" | "variance" => {
            let nums: Vec<f64> = cells.iter().filter_map(|c| c.as_number()).collect();
            if nums.len() <= 1 {
                Ok(Cell::Missing)
            } else {
                let m = nums.iter().sum::<f64>() / nums.len() as f64;
                let v = nums.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (nums.len() - 1) as f64;
                Ok(Cell::Number(v))
            }
        }
        "p25" | "p75" | "p10" | "p90" => {
            let mut nums: Vec<f64> = cells.iter().filter_map(|c| c.as_number()).collect();
            if nums.is_empty() {
                Ok(Cell::Missing)
            } else {
                nums.sort_by(|a, b| a.total_cmp(b));
                let p: f64 = stat[1..].parse().unwrap_or(50.0);
                Ok(Cell::Number(stata_percentile(&nums, p)))
            }
        }
        other => compute_collapse_stat(other, cells, None),
    }
}

pub(super) fn parse_missing_literal(tok: &str) -> Result<Cell, String> {
    let t = tok.trim();
    if t == "." {
        return Ok(Cell::Missing);
    }
    if t.len() == 2 && t.starts_with('.') {
        let ch = t.as_bytes()[1];
        if ch.is_ascii_lowercase() {
            let offset = ch - b'a' + 1;
            let mv = dta::stata::missing_value::MissingValue::try_from(0x65u8 + offset)
                .map_err(|_| format!("invalid missing literal '{t}'"))?;
            return Ok(Cell::from_missing_value(mv));
        }
    }
    Err(format!("invalid missing value literal '{t}'"))
}

pub(super) fn parse_mvdecode_rules(spec: &str) -> Result<Vec<(f64, Cell)>, String> {
    let mut rules = Vec::new();
    for part in spec.split('\\') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        let (lhs, target_mv) = if let Some(eq) = part.find('=') {
            (part[..eq].trim(), parse_missing_literal(part[eq + 1..].trim())?)
        } else {
            (part, Cell::Missing)
        };
        for tok in lhs.split_whitespace() {
            let val = tok
                .parse::<f64>()
                .map_err(|_| format!("invalid mvdecode value '{tok}'"))?;
            rules.push((val, target_mv.clone()));
        }
    }
    Ok(rules)
}

pub(super) fn parse_mvencode_rules(spec: &str) -> Result<Vec<(Option<Cell>, f64)>, String> {
    let mut rules = Vec::new();
    for part in spec.split('\\') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        if let Some(eq) = part.find('=') {
            let lhs = part[..eq].trim();
            let rhs = part[eq + 1..].trim();
            let target = rhs
                .parse::<f64>()
                .map_err(|_| format!("invalid mvencode target '{rhs}'"))?;
            let matcher = if lhs.eq_ignore_ascii_case("else") {
                None
            } else {
                Some(parse_missing_literal(lhs)?)
            };
            rules.push((matcher, target));
        } else {
            let target = part
                .parse::<f64>()
                .map_err(|_| format!("invalid mvencode target '{part}'"))?;
            rules.push((None, target));
        }
    }
    Ok(rules)
}

pub(super) fn stata_percentile(sorted: &[f64], p: f64) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return f64::NAN;
    }
    let target = (n as f64) * p / 100.0;
    let i = (target.floor() as usize + 1).min(n);
    if i > 1 && (((i - 1) as f64) - target).abs() < 1e-12 {
        (sorted[i - 2] + sorted[i - 1]) / 2.0
    } else {
        sorted[i - 1]
    }
}

pub(super) fn parse_delimited_records(content: &str, sep: char) -> Vec<Vec<String>> {
    parse_delimited_records_opts(content, sep, false)
}

pub(super) fn parse_delimited_records_opts(
    content: &str,
    sep: char,
    collapse: bool,
) -> Vec<Vec<String>> {
    // RFC-4180 stream parser: supports quoted fields containing embedded newlines and `""` escapes.
    let chars: Vec<char> = content.chars().collect();
    let n = chars.len();
    let mut rows: Vec<Vec<String>> = Vec::new();
    let mut fields: Vec<String> = Vec::new();
    let mut current = String::new();
    let mut in_quotes = false;
    let mut i = 0usize;

    while i < n {
        let ch = chars[i];
        if in_quotes {
            if ch == '"' {
                if chars.get(i + 1) == Some(&'"') {
                    current.push('"');
                    i += 2;
                } else {
                    in_quotes = false;
                    i += 1;
                }
            } else if ch == '\r' && chars.get(i + 1) == Some(&'\n') {
                // Stata [D] import delimited normalizes CRLF inside quoted fields to CR.
                current.push('\r');
                i += 2;
            } else {
                current.push(ch);
                i += 1;
            }
        } else if ch == '"' {
            if !current.is_empty() {
                current.push('"');
            }
            in_quotes = true;
            i += 1;
        } else if ch == sep {
            if collapse {
                if !current.is_empty() {
                    fields.push(std::mem::take(&mut current));
                }
                while chars.get(i) == Some(&sep) {
                    i += 1;
                }
            } else {
                fields.push(std::mem::take(&mut current));
                i += 1;
            }
        } else if ch == '\r' || ch == '\n' {
            if ch == '\r' && chars.get(i + 1) == Some(&'\n') {
                i += 2;
            } else {
                i += 1;
            }
            if !fields.is_empty() || !current.is_empty() {
                if !collapse || !current.is_empty() {
                    fields.push(std::mem::take(&mut current));
                }
                rows.push(std::mem::take(&mut fields));
            }
        } else {
            current.push(ch);
            i += 1;
        }
    }
    if !fields.is_empty() || !current.is_empty() {
        if !collapse || !current.is_empty() {
            fields.push(current);
        }
        rows.push(fields);
    }
    rows
}

pub(super) fn sanitize_var_names(headers: &[String]) -> Vec<String> {
    let mut used = std::collections::HashSet::new();
    let mut out = Vec::with_capacity(headers.len());
    for (idx, raw) in headers.iter().enumerate() {
        let mut clean: String = raw
            .trim()
            .chars()
            .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
            .map(|c| c.to_ascii_lowercase())
            .collect();
        if clean.is_empty() || clean.chars().next().is_some_and(|c| c.is_ascii_digit()) {
            clean = format!("v{}", idx + 1);
        }
        if clean.len() > 32 {
            clean.truncate(32);
        }
        let mut candidate = clean.clone();
        let mut suffix = 1usize;
        while !used.insert(candidate.clone()) {
            suffix += 1;
            candidate = format!("{clean}_{suffix}");
        }
        out.push(candidate);
    }
    out
}

pub(super) fn escape_delimited(field: &str, sep: char) -> String {
    if field.contains(sep) || field.contains('"') || field.contains('\n') || field.contains('\r') {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

pub(super) fn storage_type_label(t: VariableType) -> String {
    match t {
        VariableType::Byte => "byte".to_string(),
        VariableType::Int => "int".to_string(),
        VariableType::Long => "long".to_string(),
        VariableType::Float => "float".to_string(),
        VariableType::Double => "double".to_string(),
        VariableType::FixedString(w) => format!("str{w}"),
        VariableType::LongString => "strL".to_string(),
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub(super) enum KeyVal {
    Missing,
    ExtendedMissing(u8),
    Number(u64),
    String(String),
}

impl KeyVal {
    pub(super) fn from_cell(cell: &Cell) -> Self {
        match cell {
            Cell::Missing => KeyVal::Missing,
            Cell::ExtendedMissing(v) => KeyVal::ExtendedMissing(v.code()),
            Cell::Number(v) => {
                let normalized = if *v == 0.0 { 0.0 } else { *v };
                KeyVal::Number(normalized.to_bits())
            }
            Cell::String(s) => KeyVal::String(s.clone()),
        }
    }
}

pub(super) fn is_string_type(t: VariableType) -> bool {
    matches!(t, VariableType::FixedString(_) | VariableType::LongString)
}

pub(super) fn default_missing_cell(t: VariableType) -> Cell {
    if is_string_type(t) {
        Cell::String(String::new())
    } else {
        Cell::Missing
    }
}

pub(super) fn promote_storage_type(
    master: VariableType,
    using: VariableType,
    force: bool,
) -> Result<VariableType, String> {
    if master == using {
        return Ok(master);
    }
    match (master, using) {
        (VariableType::FixedString(w1), VariableType::FixedString(w2)) => {
            Ok(VariableType::FixedString(w1.max(w2)))
        }
        (a, b) if !is_string_type(a) && !is_string_type(b) => {
            use VariableType::*;
            let promoted = match (a, b) {
                (Double, _) | (_, Double) => Double,
                (Long, Float) | (Float, Long) => Double,
                (Float, _) | (_, Float) => Float,
                (Long, _) | (_, Long) => Long,
                (Int, _) | (_, Int) => Int,
                _ => Byte,
            };
            Ok(promoted)
        }
        _ if force => Ok(master),
        _ => Err("type mismatch between master and using variables (specify , force)".to_string()),
    }
}

pub(super) fn split_quoted_tokens(text: &str) -> Vec<String> {
    let chars: Vec<char> = text.chars().collect();
    let mut tokens = Vec::new();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        // Compound double-quoted token: `"..."'
        if chars[i] == '`' && chars.get(i + 1) == Some(&'"') {
            i += 2;
            let mut buf = String::new();
            let mut depth = 1usize;
            while i < chars.len() {
                if chars[i] == '`' && chars.get(i + 1) == Some(&'"') {
                    depth += 1;
                    buf.push('`');
                    buf.push('"');
                    i += 2;
                } else if chars[i] == '"' && chars.get(i + 1) == Some(&'\'') {
                    depth -= 1;
                    i += 2;
                    if depth == 0 {
                        break;
                    }
                    buf.push('"');
                    buf.push('\'');
                } else {
                    buf.push(chars[i]);
                    i += 1;
                }
            }
            tokens.push(buf);
            continue;
        }
        // Regular double-quoted token: "..." (only if a closing quote exists)
        if chars[i] == '"' && chars[i + 1..].contains(&'"') {
            i += 1;
            let mut buf = String::new();
            while i < chars.len() && chars[i] != '"' {
                buf.push(chars[i]);
                i += 1;
            }
            if i < chars.len() && chars[i] == '"' {
                i += 1;
            }
            tokens.push(buf);
            continue;
        }
        // Unquoted token
        let mut buf = String::new();
        while i < chars.len() && !chars[i].is_whitespace() {
            if chars[i] == '"' && chars[i + 1..].contains(&'"') {
                i += 1;
                while i < chars.len() && chars[i] != '"' {
                    buf.push(chars[i]);
                    i += 1;
                }
                if i < chars.len() && chars[i] == '"' {
                    i += 1;
                }
            } else {
                buf.push(chars[i]);
                i += 1;
            }
        }
        tokens.push(buf);
    }
    tokens
}

pub(crate) fn split_option_tokens(options: &str) -> Vec<String> {
    let chars: Vec<char> = options.chars().collect();
    let mut tokens = Vec::new();
    let mut current = String::new();
    let mut paren_depth = 0usize;
    let mut in_quotes = false;
    let mut compound_depth = 0usize;
    let mut i = 0usize;
    while i < chars.len() {
        let ch = chars[i];
        if !in_quotes && ch == '`' && chars.get(i + 1) == Some(&'"') {
            compound_depth += 1;
            current.push('`');
            current.push('"');
            i += 2;
            continue;
        }
        if compound_depth > 0 && ch == '"' && chars.get(i + 1) == Some(&'\'') {
            compound_depth -= 1;
            current.push('"');
            current.push('\'');
            i += 2;
            continue;
        }
        if compound_depth == 0 && ch == '"' {
            in_quotes = !in_quotes;
            current.push(ch);
            i += 1;
            continue;
        }
        if compound_depth == 0 && !in_quotes {
            if ch == '(' {
                paren_depth += 1;
                current.push(ch);
            } else if ch == ')' {
                paren_depth = paren_depth.saturating_sub(1);
                current.push(ch);
                if paren_depth == 0
                    && chars
                        .get(i + 1)
                        .is_some_and(|nc| nc.is_ascii_alphanumeric() || *nc == '_')
                {
                    tokens.push(std::mem::take(&mut current));
                }
            } else if paren_depth == 0 && (ch.is_whitespace() || ch == ',') {
                if !current.is_empty() {
                    tokens.push(std::mem::take(&mut current));
                }
            } else {
                current.push(ch);
            }
        } else {
            current.push(ch);
        }
        i += 1;
    }
    if !current.is_empty() {
        tokens.push(current);
    }
    // Rejoin `opt (arg)` where a space separates option name and its parenthesized argument
    let mut merged: Vec<String> = Vec::with_capacity(tokens.len());
    for tok in tokens {
        if tok.starts_with('(') {
            if let Some(prev) = merged.last_mut() {
                if !prev.contains('(') {
                    prev.push_str(&tok);
                    continue;
                }
            }
        }
        merged.push(tok);
    }
    merged
}

pub(crate) fn parse_paren_option(option: &str, allowed_names: &[&str]) -> Option<String> {
    let open = option.find('(')?;
    if !option.ends_with(')') {
        return None;
    }
    let name = option[..open].trim().to_ascii_lowercase();
    if !allowed_names.iter().any(|&a| a == name) {
        return None;
    }
    let inner = option[open + 1..option.len() - 1].trim();
    if inner.is_empty() {
        None
    } else {
        Some(inner.to_string())
    }
}

pub(super) fn split_using_clause(text: &str) -> Result<(String, String), String> {
    let chars: Vec<char> = text.chars().collect();
    let mut in_quotes = false;
    let mut i = 0usize;
    while i < chars.len() {
        if chars[i] == '"' {
            in_quotes = !in_quotes;
            i += 1;
            continue;
        }
        if !in_quotes && i + 5 <= chars.len() {
            let before_ok = i == 0 || chars[i - 1].is_whitespace();
            let after_ok = i + 5 == chars.len() || chars[i + 5].is_whitespace();
            if before_ok && after_ok {
                let word: String = chars[i..i + 5].iter().collect();
                if word.eq_ignore_ascii_case("using") {
                    let left: String = chars[..i].iter().collect();
                    let right: String = chars[i + 5..].iter().collect();
                    return Ok((left.trim().to_string(), right.trim().to_string()));
                }
            }
        }
        i += 1;
    }
    Err("merge requires 'using filename'".to_string())
}

pub(super) fn parse_collapse_clist(clist: &str) -> Result<Vec<(String, String, String)>, String> {
    // Tokenize clist into `(stat)`, `=`, and identifiers.
    let mut tokens: Vec<String> = Vec::new();
    let mut current = String::new();
    let mut in_paren = false;
    for ch in clist.chars() {
        if in_paren {
            current.push(ch);
            if ch == ')' {
                in_paren = false;
                tokens.push(std::mem::take(&mut current));
            }
        } else if ch == '(' {
            if !current.is_empty() {
                tokens.push(std::mem::take(&mut current));
            }
            in_paren = true;
            current.push(ch);
        } else if ch == '=' {
            if !current.is_empty() {
                tokens.push(std::mem::take(&mut current));
            }
            tokens.push("=".to_string());
        } else if ch.is_whitespace() {
            if !current.is_empty() {
                tokens.push(std::mem::take(&mut current));
            }
        } else {
            current.push(ch);
        }
    }
    if !current.is_empty() {
        tokens.push(current);
    }

    let mut stat = "mean".to_string();
    let mut specs = Vec::new();
    let mut i = 0usize;
    while i < tokens.len() {
        let tok = &tokens[i];
        if tok.starts_with('(') && tok.ends_with(')') {
            stat = tok[1..tok.len() - 1].trim().to_ascii_lowercase();
            i += 1;
            continue;
        }
        if i + 2 < tokens.len() && tokens[i + 1] == "=" {
            let target = tok.clone();
            let source = tokens[i + 2].clone();
            specs.push((stat.clone(), target, source));
            i += 3;
        } else {
            specs.push((stat.clone(), tok.clone(), tok.clone()));
            i += 1;
        }
    }
    Ok(specs)
}

pub(super) fn compute_collapse_stat(
    stat: &str,
    cells: &[&Cell],
    weights: Option<(&[f64], WeightKind)>,
) -> Result<Cell, String> {
    let weighted_percentile = |pairs: &mut Vec<(f64, f64)>, p: f64| -> Cell {
        if pairs.is_empty() {
            return Cell::Missing;
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total_w: f64 = pairs.iter().map(|(_, w)| *w).sum();
        if total_w <= 0.0 || !total_w.is_finite() {
            return Cell::Missing;
        }
        let target = (p / 100.0) * total_w;
        let tol = 1e-12 * total_w;
        let mut cum = 0.0;
        for i in 0..pairs.len() {
            cum += pairs[i].1;
            if cum + tol >= target {
                if (cum - target).abs() <= tol && i + 1 < pairs.len() {
                    return Cell::Number(0.5 * (pairs[i].0 + pairs[i + 1].0));
                }
                return Cell::Number(pairs[i].0);
            }
        }
        Cell::Number(pairs.last().unwrap().0)
    };

    if let Some((wvals, wkind)) = weights {
        match (wkind, stat) {
            (WeightKind::PWeight, "sd" | "semean" | "sebinomial" | "sepoisson") => {
                return Err(format!("pweights not allowed with {stat} in collapse"));
            }
            (WeightKind::IWeight, "semean" | "sebinomial" | "sepoisson") => {
                return Err(format!("iweights not allowed with {stat} in collapse"));
            }
            (WeightKind::AWeight, "sebinomial" | "sepoisson") => {
                return Err(format!("aweights not allowed with {stat} in collapse"));
            }
            _ => {}
        }
        let _ = wvals;
    }

    // Filter observations: when weighted, exclude rows with missing or nonpositive weight.
    let active_indices: Vec<usize> = match weights {
        Some((wvals, _)) => (0..cells.len())
            .filter(|&i| wvals[i].is_finite() && wvals[i] > 0.0)
            .collect(),
        None => (0..cells.len()).collect(),
    };

    match stat {
        "first" => Ok(active_indices
            .first()
            .map(|&i| cells[i].clone())
            .unwrap_or(Cell::Missing)),
        "last" => Ok(active_indices
            .last()
            .map(|&i| cells[i].clone())
            .unwrap_or(Cell::Missing)),
        "firstnm" => Ok(active_indices
            .iter()
            .find(|&&i| !cells[i].is_missing())
            .map(|&i| cells[i].clone())
            .unwrap_or(Cell::Missing)),
        "lastnm" => Ok(active_indices
            .iter()
            .rev()
            .find(|&&i| !cells[i].is_missing())
            .map(|&i| cells[i].clone())
            .unwrap_or(Cell::Missing)),
        "count" => match weights {
            None | Some((_, WeightKind::AWeight)) => {
                let n = active_indices.iter().filter(|&&i| !cells[i].is_missing()).count();
                Ok(Cell::Number(n as f64))
            }
            Some((wvals, WeightKind::FWeight | WeightKind::IWeight | WeightKind::PWeight)) => {
                let wsum: f64 = active_indices
                    .iter()
                    .filter(|&&i| !cells[i].is_missing())
                    .map(|&i| wvals[i])
                    .sum();
                Ok(Cell::Number(wsum))
            }
        },
        _ => {
            let mut pairs: Vec<(f64, f64)> = active_indices
                .iter()
                .filter_map(|&i| {
                    let x = cells[i].as_number()?;
                    let w = weights.map(|(wvals, _)| wvals[i]).unwrap_or(1.0);
                    Some((x, w))
                })
                .collect();
            let n = pairs.len();
            let wsum: f64 = pairs.iter().map(|(_, w)| *w).sum();

            match stat {
                "rawsum" => Ok(Cell::Number(pairs.iter().map(|(x, _)| *x).sum())),
                "sum" => match weights {
                    None => Ok(Cell::Number(pairs.iter().map(|(x, _)| *x).sum())),
                    Some((_, WeightKind::AWeight)) => {
                        if n == 0 || wsum <= 0.0 {
                            Ok(Cell::Number(0.0))
                        } else {
                            // [D] collapse: aweight sum uses weights normalized to sum to N_i
                            let scale = (n as f64) / wsum;
                            Ok(Cell::Number(
                                pairs.iter().map(|(x, w)| (*w * scale) * *x).sum(),
                            ))
                        }
                    }
                    Some((_, WeightKind::FWeight | WeightKind::IWeight | WeightKind::PWeight)) => {
                        Ok(Cell::Number(pairs.iter().map(|(x, w)| *w * *x).sum()))
                    }
                },
                "mean" => {
                    if n == 0 || wsum <= 0.0 {
                        Ok(Cell::Missing)
                    } else {
                        Ok(Cell::Number(
                            pairs.iter().map(|(x, w)| *w * *x).sum::<f64>() / wsum,
                        ))
                    }
                }
                "sd" | "semean" | "cv" | "v" | "variance" => {
                    let eff_n = match weights {
                        None | Some((_, WeightKind::AWeight)) => n as f64,
                        Some((_, WeightKind::FWeight | WeightKind::IWeight | WeightKind::PWeight)) => wsum,
                    };
                    if eff_n <= 1.0 || wsum <= 0.0 {
                        Ok(Cell::Missing)
                    } else {
                        let mean = pairs.iter().map(|(x, w)| *w * *x).sum::<f64>() / wsum;
                        let var = match weights {
                            None => {
                                pairs.iter().map(|(x, _)| (*x - mean).powi(2)).sum::<f64>()
                                    / ((n - 1) as f64)
                            }
                            Some((_, WeightKind::AWeight)) => {
                                let scale = (n as f64) / wsum;
                                pairs
                                    .iter()
                                    .map(|(x, w)| (*w * scale) * (*x - mean).powi(2))
                                    .sum::<f64>()
                                    / ((n - 1) as f64)
                            }
                            Some((_, WeightKind::FWeight | WeightKind::IWeight | WeightKind::PWeight)) => {
                                pairs
                                    .iter()
                                    .map(|(x, w)| *w * (*x - mean).powi(2))
                                    .sum::<f64>()
                                    / (wsum - 1.0)
                            }
                        };
                        let sd = var.max(0.0).sqrt();
                        if stat == "semean" {
                            Ok(Cell::Number(sd / eff_n.sqrt()))
                        } else if stat == "v" || stat == "variance" {
                            Ok(Cell::Number(var.max(0.0)))
                        } else if stat == "cv" {
                            if mean.abs() > 0.0 {
                                Ok(Cell::Number(sd / mean))
                            } else {
                                Ok(Cell::Missing)
                            }
                        } else {
                            Ok(Cell::Number(sd))
                        }
                    }
                }
                "sebinomial" => {
                    let eff_n = match weights {
                        None => n as f64,
                        Some((_, WeightKind::FWeight)) => wsum,
                        _ => return Err("sebinomial only allowed unweighted or with fweights".to_string()),
                    };
                    if eff_n <= 0.0 {
                        Ok(Cell::Missing)
                    } else {
                        let p = pairs.iter().map(|(x, w)| *w * *x).sum::<f64>() / wsum;
                        if (0.0..=1.0).contains(&p) {
                            Ok(Cell::Number((p * (1.0 - p) / eff_n).sqrt()))
                        } else {
                            Ok(Cell::Missing)
                        }
                    }
                }
                "sepoisson" => {
                    let eff_n = match weights {
                        None => n as f64,
                        Some((_, WeightKind::FWeight)) => wsum,
                        _ => return Err("sepoisson only allowed unweighted or with fweights".to_string()),
                    };
                    if eff_n <= 0.0 {
                        Ok(Cell::Missing)
                    } else {
                        let mean = pairs.iter().map(|(x, w)| *w * *x).sum::<f64>() / wsum;
                        if mean >= 0.0 {
                            Ok(Cell::Number((mean / eff_n).sqrt()))
                        } else {
                            Ok(Cell::Missing)
                        }
                    }
                }
                "min" => Ok(pairs
                    .iter()
                    .map(|(x, _)| *x)
                    .reduce(f64::min)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing)),
                "max" => Ok(pairs
                    .iter()
                    .map(|(x, _)| *x)
                    .reduce(f64::max)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing)),
                "range" => {
                    let lo = pairs.iter().map(|(x, _)| *x).reduce(f64::min);
                    let hi = pairs.iter().map(|(x, _)| *x).reduce(f64::max);
                    match (lo, hi) {
                        (Some(a), Some(b)) => Ok(Cell::Number(b - a)),
                        _ => Ok(Cell::Missing),
                    }
                }
                "median" | "p50" => Ok(weighted_percentile(&mut pairs, 50.0)),
                "iqr" | "q" => {
                    let q75 = weighted_percentile(&mut pairs, 75.0);
                    let q25 = weighted_percentile(&mut pairs, 25.0);
                    match (q75, q25) {
                        (Cell::Number(hi), Cell::Number(lo)) => Ok(Cell::Number(hi - lo)),
                        _ => Ok(Cell::Missing),
                    }
                }
                "skewness" => {
                    if n == 0 || wsum <= 0.0 {
                        Ok(Cell::Missing)
                    } else {
                        let mean = pairs.iter().map(|(x, w)| *w * *x).sum::<f64>() / wsum;
                        let m2 = pairs
                            .iter()
                            .map(|(x, w)| *w * (*x - mean).powi(2))
                            .sum::<f64>()
                            / wsum;
                        if m2 <= 0.0 {
                            Ok(Cell::Missing)
                        } else {
                            let m3 = pairs
                                .iter()
                                .map(|(x, w)| *w * (*x - mean).powi(3))
                                .sum::<f64>()
                                / wsum;
                            Ok(Cell::Number(m3 / m2.powf(1.5)))
                        }
                    }
                }
                "kurtosis" => {
                    if n == 0 || wsum <= 0.0 {
                        Ok(Cell::Missing)
                    } else {
                        let mean = pairs.iter().map(|(x, w)| *w * *x).sum::<f64>() / wsum;
                        let m2 = pairs
                            .iter()
                            .map(|(x, w)| *w * (*x - mean).powi(2))
                            .sum::<f64>()
                            / wsum;
                        if m2 <= 0.0 {
                            Ok(Cell::Missing)
                        } else {
                            let m4 = pairs
                                .iter()
                                .map(|(x, w)| *w * (*x - mean).powi(4))
                                .sum::<f64>()
                                / wsum;
                            Ok(Cell::Number(m4 / (m2 * m2)))
                        }
                    }
                }
                other => {
                    if let Some(pstr) = other.strip_prefix('p') {
                        if let Ok(p) = pstr.parse::<u32>() {
                            if (1..=99).contains(&p) {
                                return Ok(weighted_percentile(&mut pairs, p as f64));
                            }
                        }
                    }
                    Err(format!("collapse statistic '{other}' is not supported"))
                }
            }
        }
    }
}

pub(super) fn parse_tab_summarize_option(option: &str) -> Option<String> {
    let open = option.find('(')?;
    if !option.ends_with(')') {
        return None;
    }
    let name = option[..open].trim().to_ascii_lowercase();
    if !matches!(
        name.as_str(),
        "su" | "sum" | "summ" | "summa" | "summar" | "summari" | "summariz" | "summarize"
    ) {
        return None;
    }
    let inner = option[open + 1..option.len() - 1].trim();
    if inner.is_empty() {
        None
    } else {
        Some(inner.to_string())
    }
}

pub(super) fn fweight_for_row(dataset: &Dataset, wcol: usize, row_idx: usize) -> Result<usize, String> {
    match &dataset.rows[row_idx][wcol] {
        Cell::Missing | Cell::ExtendedMissing(_) => Ok(0),
        Cell::Number(v) => {
            if !v.is_finite() || (*v - v.round()).abs() > 1e-9 {
                Err(crate::errors::rc_err(
                    401,
                    "may not use noninteger frequency weights",
                ))
            } else if *v < 0.0 {
                Err(crate::errors::rc_err(402, "negative weights encountered"))
            } else {
                Ok(v.round() as usize)
            }
        }
        Cell::String(_) => Err(crate::errors::rc_err(109, "type mismatch")),
    }
}

pub(super) fn print_tab_summary_row(label: &str, vals: &[f64], weights: Option<&[f64]>) {
    let kind = weights.map(|_| WeightKind::FWeight);
    let stats = summary_stats(vals, weights, kind);
    let count = stats.n.round() as usize;
    let mean_s = super::coef_table::fmt_g(stats.mean, 10);
    if let Some(var) = stats.var.filter(|v| v.is_finite() && *v >= 0.0) {
        let sd_s = super::coef_table::fmt_g(var.sqrt(), 10);
        println!("{label:>12}   {mean_s:>10} {sd_s:>10} {count:>10}");
    } else {
        println!("{label:>12}   {mean_s:>10}          . {count:>10}");
    }
}

pub(super) fn format_cell_for_display(cell: &Cell) -> String {
    match cell {
        Cell::Number(number) => format_stata_number(*number),
        Cell::String(text) => text.clone(),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(value) => value.to_string(),
    }
}

pub(super) fn split_top_level_op(s: &str, sep: char) -> Vec<&str> {
    let mut parts = Vec::new();
    let mut start = 0usize;
    let mut in_quotes = false;
    let mut paren = 0usize;
    let mut bracket = 0usize;
    for (idx, ch) in s.char_indices() {
        match ch {
            '"' => in_quotes = !in_quotes,
            '(' if !in_quotes => paren += 1,
            ')' if !in_quotes => paren = paren.saturating_sub(1),
            '[' if !in_quotes => bracket += 1,
            ']' if !in_quotes => bracket = bracket.saturating_sub(1),
            c if c == sep && !in_quotes && paren == 0 && bracket == 0 => {
                parts.push(&s[start..idx]);
                start = idx + c.len_utf8();
            }
            _ => {}
        }
    }
    parts.push(&s[start..]);
    parts
}

pub(super) fn find_last_top_level_addsub(s: &str) -> Option<(usize, char)> {
    let mut in_quotes = false;
    let mut paren = 0usize;
    let mut bracket = 0usize;
    let mut last = None;
    let mut prev_nonws: Option<char> = None;
    for (idx, ch) in s.char_indices() {
        match ch {
            '"' => in_quotes = !in_quotes,
            '(' if !in_quotes => paren += 1,
            ')' if !in_quotes => paren = paren.saturating_sub(1),
            '[' if !in_quotes => bracket += 1,
            ']' if !in_quotes => bracket = bracket.saturating_sub(1),
            '+' | '-' if !in_quotes && paren == 0 && bracket == 0 => {
                // Only binary if preceded by an operand character (not start, not operator, not e/E exponent)
                if let Some(p) = prev_nonws {
                    if !matches!(p, '+' | '-' | '*' | '/' | ',' | '\\' | '(' | '[' | 'e' | 'E') {
                        last = Some((idx, ch));
                    }
                }
            }
            _ => {}
        }
        if !ch.is_whitespace() {
            prev_nonws = Some(ch);
        }
    }
    last
}

pub(super) fn find_last_top_level_muldiv(s: &str) -> Option<(usize, char)> {
    let mut in_quotes = false;
    let mut paren = 0usize;
    let mut bracket = 0usize;
    let mut last = None;
    for (idx, ch) in s.char_indices() {
        match ch {
            '"' => in_quotes = !in_quotes,
            '(' if !in_quotes => paren += 1,
            ')' if !in_quotes => paren = paren.saturating_sub(1),
            '[' if !in_quotes => bracket += 1,
            ']' if !in_quotes => bracket = bracket.saturating_sub(1),
            '*' | '/' if !in_quotes && paren == 0 && bracket == 0 => {
                last = Some((idx, ch));
            }
            _ => {}
        }
    }
    last
}

pub(super) fn find_matching_open_bracket(s: &str) -> Option<usize> {
    let bytes = s.as_bytes();
    if !bytes.ends_with(b"]") {
        return None;
    }
    let mut depth = 0usize;
    let mut in_quotes = false;
    for i in (0..bytes.len()).rev() {
        match bytes[i] {
            b'"' => in_quotes = !in_quotes,
            b']' if !in_quotes => depth += 1,
            b'[' if !in_quotes => {
                depth = depth.saturating_sub(1);
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

pub(super) fn is_outer_paren_pair(s: &str) -> bool {
    if !s.starts_with('(') || !s.ends_with(')') {
        return false;
    }
    let mut depth = 0usize;
    let mut in_quotes = false;
    for (idx, ch) in s.char_indices() {
        match ch {
            '"' => in_quotes = !in_quotes,
            '(' if !in_quotes => depth += 1,
            ')' if !in_quotes => {
                depth = depth.saturating_sub(1);
                if depth == 0 && idx + 1 < s.len() {
                    return false;
                }
            }
            _ => {}
        }
    }
    depth == 0
}

pub(super) fn tokenize_with_parse(source: &str, pchars: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut had_quotes = false;
    let flush = |cur: &mut String, had_quotes: &mut bool, out: &mut Vec<String>| {
        if *had_quotes {
            out.push(std::mem::take(cur));
            *had_quotes = false;
        } else {
            let trimmed = cur.trim();
            if !trimmed.is_empty() {
                out.push(trimmed.to_string());
            }
            cur.clear();
        }
    };
    for ch in source.chars() {
        if ch == '"' {
            in_quotes = !in_quotes;
            had_quotes = true;
            continue;
        }
        if !in_quotes && pchars.contains(ch) {
            flush(&mut cur, &mut had_quotes, &mut out);
            if !ch.is_whitespace() {
                out.push(ch.to_string());
            }
        } else {
            cur.push(ch);
        }
    }
    flush(&mut cur, &mut had_quotes, &mut out);
    out
}

pub(super) fn format_cell_with_stata_fmt(cell: &Cell, fmt: &str) -> String {
    format_cell_with_stata_fmt_in_dir(cell, fmt, None)
}

pub(super) fn format_cell_with_stata_fmt_in_dir(
    cell: &Cell,
    fmt: &str,
    dir: Option<&Path>,
) -> String {
    match cell {
        Cell::Number(val) => {
            if !val.is_finite() {
                return ".".to_string();
            }
            let trimmed_fmt = fmt.trim();
            let low_fmt = trimmed_fmt.to_ascii_lowercase();
            if low_fmt.ends_with('c')
                || low_fmt.starts_with("%td")
                || low_fmt.starts_with("%tc")
                || low_fmt.starts_with("%tb")
                || low_fmt.starts_with("%tm")
                || low_fmt.starts_with("%tq")
                || low_fmt.starts_with("%th")
                || low_fmt.starts_with("%tw")
                || low_fmt.starts_with("%ty")
                || low_fmt.starts_with("%-td")
                || low_fmt.starts_with("%-tc")
                || low_fmt.starts_with("%-tb")
            {
                let s = crate::expression::format_with_stata_fmt_in_dir(*val, trimmed_fmt, dir);
                if !s.is_empty() {
                    return s;
                }
            }
            let spec = fmt.trim_start_matches('%').trim_start_matches('-');
            let lower = spec.to_ascii_lowercase();
            if let Some(dot) = lower.find('.') {
                let digits: String = lower[dot + 1..]
                    .chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect();
                let prec = digits.parse::<usize>().unwrap_or(3).min(12);
                if lower.contains('f') {
                    return format!("{val:.prec$}");
                }
                if lower.contains('e') {
                    return format!("{val:.prec$e}");
                }
                if lower.contains('g') {
                    if prec == 0 {
                        return format!("{val:.6}")
                            .trim_end_matches('0')
                            .trim_end_matches('.')
                            .to_string();
                    }
                    return format!("{val:.prec$}");
                }
            }
            format_stata_number(*val)
        }
        other => format_cell_for_display(other),
    }
}

pub(super) fn format_stata_number(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{value:.0}")
    } else {
        format!("{value}")
    }
}

pub(super) fn canonical_xt_summary_cmd(cmd: &str) -> Option<&'static str> {
    if cmd == "xtsum" || (cmd.len() >= 4 && "xtsummarize".starts_with(cmd)) {
        Some("xtsum")
    } else if cmd == "xttab" || (cmd.len() >= 4 && "xttabulate".starts_with(cmd)) {
        Some("xttab")
    } else if cmd.len() >= 4 && "xttrans".starts_with(cmd) {
        Some("xttrans")
    } else if cmd.len() >= 4 && "xtdata".starts_with(cmd) {
        Some("xtdata")
    } else if cmd.len() >= 4 && "xtline".starts_with(cmd) {
        Some("xtline")
    } else if cmd.len() >= 5 && "xtdescribe".starts_with(cmd) {
        Some("xtdescribe")
    } else if cmd.len() >= 5 && "quadchk".starts_with(cmd) {
        Some("quadchk")
    } else {
        None
    }
}

pub(super) fn is_builtin_command(cmd: &str) -> bool {
    if canonical_xt_summary_cmd(cmd).is_some() {
        return true;
    }
    matches!(
        cmd,
        "append"
            | "areg"
            | "args"
            | "assert"
            | "browse"
            | "by"
            | "bys"
            | "bysort"
            | "cap"
            | "capt"
            | "captu"
            | "captur"
            | "capture"
            | "cd"
            | "clear"
            | "codebook"
            | "collect"
            | "collapse"
            | "compress"
            | "confirm"
            | "contract"
            | "cor"
            | "corr"
            | "correlate"
            | "count"
            | "d"
            | "des"
            | "describe"
            | "destring"
            | "di"
            | "dis"
            | "disp"
            | "display"
            | "displ"
            | "displa"
            | "matlist"
            | "ci"
            | "cii"
            | "ztest"
            | "ztesti"
            | "prtesti"
            | "do"
            | "drawnorm"
            | "drop"
            | "dtable"
            | "duplicates"
            | "egen"
            | "encode"
            | "erase"
            | "ereturn"
            | "est"
            | "estat"
            | "esti"
            | "estimates"
            | "etable"
            | "exit"
            | "expand"
            | "export"
            | "format"
            | "g"
            | "gen"
            | "gene"
            | "gener"
            | "genera"
            | "generat"
            | "generate"
            | "glo"
            | "global"
            | "graph"
            | "hausman"
            | "histogram"
            | "import"
            | "insheet"
            | "include"
            | "inspect"
            | "isid"
            | "ivregress"
            | "ivtobit"
            | "keep"
            | "l"
            | "la"
            | "lab"
            | "label"
            | "levelsof"
            | "lincom"
            | "list"
            | "loc"
            | "local"
            | "log"
            | "cmdlog"
            | "logit"
            | "loneway"
            | "joinby"
            | "macro"
            | "margins"
            | "mark"
            | "markout"
            | "marksample"
            | "matrix"
            | "merge"
            | "mi"
            | "misstable"
            | "mkdir"
            | "mvdecode"
            | "mvencode"
            | "noi"
            | "noisily"
            | "note"
            | "notes"
            | "order"
            | "post"
            | "postclose"
            | "postfile"
            | "power"
            | "predict"
            | "pwd"
            | "qreg"
            | "preserve"
            | "probit"
            | "program"
            | "prtest"
            | "pwcorr"
            | "qui"
            | "quietly"
            | "recast"
            | "recode"
            | "reg"
            | "regr"
            | "regre"
            | "regres"
            | "regress"
            | "ren"
            | "rename"
            | "replace"
            | "reshape"
            | "xpose"
            | "anova"
            | "restore"
            | "return"
            | "rm"
            | "rreg"
            | "run"
            | "save"
            | "scalar"
            | "set"
            | "sort"
            | "sreturn"
            | "su"
            | "sum"
            | "summ"
            | "summa"
            | "summar"
            | "summari"
            | "summariz"
            | "summarize"
            | "syntax"
            | "sysuse"
            | "ta"
            | "tab"
            | "tab1"
            | "tab2"
            | "table"
            | "tabstat"
            | "tabu"
            | "tabul"
            | "tabula"
            | "tabulat"
            | "tabulate"
            | "tempfile"
            | "tempname"
            | "tempvar"
            | "test"
            | "tostring"
            | "tsset"
            | "ttest"
            | "ttesti"
            | "mean"
            | "mkf"
            | "twoway"
            | "use"
            | "vers"
            | "version"
            | "which"
            | "adopath"
            | "xtile"
            | "xtreg"
            | "xttest0"
            | "xtregar"
            | "xtgls"
            | "xtpcse"
            | "xtrc"
            | "xtivreg"
            | "xthtaylor"
            | "xtfrontier"
            | "xtunitroot"
            | "xtcointtest"
            | "xtabond"
            | "xtdpd"
            | "xtdpdsys"
            | "xtvar"
            | "xtvarsoc"
            | "xtprobit"
            | "xtologit"
            | "xtoprobit"
            | "xtmlogit"
            | "xtnbreg"
            | "xttobit"
            | "xtintreg"
            | "xtstreg"
            | "xtheckman"
            | "stcurve"
            | "varwle"
            | "vargranger"
            | "varstable"
            | "irf"
            | "factor"
            | "alpha"
            | "varsoc"
            | "dfuller"
            | "pperron"
            | "var"
            | "melogit"
            | "svyset"
            | "svy"
            | "svy:"
            | "svmat"
            | "mkmat"
            | "putmata"
            | "getmata"
            | "datasignature"
            | "datasig"
            | "unab"
            | "xtset"
            | "pkexamine" | "pkcollapse" | "pkshape" | "pkcross" | "pkequiv" | "pksumm"
            | "jackknife" | "permute" | "wildbootstrap" | "rwgen" | "nestreg" | "stepwise"
            | "suest" | "predictnl" | "pwcompare" | "pwmean"
            | "lv" | "stem" | "ladder" | "gladder" | "qladder" | "lnskew0" | "bcskew0"
            | "pcorr" | "median" | "symmetry" | "runtest" | "nptrend" | "kapwgt" | "kap"
            | "kappa" | "tetrachoric" | "orthog" | "makespline" | "mkspline" | "linktest"
            | "lroc" | "lsens" | "roctab" | "roccomp"
            | "proportion" | "ratio" | "vwls" | "iqreg" | "tnbreg" | "tpoisson" | "scobit"
            | "mprobit" | "slogit" | "ziologit" | "zioprobit" | "rocfit" | "rocreg" | "xtgee"
            | "reri" | "nl" | "nlsur" | "mlexp" | "npregress" | "mfp"
            | "kdensity" | "lowess" | "lpoly" | "rvfplot" | "cchart" | "serrbar" | "smooth"
            | "spikeplot" | "sunflower" | "marginsplot" | "rocplot" | "rocregplot"
            | "set_defaults" | "update" | "view" | "translate" | "print" | "query"
    )
}

pub(super) fn xml_escape_docx(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}

pub(super) fn write_table_docx(
    path: &Path,
    title: Option<&str>,
    headers: &[String],
    rows: &[Vec<String>],
    note: Option<&str>,
) -> Result<(), String> {
    use std::io::Write;
    use zip::write::SimpleFileOptions;

    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            let _ = fs::create_dir_all(parent);
        }
    }
    let file = fs::File::create(path)
        .map_err(|err| format!("{}: {err}", path.display()))?;
    let mut zw = zip::ZipWriter::new(file);
    let opts = SimpleFileOptions::default().compression_method(zip::CompressionMethod::Deflated);

    let content_types = r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
</Types>"#;
    zw.start_file("[Content_Types].xml", opts).map_err(|e| e.to_string())?;
    zw.write_all(content_types.as_bytes()).map_err(|e| e.to_string())?;

    let rels = r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>"#;
    zw.start_file("_rels/.rels", opts).map_err(|e| e.to_string())?;
    zw.write_all(rels.as_bytes()).map_err(|e| e.to_string())?;

    let mut body = String::new();
    if let Some(t) = title {
        body.push_str(&format!(
            "<w:p><w:r><w:rPr><w:b/></w:rPr><w:t>{}</w:t></w:r></w:p>",
            xml_escape_docx(t)
        ));
    }
    body.push_str("<w:tbl>");
    if !headers.is_empty() {
        body.push_str("<w:tr>");
        for h in headers {
            body.push_str(&format!(
                "<w:tc><w:p><w:r><w:rPr><w:b/></w:rPr><w:t>{}</w:t></w:r></w:p></w:tc>",
                xml_escape_docx(h)
            ));
        }
        body.push_str("</w:tr>");
    }
    for row in rows {
        body.push_str("<w:tr>");
        for cell in row {
            body.push_str(&format!(
                "<w:tc><w:p><w:r><w:t>{}</w:t></w:r></w:p></w:tc>",
                xml_escape_docx(cell)
            ));
        }
        body.push_str("</w:tr>");
    }
    body.push_str("</w:tbl>");
    if let Some(n) = note {
        body.push_str(&format!(
            "<w:p><w:r><w:t>{}</w:t></w:r></w:p>",
            xml_escape_docx(n)
        ));
    }

    let doc_xml = format!(
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">
  <w:body>{body}<w:sectPr/></w:body>
</w:document>"#
    );
    zw.start_file("word/document.xml", opts).map_err(|e| e.to_string())?;
    zw.write_all(doc_xml.as_bytes()).map_err(|e| e.to_string())?;

    zw.finish().map_err(|e| e.to_string())?;
    Ok(())
}


/// Recognise `quietly:`, `qui:`, `capture:`, `cap:`, `noisily:` and `noi:` prefixes
/// (colon directly after the word, optional blanks around it). Returns the prefix kind
/// (`'q'`, `'c'`, `'n'`) and the remaining command text.
pub(super) fn strip_colon_prefix(text: &str) -> Option<(char, &str)> {
    let t = text.trim_start();
    const WORDS: &[(&str, char)] = &[
        ("quietly", 'q'),
        ("quietl", 'q'),
        ("quiet", 'q'),
        ("quie", 'q'),
        ("qui", 'q'),
        ("capture", 'c'),
        ("captur", 'c'),
        ("captu", 'c'),
        ("capt", 'c'),
        ("cap", 'c'),
        ("noisily", 'n'),
        ("noisil", 'n'),
        ("noisi", 'n'),
        ("nois", 'n'),
        ("noi", 'n'),
        ("no", 'n'),
        ("n", 'n'),
    ];
    for (word, kind) in WORDS {
        let Some(head) = t.get(..word.len()) else { continue };
        if !head.eq_ignore_ascii_case(word) {
            continue;
        }
        let Some(tail) = t.get(word.len()..) else { continue };
        if let Some(after) = tail.trim_start().strip_prefix(':') {
            return Some((*kind, after.trim_start()));
        }
    }
    None
}

/// True when a `syntax` item (without brackets) is a weight specification such as
/// `aw pw iw/` or `fweight`.
pub(super) fn is_weight_spec(lower: &str) -> bool {
    let body = lower.trim_end_matches('/');
    let words: Vec<&str> = body.split_whitespace().collect();
    !words.is_empty()
        && words.iter().all(|w| {
            matches!(*w, "fw" | "fweight" | "aw" | "aweight" | "pw" | "pweight" | "iw" | "iweight")
        })
}
