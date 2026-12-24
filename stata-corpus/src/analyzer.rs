use std::collections::BTreeSet;
use std::fs;
use std::path::Path;

use crate::inventory::looks_like_smcl_markup_bytes;

#[derive(Debug, Default, Clone)]
pub struct ScriptAnalysis {
    pub is_markup_template: bool,
    pub inputs: Vec<String>,
    pub outputs: Vec<String>,
    pub script_refs: Vec<String>,
    pub packages: Vec<String>,
}

pub fn analyze_script(path: &Path) -> ScriptAnalysis {
    let Ok(bytes) = fs::read(path) else {
        return ScriptAnalysis::default();
    };

    if looks_like_smcl_markup_bytes(&bytes) {
        return ScriptAnalysis {
            is_markup_template: true,
            ..ScriptAnalysis::default()
        };
    }

    let text = String::from_utf8_lossy(&bytes);
    analyze_text(&text)
}

pub fn analyze_text(text: &str) -> ScriptAnalysis {
    let cleaned = strip_block_comments(text);
    let logical_lines = join_continuations(&cleaned);

    let mut inputs = Vec::new();
    let mut outputs = Vec::new();
    let mut script_refs = Vec::new();
    let mut packages = Vec::new();

    for line in logical_lines {
        let line = strip_inline_comment(&line);
        let line = line.trim();
        if line.is_empty() || line.starts_with('*') || line.starts_with("//") {
            continue;
        }

        collect_packages(line, &mut packages);

        let Some((command, rest)) = command_and_args(line) else {
            continue;
        };

        match command.as_str() {
            "use" => push_static(&mut inputs, first_file_ref(rest)),
            "save" => push_static(&mut outputs, first_file_ref(rest)),
            "append" => push_static(&mut inputs, after_using(rest)),
            "merge" => push_static(&mut inputs, after_using(rest)),
            "do" | "run" | "include" => push_static(&mut script_refs, first_file_ref(rest)),
            "import" => {
                let reference = after_using(rest).or_else(|| first_file_ref(rest));
                push_static(&mut inputs, reference);
            }
            "export" => {
                let reference = after_using(rest).or_else(|| first_file_ref(rest));
                push_static(&mut outputs, reference);
            }
            "log" => {
                let rest = rest.trim_start();
                if rest.to_ascii_lowercase().starts_with("using") {
                    let after = &rest["using".len()..];
                    push_static(&mut outputs, first_file_ref(after));
                }
            }
            "graph" => {
                let rest = rest.trim_start();
                if rest.to_ascii_lowercase().starts_with("export") {
                    let after = &rest["export".len()..];
                    push_static(&mut outputs, first_file_ref(after));
                }
            }
            "esttab" | "estout" | "outreg2" => {
                push_static(&mut outputs, after_using(rest));
            }
            _ => {}
        }
    }

    dedupe(&mut inputs);
    dedupe(&mut outputs);
    dedupe(&mut script_refs);
    dedupe(&mut packages);

    ScriptAnalysis {
        is_markup_template: false,
        inputs,
        outputs,
        script_refs,
        packages,
    }
}

fn collect_packages(line: &str, packages: &mut Vec<String>) {
    let lower = line.to_ascii_lowercase();
    for keyword in ["ssc install", "net install"] {
        if let Some(position) = lower.find(keyword) {
            let after = &line[position + keyword.len()..];
            if let Some(package) = first_token(after) {
                let package = package.trim_matches(',').to_string();
                if !package.is_empty() {
                    packages.push(package);
                }
            }
        }
    }
}

fn command_and_args(line: &str) -> Option<(String, &str)> {
    let mut rest = line.trim_start();

    loop {
        let lower = rest.to_ascii_lowercase();
        let mut stripped = false;
        for prefix in ["capture", "quietly", "noisily"] {
            if lower == prefix {
                return None;
            }
            if let Some(after) = strip_word_prefix(rest, prefix) {
                rest = after;
                stripped = true;
                break;
            }
        }
        if stripped {
            continue;
        }

        if lower.starts_with("by ") || lower.starts_with("bysort ") {
            if let Some(colon) = rest.find(':') {
                rest = rest[colon + 1..].trim_start();
                continue;
            }
        }
        break;
    }

    let command = first_token(rest)?.to_ascii_lowercase();
    let args = rest[command.len()..].trim_start();
    Some((command, args))
}

fn strip_word_prefix<'a>(text: &'a str, word: &str) -> Option<&'a str> {
    if text.len() <= word.len() || !text.is_char_boundary(word.len()) {
        return None;
    }
    if !text[..word.len()].eq_ignore_ascii_case(word) {
        return None;
    }
    let next = text[word.len()..].chars().next()?;
    if next.is_whitespace() {
        Some(text[word.len()..].trim_start())
    } else {
        None
    }
}

fn first_token(text: &str) -> Option<&str> {
    text.split_whitespace().next()
}

fn first_file_ref(text: &str) -> Option<String> {
    let quoted = quoted_strings(text);
    if let Some(value) = quoted.into_iter().next() {
        return Some(value);
    }

    let token = first_token(text)?;
    let token = token.trim_end_matches(',');
    if token.is_empty() || token.starts_with(',') {
        None
    } else {
        Some(token.to_string())
    }
}

fn after_using(text: &str) -> Option<String> {
    let lower = text.to_ascii_lowercase();
    let position = lower.find("using")?;
    let after = &text[position + "using".len()..];
    first_file_ref(after)
}

fn quoted_strings(text: &str) -> Vec<String> {
    let mut values = Vec::new();
    let mut chars = text.chars().peekable();
    while let Some(ch) = chars.next() {
        if ch == '"' {
            let mut value = String::new();
            for next in chars.by_ref() {
                if next == '"' {
                    break;
                }
                value.push(next);
            }
            values.push(value);
        }
    }
    values
}

fn push_static(target: &mut Vec<String>, value: Option<String>) {
    let Some(value) = value else {
        return;
    };
    let value = value.trim().trim_matches(',').trim().to_string();
    if value.is_empty() {
        return;
    }
    if value.contains('$')
        || value.contains('`')
        || value.contains('\'')
        || value.contains(':')
        || value.contains('\\')
        || value.starts_with('/')
        || value.starts_with('~')
        || value.contains('*')
        || value.contains('?')
    {
        return;
    }
    target.push(value);
}

fn dedupe(values: &mut Vec<String>) {
    let mut seen = BTreeSet::new();
    values.retain(|value| seen.insert(value.clone()));
}

fn strip_block_comments(text: &str) -> String {
    let mut output = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    let mut in_comment = false;

    while let Some(ch) = chars.next() {
        if in_comment {
            if ch == '*' && chars.peek() == Some(&'/') {
                chars.next();
                in_comment = false;
            } else if ch == '\n' {
                output.push('\n');
            }
            continue;
        }

        if ch == '/' && chars.peek() == Some(&'*') {
            chars.next();
            in_comment = true;
            continue;
        }

        output.push(ch);
    }

    output
}

fn join_continuations(text: &str) -> Vec<String> {
    let mut lines = Vec::new();
    let mut current = String::new();

    for line in text.lines() {
        let trimmed = line.trim_end();
        if let Some(without_continuation) = trimmed.strip_suffix("///") {
            current.push_str(without_continuation);
            current.push(' ');
        } else {
            current.push_str(line);
            lines.push(std::mem::take(&mut current));
        }
    }

    if !current.is_empty() {
        lines.push(current);
    }

    lines
}

fn strip_inline_comment(line: &str) -> String {
    if let Some(position) = line.find(" //") {
        line[..position].to_string()
    } else if let Some(position) = line.find("\t//") {
        line[..position].to_string()
    } else {
        line.to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_static_inputs_outputs_and_calls() {
        let text = r#"
global raw "data/raw"
use "$raw/survey.dta", clear
save "data/clean/analysis.dta", replace
do "code/02_model.do"
merge m:1 id using "data/clean/other.dta"
"#;
        let analysis = analyze_text(text);
        assert_eq!(analysis.inputs, vec!["data/clean/other.dta"]);
        assert_eq!(analysis.outputs, vec!["data/clean/analysis.dta"]);
        assert_eq!(analysis.script_refs, vec!["code/02_model.do"]);
    }

    #[test]
    fn ignores_dynamic_paths() {
        let analysis = analyze_text("use \"$raw/survey.dta\", clear\n");
        assert!(analysis.inputs.is_empty());
    }

    #[test]
    fn detects_packages() {
        let analysis = analyze_text("capture which esttab\nif _rc ssc install estout\n");
        assert_eq!(analysis.packages, vec!["estout"]);
    }

    #[test]
    fn non_ascii_prefix_does_not_panic() {
        let text = "capturζ rest";
        assert_eq!(strip_word_prefix(text, "capture"), None);
    }
}
