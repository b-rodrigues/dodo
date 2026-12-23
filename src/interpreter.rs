use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{Cell, Dataset};
use crate::expression::{evaluate, EvalEnv};

pub struct RunOptions {
    pub workdir: PathBuf,
    pub ignore_cd: bool,
    pub username: String,
    pub quiet: bool,
}

#[derive(Debug, Clone)]
enum Stmt {
    Command(String),
    If {
        condition: String,
        then_body: Vec<Stmt>,
        else_body: Vec<Stmt>,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Flow {
    Normal,
    Exit(i32),
}

pub struct Interpreter {
    dataset: Option<Dataset>,
    cwd: PathBuf,
    options: RunOptions,
    globals: HashMap<String, String>,
    locals: HashMap<String, String>,
}

impl Interpreter {
    pub fn new(options: RunOptions) -> Self {
        let cwd = options.workdir.clone();
        Self {
            dataset: None,
            cwd,
            options,
            globals: HashMap::new(),
            locals: HashMap::new(),
        }
    }

    pub fn run_file(&mut self, path: &Path) -> Result<(), String> {
        let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
        let text = String::from_utf8_lossy(&bytes);
        let lines = prepare_lines(&text);
        let mut index = 0usize;
        let statements = parse_statements(&lines, &mut index, false)?;
        self.locals.clear();
        match self.exec_block(&statements)? {
            Flow::Normal => Ok(()),
            Flow::Exit(0) => Ok(()),
            Flow::Exit(code) => Err(format!("do-file exited with status {code}")),
        }
    }

    fn exec_block(&mut self, statements: &[Stmt]) -> Result<Flow, String> {
        for statement in statements {
            match statement {
                Stmt::Command(line) => {
                    let flow = self.exec_command_line(line, self.options.quiet)?;
                    if matches!(flow, Flow::Exit(_)) {
                        return Ok(flow);
                    }
                }
                Stmt::If {
                    condition,
                    then_body,
                    else_body,
                } => {
                    let condition = self.expand_macros(condition);
                    let env = EvalEnv::scalar(&self.options.username, &self.cwd);
                    let value = evaluate(&condition, &env)?;
                    let body = if value.truthy() { then_body } else { else_body };
                    let flow = self.exec_block(body)?;
                    if matches!(flow, Flow::Exit(_)) {
                        return Ok(flow);
                    }
                }
            }
        }
        Ok(Flow::Normal)
    }

    fn exec_command_line(&mut self, line: &str, inherited_quiet: bool) -> Result<Flow, String> {
        let expanded = self.expand_macros(line);
        let mut rest = expanded.trim().to_string();
        let mut capture = false;
        let mut quiet = inherited_quiet;

        loop {
            let lower = rest.to_ascii_lowercase();
            if let Some(after) = strip_prefix_word(&rest, "capture") {
                capture = true;
                rest = after.to_string();
                continue;
            }
            let _ = lower;
            if let Some(after) = strip_prefix_word(&rest, "quietly")
                .or_else(|| strip_prefix_word(&rest, "qui"))
            {
                quiet = true;
                rest = after.to_string();
                continue;
            }
            if let Some(after) = strip_prefix_word(&rest, "noisily")
                .or_else(|| strip_prefix_word(&rest, "noi"))
            {
                quiet = false;
                rest = after.to_string();
                continue;
            }
            break;
        }

        let result = self.exec_command(&rest, quiet);
        if capture {
            Ok(Flow::Normal)
        } else {
            result
        }
    }

    fn exec_command(&mut self, line: &str, quiet: bool) -> Result<Flow, String> {
        let line = line.trim();
        if line.is_empty() {
            return Ok(Flow::Normal);
        }
        let (command, rest) = split_word(line);
        let command = command.to_ascii_lowercase();
        let rest = rest.trim_start();

        match command.as_str() {
            "version" | "set" | "describe" | "des" => Ok(Flow::Normal),
            "clear" => {
                self.dataset = None;
                Ok(Flow::Normal)
            }
            "cd" => {
                if self.options.ignore_cd {
                    return Ok(Flow::Normal);
                }
                let raw = strip_quotes(rest.trim());
                let target = self.resolve_path(raw);
                if target.is_dir() {
                    self.cwd = target;
                    Ok(Flow::Normal)
                } else {
                    Err(format!("directory not found: {}", target.display()))
                }
            }
            "use" => {
                let (main, options) = split_comma(rest);
                let raw_path = strip_quotes(main.trim());
                if raw_path.is_empty() {
                    return Err("use requires a filename".to_string());
                }
                let clear = options
                    .split(',')
                    .any(|option| option.trim().eq_ignore_ascii_case("clear"));
                if self.dataset.is_some() && !clear {
                    return Err("data already in memory; specify , clear".to_string());
                }
                let path = self.resolve_path(raw_path);
                let dataset = Dataset::from_dta(&path)?;
                if !quiet {
                    println!("({} observations, {} variables)", dataset.row_count(), dataset.variables.len());
                }
                self.dataset = Some(dataset);
                Ok(Flow::Normal)
            }
            "save" => {
                let (main, options) = split_comma(rest);
                let raw_path = strip_quotes(main.trim());
                if raw_path.is_empty() {
                    return Err("save requires a filename".to_string());
                }
                let replace = options
                    .split(',')
                    .any(|option| option.trim().eq_ignore_ascii_case("replace"));
                let mut path = self.resolve_path(raw_path);
                if path.extension().is_none() {
                    path.set_extension("dta");
                }
                if path.exists() && !replace {
                    return Err(format!("file already exists: {} (specify , replace)", path.display()));
                }
                if let Some(parent) = path.parent() {
                    if !parent.exists() {
                        return Err(format!("directory not found: {}", parent.display()));
                    }
                }
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory to save".to_string())?;
                dataset.to_dta(&path)?;
                if !quiet {
                    println!(
                        "Saved {} ({} observations, {} variables)",
                        path.display(),
                        dataset.row_count(),
                        dataset.variables.len()
                    );
                }
                Ok(Flow::Normal)
            }
            "gen" | "generate" => {
                self.exec_generate(rest)?;
                Ok(Flow::Normal)
            }
            "replace" => {
                self.exec_replace(rest)?;
                Ok(Flow::Normal)
            }
            "drop" => {
                self.exec_drop(rest)?;
                Ok(Flow::Normal)
            }
            "keep" => {
                self.exec_keep(rest)?;
                Ok(Flow::Normal)
            }
            "count" => {
                let count = self.count_rows(rest)?;
                if !quiet {
                    println!("  {count}");
                }
                Ok(Flow::Normal)
            }
            "summarize" | "sum" => {
                self.exec_summarize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabulate" | "tab" => {
                self.exec_tabulate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "list" => Ok(Flow::Normal),
            "label" => {
                self.exec_label(rest)?;
                Ok(Flow::Normal)
            }
            "global" => {
                let (name, value) = split_word(rest);
                if name.is_empty() {
                    return Err("global requires a name".to_string());
                }
                self.globals
                    .insert(name.to_string(), strip_quotes(value.trim()).to_string());
                Ok(Flow::Normal)
            }
            "local" => {
                let (name, value) = split_word(rest);
                if name.is_empty() {
                    return Err("local requires a name".to_string());
                }
                let value = value.trim();
                let value = if let Some(after_eq) = value.strip_prefix('=') {
                    let env = EvalEnv::scalar(&self.options.username, &self.cwd);
                    match evaluate(after_eq.trim(), &env)? {
                        Cell::Number(number) => format_stata_number(number),
                        Cell::String(text) => text,
                        Cell::Missing => ".".to_string(),
                    }
                } else {
                    strip_quotes(value).to_string()
                };
                self.locals.insert(name.to_string(), value);
                Ok(Flow::Normal)
            }
            "display" | "di" => {
                if !quiet {
                    println!("{}", display_text(rest));
                }
                Ok(Flow::Normal)
            }
            "exit" => {
                let code = rest
                    .trim()
                    .split_whitespace()
                    .next()
                    .and_then(|value| value.trim_matches(',').parse::<i32>().ok())
                    .unwrap_or(0);
                Ok(Flow::Exit(code))
            }
            "log" | "sort" | "gsort" | "order" | "compress" | "notes" | "note" | "note:" => {
                Ok(Flow::Normal)
            }
            "do" | "run" | "include" => {
                let raw = strip_quotes(rest.trim());
                if raw.is_empty() {
                    return Err(format!("{command} requires a filename"));
                }
                let path = self.resolve_path(raw);
                if command == "run" {
                    let mut child = Interpreter::new(RunOptions {
                        workdir: self.cwd.clone(),
                        ignore_cd: self.options.ignore_cd,
                        username: self.options.username.clone(),
                        quiet,
                    });
                    child.dataset = self.dataset.take();
                    let result = child.run_file(&path);
                    self.dataset = child.dataset.take();
                    result?;
                } else {
                    self.run_nested(&path, quiet)?;
                }
                Ok(Flow::Normal)
            }
            _ => Err(format!("command '{command}' is not implemented")),
        }
    }

    fn run_nested(&mut self, path: &Path, quiet: bool) -> Result<(), String> {
        let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
        let text = String::from_utf8_lossy(&bytes);
        let lines = prepare_lines(&text);
        let mut index = 0usize;
        let statements = parse_statements(&lines, &mut index, false)?;
        let saved_locals = std::mem::take(&mut self.locals);
        let saved_quiet = self.options.quiet;
        self.options.quiet = quiet || self.options.quiet;
        let result = self.exec_block(&statements);
        self.options.quiet = saved_quiet;
        self.locals = saved_locals;
        match result? {
            Flow::Normal | Flow::Exit(0) => Ok(()),
            Flow::Exit(code) => Err(format!("do-file {} exited with status {code}", path.display())),
        }
    }

    fn exec_generate(&mut self, rest: &str) -> Result<(), String> {
        let (type_name, name, expression, condition) = parse_assignment(rest)?;
        let storage_type = storage_type_from_name(type_name.as_deref())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let row_count = dataset.row_count();
        let mut values = Vec::with_capacity(row_count);

        for row in 0..row_count {
            let assign = if let Some(condition) = &condition {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                evaluate(condition, &env)?.truthy()
            } else {
                true
            };
            if assign {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                values.push(evaluate(&expression, &env)?);
            } else {
                values.push(Cell::Missing);
            }
        }

        self.dataset
            .as_mut()
            .unwrap()
            .add_variable(name, storage_type, values)
    }

    fn exec_replace(&mut self, rest: &str) -> Result<(), String> {
        let (variable, expression, condition) = parse_replace(rest)?;
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let column = dataset.column_index(&variable)?;
        let row_count = dataset.row_count();
        let mut replacements = Vec::new();
        let mut replace_mask = Vec::new();

        for row in 0..row_count {
            let should_replace = if let Some(condition) = &condition {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                evaluate(condition, &env)?.truthy()
            } else {
                true
            };
            replace_mask.push(should_replace);
            if should_replace {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                replacements.push(evaluate(&expression, &env)?);
            } else {
                replacements.push(Cell::Missing);
            }
        }

        for row in 0..row_count {
            if replace_mask[row] {
                dataset.rows[row][column] = replacements[row].clone();
            }
        }
        Ok(())
    }

    fn exec_drop(&mut self, rest: &str) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let rest = rest.trim();
        if let Some(condition) = rest.strip_prefix("if ") {
            let condition = condition.trim().to_string();
            let mut to_drop = Vec::new();
            for row in 0..dataset.row_count() {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                if evaluate(&condition, &env)?.truthy() {
                    to_drop.push(row);
                }
            }
            let mut index = 0usize;
            dataset.rows.retain(|_| {
                let keep = !to_drop.contains(&index);
                index += 1;
                keep
            });
            return Ok(());
        }

        let names = split_names(rest);
        if names.is_empty() {
            return Err("drop requires variable names or an if condition".to_string());
        }
        for name in names {
            dataset.drop_variable(&name)?;
        }
        Ok(())
    }

    fn exec_keep(&mut self, rest: &str) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let rest = rest.trim();
        if let Some(condition) = rest.strip_prefix("if ") {
            let condition = condition.trim().to_string();
            let mut keep_flags = Vec::new();
            for row in 0..dataset.row_count() {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                keep_flags.push(evaluate(&condition, &env)?.truthy());
            }
            let mut index = 0usize;
            dataset.rows.retain(|_| {
                let keep = keep_flags[index];
                index += 1;
                keep
            });
            return Ok(());
        }

        let names = split_names(rest);
        if names.is_empty() {
            return Err("keep requires variable names or an if condition".to_string());
        }
        for name in &names {
            dataset.column_index(name)?;
        }
        let keep_indices: Vec<usize> = dataset
            .variables
            .iter()
            .enumerate()
            .filter(|(_, variable)| names.iter().any(|name| variable.name.eq_ignore_ascii_case(name)))
            .map(|(index, _)| index)
            .collect();
        let new_variables = keep_indices
            .iter()
            .map(|index| dataset.variables[*index].clone())
            .collect();
        dataset.variables = new_variables;
        for row in &mut dataset.rows {
            *row = keep_indices
                .iter()
                .map(|index| row[*index].clone())
                .collect();
        }
        Ok(())
    }

    fn count_rows(&mut self, rest: &str) -> Result<usize, String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let condition = rest.trim().strip_prefix("if ").map(|value| value.trim().to_string());
        let mut count = 0usize;
        for row in 0..dataset.row_count() {
            let matches = if let Some(condition) = &condition {
                let env = EvalEnv::row(dataset, row, &self.options.username, &self.cwd);
                evaluate(condition, &env)?.truthy()
            } else {
                true
            };
            if matches {
                count += 1;
            }
        }
        Ok(count)
    }

    fn exec_summarize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        if quiet {
            return Ok(());
        }
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, _) = split_comma(rest);
        let names = split_names(main);
        let indices: Vec<usize> = if names.is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            names
                .iter()
                .filter_map(|name| dataset.variable_index(name))
                .collect()
        };
        if indices.is_empty() {
            return Ok(());
        }
        println!("    Variable |        Obs        Mean    Std. dev.       Min        Max");
        for index in indices {
            let variable = &dataset.variables[index];
            let mut values = Vec::new();
            for row in &dataset.rows {
                if let Cell::Number(value) = row[index] {
                    values.push(value);
                }
            }
            let count = values.len();
            if count == 0 {
                println!("{:>12} | {:>10}           .", variable.name, 0);
                continue;
            }
            let mean = values.iter().sum::<f64>() / count as f64;
            let variance = values
                .iter()
                .map(|value| (value - mean).powi(2))
                .sum::<f64>()
                / (count.saturating_sub(1).max(1) as f64);
            let sd = variance.sqrt();
            let min = values.iter().copied().fold(f64::INFINITY, f64::min);
            let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "{:>12} | {:>10} {:>11.4} {:>11.4} {:>10.4} {:>10.4}",
                variable.name, count, mean, sd, min, max
            );
        }
        Ok(())
    }

    fn exec_tabulate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        if quiet {
            return Ok(());
        }
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, _) = split_comma(rest);
        let names = split_names(main);
        let Some(name) = names.first() else {
            return Ok(());
        };
        let Some(index) = dataset.variable_index(name) else {
            return Ok(());
        };
        let mut counts: HashMap<String, usize> = HashMap::new();
        for row in &dataset.rows {
            let key = match &row[index] {
                Cell::Missing => ".".to_string(),
                Cell::Number(value) => format_stata_number(*value),
                Cell::String(value) => value.clone(),
            };
            *counts.entry(key).or_insert(0) += 1;
        }
        let mut entries: Vec<_> = counts.into_iter().collect();
        entries.sort_by(|left, right| left.0.cmp(&right.0));
        println!("    {} |      Freq.", name);
        for (value, count) in entries {
            println!("{value:>12} | {count:>10}");
        }
        Ok(())
    }

    fn exec_label(&mut self, rest: &str) -> Result<(), String> {
        let (subcommand, rest) = split_word(rest);
        match subcommand.to_ascii_lowercase().as_str() {
            "variable" => {
                let (name, label) = split_word(rest);
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let index = dataset.column_index(name)?;
                dataset.variables[index].label = strip_quotes(label.trim()).to_string();
                Ok(())
            }
            "data" | "define" | "values" | "drop" | "save" | "list" => {
                // Label metadata enrichment is tracked separately from running transformations.
                Ok(())
            }
            other => Err(format!("label subcommand '{other}' is not implemented")),
        }
    }

    fn resolve_path(&self, raw: &str) -> PathBuf {
        let path = Path::new(raw);
        if path.is_absolute() {
            path.to_path_buf()
        } else {
            self.cwd.join(path)
        }
    }

    fn expand_macros(&self, text: &str) -> String {
        let mut result = text.to_string();

        for (name, value) in &self.globals {
            result = result.replace(&format!("${{{name}}}"), value);
            result = result.replace(&format!("${name}"), value);
        }
        for (name, value) in &self.locals {
            result = result.replace(&format!("${{{name}}}"), value);
            result = result.replace(&format!("${name}"), value);
            result = result.replace(&format!("`{name}'"), value);
        }
        result
    }
}

fn prepare_lines(text: &str) -> Vec<String> {
    let without_blocks = strip_block_comments(text);
    let mut lines = Vec::new();
    let mut current = String::new();

    for raw_line in without_blocks.lines() {
        let trimmed_start = raw_line.trim_start();
        if trimmed_start.starts_with('*') {
            continue;
        }

        let trimmed_end = raw_line.trim_end();
        if let Some(position) = trimmed_end.rfind("///") {
            if trimmed_end[position + 3..].trim().is_empty() {
                current.push_str(trimmed_end[..position].trim_end());
                current.push(' ');
                continue;
            }
        }

        current.push_str(raw_line);
        let cleaned = strip_inline_comment(&current);
        let cleaned = cleaned.trim().to_string();
        if !cleaned.is_empty() {
            lines.push(cleaned);
        }
        current.clear();
    }

    if !current.trim().is_empty() {
        let cleaned = strip_inline_comment(&current).trim().to_string();
        if !cleaned.is_empty() {
            lines.push(cleaned);
        }
    }

    lines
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

fn strip_inline_comment(line: &str) -> String {
    let chars: Vec<char> = line.chars().collect();
    let mut in_string = false;
    let mut index = 0usize;
    while index < chars.len() {
        let ch = chars[index];
        if ch == '"' {
            in_string = !in_string;
            index += 1;
            continue;
        }
        if !in_string && ch == '/' && chars.get(index + 1) == Some(&'/') {
            return chars[..index].iter().collect();
        }
        index += 1;
    }
    line.to_string()
}

fn parse_statements(
    lines: &[String],
    index: &mut usize,
    inside_block: bool,
) -> Result<Vec<Stmt>, String> {
    let mut statements = Vec::new();
    while *index < lines.len() {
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
            return Err("unexpected '}'".to_string());
        }
        if line.starts_with("if ") && line.contains('{') {
            *index += 1;
            let statement = parse_if_block(&line, lines, index)?;
            statements.push(statement);
            continue;
        }
        if line.starts_with("else") {
            return Err(format!("unexpected else: {line}"));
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

fn parse_if_block(
    first_line: &str,
    lines: &[String],
    index: &mut usize,
) -> Result<Stmt, String> {
    let condition = condition_from_if_line(first_line)?;
    let then_body = parse_statements(lines, index, true)?;
    let mut else_body = Vec::new();

    if *index < lines.len() {
        let next = lines[*index].trim().to_string();
        if next.starts_with("else if ") && next.contains('{') {
            let nested_line = next
                .strip_prefix("else ")
                .ok_or_else(|| "invalid else if".to_string())?
                .to_string();
            *index += 1;
            let nested = parse_if_block(&nested_line, lines, index)?;
            else_body.push(nested);
        } else if next.starts_with("else") && next.contains('{') {
            *index += 1;
            else_body = parse_statements(lines, index, true)?;
        }
    }

    Ok(Stmt::If {
        condition,
        then_body,
        else_body,
    })
}

fn condition_from_if_line(line: &str) -> Result<String, String> {
    let open = line
        .rfind('{')
        .ok_or_else(|| format!("invalid if line: {line}"))?;
    if !line[open + 1..].trim().is_empty() {
        return Err(format!("unexpected text after '{{': {line}"));
    }
    let condition = line[..open]
        .trim()
        .strip_prefix("if ")
        .ok_or_else(|| format!("invalid if line: {line}"))?
        .trim();
    if condition.is_empty() {
        return Err(format!("empty if condition: {line}"));
    }
    Ok(condition.to_string())
}

fn strip_prefix_word<'a>(text: &'a str, word: &str) -> Option<&'a str> {
    if text.len() <= word.len() {
        return None;
    }
    if !text[..word.len()].eq_ignore_ascii_case(word) {
        return None;
    }
    let well_formed_prefix = word.len() == 3;
    let next = text[word.len()..].chars().next()?;
    if well_formed_prefix {
        // Short aliases such as "qui" require the next character to be
        // whitespace so we do not accidentally match "quickly".
        if next.is_whitespace() {
            Some(text[word.len()..].trim_start())
        } else {
            None
        }
    } else if next.is_whitespace() || word == "capture" && next == ',' {
        Some(text[word.len()..].trim_start())
    } else {
        None
    }
}

fn split_word(text: &str) -> (&str, &str) {
    let trimmed = text.trim_start();
    if let Some(position) = trimmed.find(char::is_whitespace) {
        (&trimmed[..position], &trimmed[position..])
    } else {
        (trimmed, "")
    }
}

fn split_comma(text: &str) -> (&str, &str) {
    let mut in_string = false;
    for (index, ch) in text.char_indices() {
        if ch == '"' {
            in_string = !in_string;
        } else if ch == ',' && !in_string {
            return (&text[..index], &text[index + 1..]);
        }
    }
    (text, "")
}

fn strip_quotes(text: &str) -> &str {
    let trimmed = text.trim();
    if trimmed.len() >= 2 && trimmed.starts_with('"') && trimmed.ends_with('"') {
        &trimmed[1..trimmed.len() - 1]
    } else if trimmed.len() >= 1 && trimmed.starts_with('"') {
        &trimmed[1..]
    } else {
        trimmed
    }
}

fn split_names(text: &str) -> Vec<String> {
    let mut names = Vec::new();
    let mut current = String::new();
    let mut in_string = false;
    for ch in text.chars() {
        if ch == '"' {
            in_string = !in_string;
        } else if !in_string && (ch.is_whitespace() || ch == ',') {
            if !current.is_empty() {
                names.push(std::mem::take(&mut current));
            }
        } else {
            current.push(ch);
        }
    }
    if !current.is_empty() {
        names.push(current);
    }
    names
}

fn parse_assignment(
    rest: &str,
) -> Result<(Option<String>, String, String, Option<String>), String> {
    let trimmed = rest.trim();
    let (first, after_first) = split_word(trimmed);
    let (type_name, after_type) = if is_type_name(first) {
        (Some(first.to_string()), after_first.trim_start())
    } else {
        (None, trimmed)
    };
    let (name, after_name) = split_word(after_type);
    let name = name.trim();
    if name.is_empty() {
        return Err("generate requires a variable name".to_string());
    }
    let after_name = after_name.trim_start();
    let after_eq = after_name
        .strip_prefix('=')
        .ok_or_else(|| format!("generate '{name}' requires '='"))?
        .trim();
    let (expression, condition) = split_expr_qualifiers(after_eq)?;
    Ok((type_name, name.to_string(), expression, condition))
}

fn parse_replace(rest: &str) -> Result<(String, String, Option<String>), String> {
    let (name, after_name) = split_word(rest.trim());
    let after_name = after_name.trim_start();
    let after_eq = after_name
        .strip_prefix('=')
        .ok_or_else(|| format!("replace '{name}' requires '='"))?
        .trim();
    let (expression, condition) = split_expr_qualifiers(after_eq)?;
    Ok((name.to_string(), expression, condition))
}

fn split_expr_qualifiers(text: &str) -> Result<(String, Option<String>), String> {
    let chars: Vec<char> = text.chars().collect();
    let mut in_string = false;
    let mut paren_depth = 0usize;
    let mut bracket_depth = 0usize;
    let mut qualifier_start = None;
    let mut index = 0usize;

    while index < chars.len() {
        let ch = chars[index];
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
        if paren_depth == 0 && bracket_depth == 0 && ch.is_whitespace() {
            let mut end = index;
            while end < chars.len() && chars[end].is_whitespace() {
                end += 1;
            }
            if end + 2 <= chars.len() {
                let word: String = chars[end..(end + 2).min(chars.len())].iter().collect();
                if (word.eq_ignore_ascii_case("if") || word.eq_ignore_ascii_case("in"))
                    && (end + 2 == chars.len() || chars[end + 2].is_whitespace())
                {
                    qualifier_start = Some((index, end, word.to_ascii_lowercase()));
                    break;
                }
            }
        }
        index += 1;
    }

    match qualifier_start {
        None => Ok((text.trim().to_string(), None)),
        Some((start, _, qualifier)) => {
            let expression = chars[..start].iter().collect::<String>().trim().to_string();
            let after = chars[start..].iter().collect::<String>();
            let after = after.trim_start();
            let after = after[qualifier.len()..].trim_start().to_string();
            if qualifier == "in" {
                // Row-range qualifiers are not needed for the initial data
                // transformations; keep them out of the expression silently.
                return Ok((expression, None));
            }
            Ok((expression, Some(after)))
        }
    }
}

fn is_type_name(name: &str) -> bool {
    let lower = name.to_ascii_lowercase();
    matches!(
        lower.as_str(),
        "byte" | "int" | "long" | "float" | "double"
    ) || (lower.starts_with("str") && lower[3..].chars().all(|ch| ch.is_ascii_digit()))
}

fn storage_type_from_name(name: Option<&str>) -> Result<VariableType, String> {
    match name.map(|value| value.to_ascii_lowercase()) {
        None => Ok(VariableType::Float),
        Some(name) => match name.as_str() {
            "byte" => Ok(VariableType::Byte),
            "int" => Ok(VariableType::Int),
            "long" => Ok(VariableType::Long),
            "float" => Ok(VariableType::Float),
            "double" => Ok(VariableType::Double),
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

fn display_text(rest: &str) -> String {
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

fn format_stata_number(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{value:.0}")
    } else {
        format!("{value}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_nested_if_else() {
        let lines = prepare_lines(
            r#"
if c(username) == "a" {
    display "a"
}
else if c(username) == "b" {
    display "b"
}
else {
    display "c"
}
"#,
        );
        let mut index = 0;
        let statements = parse_statements(&lines, &mut index, false).unwrap();
        assert_eq!(statements.len(), 1);
        assert!(matches!(statements[0], Stmt::If { .. }));
    }

    #[test]
    fn strips_comments_and_continuations() {
        let lines = prepare_lines(
            r#"
* comment
display "hello" // trailing
display "one" ///
    "two"
"#,
        );
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0], "display \"hello\"");
        assert_eq!(
            lines[1].split_whitespace().collect::<Vec<_>>(),
            vec!["display", "\"one\"", "\"two\""]
        );
    }

    #[test]
    fn parses_generate_expression_and_condition() {
        let (type_name, name, expression, condition) =
            parse_assignment("byte finished_hs = schooling >= 12 if !missing(schooling)").unwrap();
        assert_eq!(type_name.as_deref(), Some("byte"));
        assert_eq!(name, "finished_hs");
        assert_eq!(expression, "schooling >= 12");
        assert_eq!(condition.as_deref(), Some("!missing(schooling)"));
    }

    #[test]
    fn runs_intro_cleaning_script_and_preserves_cleaning_rules() {
        let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("corpus/projects/intro-to-stata/files");
        let target = std::env::temp_dir().join(format!(
            "dodo-run-intro-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        copy_dir(&source, &target).unwrap();

        let input = Dataset::from_dta(&target.join("data/simulated/wage_survey_raw.dta")).unwrap();
        let mut interpreter = Interpreter::new(RunOptions {
            workdir: target.clone(),
            ignore_cd: true,
            username: "adefebriady".to_string(),
            quiet: true,
        });
        interpreter
            .run_file(&target.join("code/02_cleaning_missings.do"))
            .unwrap();

        let output = Dataset::from_dta(&target.join("data/simulated/wage_survey_clean.dta")).unwrap();
        assert_eq!(output.variables.len(), 10);
        assert!(output.variable_index("lhwage").is_none());
        assert_eq!(output.row_count(), input.row_count());
        assert_eq!(output.value_labels.len(), input.value_labels.len());
        assert_eq!(output.variables[0].label, input.variables[0].label);

        let input_col = input.column_index("hwage").unwrap();
        let output_col = output.column_index("hwage").unwrap();
        let mut expected_missing = 0usize;
        for (input_row, output_row) in input.rows.iter().zip(&output.rows) {
            let should_be_missing = match &input_row[input_col] {
                Cell::Missing => true,
                Cell::Number(value) => *value > 1_000_000.0 || *value <= 100.0,
                Cell::String(_) => false,
            };
            if should_be_missing {
                expected_missing += 1;
                assert_eq!(output_row[output_col], Cell::Missing);
            } else {
                assert_eq!(output_row[output_col], input_row[input_col]);
            }
        }
        assert!(expected_missing > 0);

        fs::remove_dir_all(&target).ok();
    }

    fn copy_dir(source: &Path, target: &Path) -> std::io::Result<()> {
        fs::create_dir_all(target)?;
        for entry in fs::read_dir(source)? {
            let entry = entry?;
            let path = entry.path();
            if entry.file_type()?.is_dir() {
                copy_dir(&path, &target.join(entry.file_name()))?;
            } else if entry.file_type()?.is_file() {
                fs::copy(&path, target.join(entry.file_name()))?;
            }
        }
        Ok(())
    }
}
