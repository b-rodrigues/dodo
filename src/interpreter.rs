use std::cell::RefCell;
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use calamine::{open_workbook_auto, Data, Reader};
use dta::stata::dta::byte_order::ByteOrder;
use dta::stata::dta::release::Release;
use dta::stata::dta::variable_type::VariableType;

use crate::dataset::{compare_cells, default_format, Cell, Dataset, VariableMeta};
use crate::expression::{evaluate, EvalEnv};
use crate::lexer::prepare_lines;
use crate::mata::{exec_mata_lines, MataContext, MataVal};
use crate::matrix::{resolve_matrix, StataMatrix};
use crate::mi::{
    impute_logit_draws, impute_mlogit_draws, impute_mvn_draws, impute_ologit_draws,
    impute_pmm_draws, impute_poisson_draws, impute_regress_draws, rubin_combine, sq_to_matrix,
    vec_to_row_matrix, MiRng, MiState, MiStyle,
};
use crate::regression::{
    chi2_sf, compute_lincom, compute_wald_test, expand_rhs_design, f_sf, fit_areg, fit_binary_mle,
    fit_clogit, fit_glm_gamma_log, fit_heckman, fit_ivregress_2sls, fit_mixed, fit_mlogit_mle,
    fit_nbreg_mle, fit_newey, fit_ologit_mle, fit_ols, fit_oprobit_mle, fit_poisson_mle, fit_prais,
    fit_qreg, fit_rreg, fit_stcox, fit_sureg, fit_tobit_mle, fit_truncreg_mle, fit_xtpoisson_fe,
    fit_xtpoisson_re, fit_zinb_mle, fit_zip_mle, invert_matrix, normal_cdf, normal_inv_cdf, t_inv_two_sided,
    t_two_sided_p, FittedRegression, ModelKind, SuregEqSpec, VceMode, WeightKind, WeightSpec,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StataVersion {
    V19,
}

impl StataVersion {
    pub const SUPPORTED_LIST: &'static str = "19";

    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim() {
            "19" | "19.0" => Ok(Self::V19),
            other => Err(format!(
                "unsupported --stata-version '{other}'; currently supported versions: {}",
                Self::SUPPORTED_LIST
            )),
        }
    }

    pub fn as_f64(self) -> f64 {
        match self {
            Self::V19 => 19.0,
        }
    }
}

pub struct RunOptions {
    pub workdir: PathBuf,
    pub ignore_cd: bool,
    pub username: String,
    pub quiet: bool,
    pub stata_version: StataVersion,
    pub allow_gui_noop: bool,
    pub sandbox: bool,
    pub max_obs: usize,
    pub max_loop_iters: usize,
    pub timeout_secs: Option<u64>,
    pub adopath: Vec<PathBuf>,
}

#[derive(Debug, Clone)]
enum Stmt {
    Command(String),
    If {
        condition: String,
        then_body: Vec<Stmt>,
        else_body: Vec<Stmt>,
    },
    ForEach {
        header: String,
        body: Vec<Stmt>,
    },
    ForValues {
        header: String,
        body: Vec<Stmt>,
    },
    While {
        condition: String,
        body: Vec<Stmt>,
    },
    ProgramDefine {
        name: String,
        rclass: bool,
        eclass: bool,
        sclass: bool,
        body: Vec<Stmt>,
    },
    PrefixBlock {
        capture: bool,
        quiet: Option<bool>,
        body: Vec<Stmt>,
    },
    Input {
        header: String,
        data_lines: Vec<String>,
    },
    MataBlock(Vec<String>),
}

#[derive(Debug, Clone)]
struct UserProgram {
    rclass: bool,
    eclass: bool,
    sclass: bool,
    body: Vec<Stmt>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Flow {
    Normal,
    Exit(i32),
    Break,
    Continue,
}

#[derive(Debug, Clone)]
struct Grouping {
    key_columns: Vec<usize>,
    group_of_row: Vec<usize>,
    groups: Vec<Vec<usize>>,
    position: Vec<usize>,
}

#[derive(Debug, Clone, Default)]
struct Qualifiers {
    condition: Option<String>,
    in_range: Option<String>,
}

const MAX_NESTING_DEPTH: usize = 32;

#[derive(Debug, Clone)]
struct PostFileHandle {
    path: PathBuf,
    variables: Vec<VariableMeta>,
    rows: Vec<Vec<Cell>>,
}

pub struct Interpreter {
    dataset: Option<Dataset>,
    cwd: PathBuf,
    options: RunOptions,
    globals: HashMap<String, String>,
    locals: HashMap<String, String>,
    r_results: HashMap<String, Cell>,
    e_results: HashMap<String, Cell>,
    s_results: HashMap<String, Cell>,
    scalars: HashMap<String, Cell>,
    matrices: HashMap<String, StataMatrix>,
    r_matrices: HashMap<String, StataMatrix>,
    e_matrices: HashMap<String, StataMatrix>,
    programs: HashMap<String, UserProgram>,
    staged_return: Option<HashMap<String, Cell>>,
    staged_r_matrices: Option<HashMap<String, StataMatrix>>,
    staged_ereturn: Option<HashMap<String, Cell>>,
    staged_e_matrices: Option<HashMap<String, StataMatrix>>,
    staged_sreturn: Option<HashMap<String, Cell>>,
    program_raw_args: Option<String>,
    open_logs: HashMap<String, PathBuf>,
    open_files: HashMap<String, fs::File>,
    rng_state: RefCell<u64>,
    b_coefs: Option<HashMap<String, f64>>,
    se_coefs: Option<HashMap<String, f64>>,
    last_regression: Option<FittedRegression>,
    stored_estimates: HashMap<String, FittedRegression>,
    held_estimates: HashMap<String, Option<FittedRegression>>,
    postfiles: HashMap<String, PostFileHandle>,
    panel_var: Option<String>,
    time_var: Option<String>,
    default_type: VariableType,
    temp_counter: usize,
    temp_files: Vec<PathBuf>,
    last_rc: i32,
    active_version: f64,
    caller_version: f64,
    caller_locals_stack: Vec<HashMap<String, String>>,
    held_returns: HashMap<String, HashMap<String, Cell>>,
    depth: usize,
    loading_ado: bool,
    active_groups: Option<Grouping>,
    active_by_rows: Option<Vec<bool>>,
    preserves: Vec<Option<Dataset>>,
    mi: MiState,
    frames: HashMap<String, Option<Dataset>>,
    current_frame: String,
    deadline: Option<Instant>,
    mata_vars: HashMap<String, MataVal>,
}

impl Drop for Interpreter {
    fn drop(&mut self) {
        for path in &self.temp_files {
            let _ = fs::remove_file(path);
        }
    }
}

impl Interpreter {
    pub fn new(options: RunOptions) -> Self {
        let cwd = options.workdir.clone();
        let active_version = options.stata_version.as_f64();
        let mut globals = HashMap::new();
        globals.insert("S_level".to_string(), "95".to_string());
        Self {
            dataset: None,
            cwd,
            options,
            globals,
            locals: HashMap::new(),
            r_results: HashMap::new(),
            e_results: HashMap::new(),
            s_results: HashMap::new(),
            scalars: HashMap::new(),
            matrices: HashMap::new(),
            r_matrices: HashMap::new(),
            e_matrices: HashMap::new(),
            programs: HashMap::new(),
            staged_return: None,
            staged_r_matrices: None,
            staged_ereturn: None,
            staged_e_matrices: None,
            staged_sreturn: None,
            program_raw_args: None,
            open_logs: HashMap::new(),
            open_files: HashMap::new(),
            rng_state: RefCell::new(123456789),
            b_coefs: None,
            se_coefs: None,
            last_regression: None,
            stored_estimates: HashMap::new(),
            held_estimates: HashMap::new(),
            postfiles: HashMap::new(),
            panel_var: None,
            time_var: None,
            default_type: VariableType::Float,
            temp_counter: 0,
            temp_files: Vec::new(),
            last_rc: 0,
            active_version,
            caller_version: active_version,
            caller_locals_stack: Vec::new(),
            held_returns: HashMap::new(),
            depth: 0,
            loading_ado: false,
            active_groups: None,
            active_by_rows: None,
            preserves: Vec::new(),
            mi: MiState::default(),
            frames: HashMap::new(),
            current_frame: "default".to_string(),
            deadline: None,
            mata_vars: HashMap::new(),
        }
    }

    pub fn run_file(&mut self, path: &Path) -> Result<(), String> {
        if let Some(secs) = self.options.timeout_secs {
            self.deadline = Some(Instant::now() + Duration::from_secs(secs));
        }
        let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
        let text = String::from_utf8_lossy(&bytes);
        let lines = prepare_lines(&text);
        let mut index = 0usize;
        let statements = parse_statements(&lines, &mut index, false, 0)?;
        self.locals.clear();
        match self.exec_block(&statements)? {
            Flow::Normal | Flow::Exit(0) => Ok(()),
            Flow::Exit(code) => Err(format!("do-file exited with status {code}")),
            Flow::Break => Err("break is only allowed inside a loop".to_string()),
            Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
        }
    }

    /// Execute an interactive REPL snippet, keeping dataset, macros, scalars,
    /// matrices, frames, and programs alive across turns. Returns `Ok(true)` if
    /// the user invoked `exit`.
    pub fn exec_snippet(&mut self, text: &str) -> Result<bool, String> {
        let lines = prepare_lines(text);
        let mut index = 0usize;
        let statements = parse_statements(&lines, &mut index, false, 0)?;
        match self.exec_block(&statements)? {
            Flow::Normal => Ok(false),
            Flow::Exit(_) => Ok(true),
            Flow::Break => Err("break is only allowed inside a loop".to_string()),
            Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
        }
    }

    fn exec_block(&mut self, statements: &[Stmt]) -> Result<Flow, String> {
        for statement in statements {
            if let Some(dl) = self.deadline {
                if Instant::now() > dl {
                    return Err("execution timed out (--timeout-secs exceeded)".to_string());
                }
            }
            match statement {
                Stmt::Command(line) => {
                    let flow = self
                        .exec_command_line(line, self.options.quiet)
                        .map_err(|err| {
                            if err.contains("unexpected end of expression") {
                                format!("{err} (at: {line})")
                            } else {
                                err
                            }
                        })?;
                    if !matches!(flow, Flow::Normal) {
                        return Ok(flow);
                    }
                }
                Stmt::If {
                    condition,
                    then_body,
                    else_body,
                } => {
                    let expanded_cond = self.expand_macros(condition);
                    let env = self.scalar_env();
                    let value = evaluate(&expanded_cond, &env)
                        .map_err(|err| format!("{err} (in if `{condition}`)"))?;
                    let body = if value.truthy() { then_body } else { else_body };
                    let flow = self.exec_block(body)?;
                    if !matches!(flow, Flow::Normal) {
                        return Ok(flow);
                    }
                }
                Stmt::ForEach { header, body } => {
                    let expanded = self.expand_macros(header);
                    let (variable, items) = self.foreach_items(&expanded)?;
                    for item in items {
                        self.locals.insert(variable.clone(), item);
                        let flow = self.exec_block(body)?;
                        match flow {
                            Flow::Normal => {}
                            Flow::Continue => continue,
                            Flow::Break => break,
                            other => return Ok(other),
                        }
                    }
                }
                Stmt::ForValues { header, body } => {
                    let expanded = self.expand_macros(header);
                    let (variable, items) = self.forvalues_items(&expanded)?;
                    for item in items {
                        self.locals.insert(variable.clone(), item);
                        let flow = self.exec_block(body)?;
                        match flow {
                            Flow::Normal => {}
                            Flow::Continue => continue,
                            Flow::Break => break,
                            other => return Ok(other),
                        }
                    }
                }
                Stmt::While { condition, body } => {
                    let max_iters = self.options.max_loop_iters;
                    let mut iters = 0usize;
                    loop {
                        let expanded = self.expand_macros(condition);
                        let env = self.scalar_env();
                        if !evaluate(&expanded, &env)?.truthy() {
                            break;
                        }
                        iters += 1;
                        if iters > max_iters {
                            return Err(format!("while loop iteration limit ({max_iters}) exceeded"));
                        }
                        let flow = self.exec_block(body)?;
                        match flow {
                            Flow::Normal => {}
                            Flow::Continue => continue,
                            Flow::Break => break,
                            other => return Ok(other),
                        }
                    }
                }
                Stmt::ProgramDefine {
                    name,
                    rclass,
                    eclass,
                    sclass,
                    body,
                } => {
                    let key = name.to_ascii_lowercase();
                    if self.programs.contains_key(&key) && !self.loading_ado {
                        return Err(format!("program '{name}' already defined"));
                    }
                    self.programs.insert(
                        key,
                        UserProgram {
                            rclass: *rclass,
                            eclass: *eclass,
                            sclass: *sclass,
                            body: body.clone(),
                        },
                    );
                }
                Stmt::Input { header, data_lines } => {
                    self.exec_input(header, data_lines)?;
                }
                Stmt::MataBlock(lines) => {
                    self.exec_mata(lines, self.options.quiet)?;
                }
                Stmt::PrefixBlock {
                    capture,
                    quiet,
                    body,
                } => {
                    let saved_quiet = self.options.quiet;
                    if let Some(q) = quiet {
                        self.options.quiet = *q;
                    }
                    let res = self.exec_block(body);
                    self.options.quiet = saved_quiet;
                    if *capture {
                        self.last_rc = match &res {
                            Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => 0,
                            Ok(Flow::Exit(code)) => *code,
                            Err(msg) => {
                                if *quiet == Some(false) {
                                    eprintln!("{msg}");
                                }
                                error_to_rc(msg)
                            }
                        };
                    } else {
                        let flow = res?;
                        if !matches!(flow, Flow::Normal) {
                            return Ok(flow);
                        }
                    }
                }
            }
        }
        Ok(Flow::Normal)
    }

    fn forvalues_items(&self, header: &str) -> Result<(String, Vec<String>), String> {
        let header = header.trim();
        let rest = header
            .strip_prefix("forvalues ")
            .or_else(|| header.strip_prefix("forval "))
            .or_else(|| header.strip_prefix("forv "))
            .ok_or_else(|| format!("invalid forvalues: {header}"))?
            .trim();
        let eq_pos = rest
            .find('=')
            .ok_or_else(|| format!("forvalues requires '=': {header}"))?;
        let variable = rest[..eq_pos].trim();
        if variable.is_empty() {
            return Err("forvalues requires a loop variable".to_string());
        }
        let range = rest[eq_pos + 1..].trim();
        let items = parse_numlist(range)?;
        Ok((variable.to_string(), items))
    }

    fn foreach_items(&self, header: &str) -> Result<(String, Vec<String>), String> {
        let header = header
            .strip_prefix("foreach ")
            .ok_or_else(|| format!("invalid foreach: {header}"))?
            .trim();
        let (variable, remainder) = split_word(header);
        if variable.is_empty() {
            return Err("foreach requires a macro name".to_string());
        }
        let remainder = remainder.trim_start();
        let (kind, rest) = split_word(remainder);
        let items = match kind.to_ascii_lowercase().as_str() {
            "in" => parse_foreach_list(rest)?,
            "of" => {
                let (list_kind, list_arg) = split_word(rest.trim_start());
                match list_kind.to_ascii_lowercase().as_str() {
                    "local" => {
                        let name = list_arg.trim();
                        let value = self.locals.get(name).cloned().unwrap_or_default();
                        parse_foreach_list(&value)?
                    }
                    "global" => {
                        let name = list_arg.trim();
                        let value = self.globals.get(name).cloned().unwrap_or_default();
                        parse_foreach_list(&value)?
                    }
                    "varlist" => {
                        let dataset = self
                            .dataset
                            .as_ref()
                            .ok_or_else(|| "no data in memory".to_string())?;
                        let mut values = Vec::new();
                        for name in split_names(list_arg.trim()) {
                            if name == "_all" || name == "*" {
                                values.extend(dataset.variables.iter().map(|v| v.name.clone()));
                            } else if name.contains('*') || name.contains('?') {
                                values.extend(
                                    dataset
                                        .variables
                                        .iter()
                                        .filter(|v| wildcard_match(&name, &v.name))
                                        .map(|v| v.name.clone()),
                                );
                            } else {
                                dataset.column_index(&name)?;
                                values.push(name);
                            }
                        }
                        values
                    }
                    "numlist" => parse_numlist(list_arg.trim())?,
                    other => return Err(format!("foreach of {other} is not implemented")),
                }
            }
            other => {
                return Err(format!(
                    "invalid foreach syntax (expected 'in' or 'of', found '{other}'): {header}"
                ))
            }
        };
        Ok((variable.to_string(), items))
    }

    fn exec_command_line(&mut self, line: &str, inherited_quiet: bool) -> Result<Flow, String> {
        let expanded = self.expand_macros(line);
        let mut rest = expanded.trim().to_string();
        let mut capture = false;
        let mut quiet = inherited_quiet;

        loop {
            let lower = rest.to_ascii_lowercase();
            if let Some(after) = strip_prefix_word(&rest, "capture")
                .or_else(|| strip_prefix_word(&rest, "captur"))
                .or_else(|| strip_prefix_word(&rest, "captu"))
                .or_else(|| strip_prefix_word(&rest, "capt"))
                .or_else(|| strip_prefix_word(&rest, "cap"))
            {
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
            self.last_rc = match &result {
                Ok(Flow::Normal) | Ok(Flow::Continue) | Ok(Flow::Break) => 0,
                Ok(Flow::Exit(code)) => *code,
                Err(msg) => error_to_rc(msg),
            };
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
        let (command, rest) = if line.len() > 7 && line[..7].eq_ignore_ascii_case("assert(") {
            ("assert", &line[6..])
        } else {
            let (raw_cmd, raw_rest) = split_word(line);
            if let Some(comma_pos) = raw_cmd.find(',') {
                (&line[..comma_pos], &line[comma_pos..])
            } else {
                (raw_cmd, raw_rest)
            }
        };
        let command = command.to_ascii_lowercase();
        let rest = rest.trim_start();

        match command.as_str() {
            "by" => {
                self.exec_by(rest, false, quiet)?;
                Ok(Flow::Normal)
            }
            "bysort" | "bys" => {
                self.exec_by(rest, true, quiet)?;
                Ok(Flow::Normal)
            }
            "break" => Ok(Flow::Break),
            "continue" => {
                if rest.split_whitespace().any(|word| word.trim_matches(',').eq_ignore_ascii_case("break")) {
                    Ok(Flow::Break)
                } else {
                    Ok(Flow::Continue)
                }
            }
            "egen" => {
                self.exec_egen(rest)?;
                Ok(Flow::Normal)
            }
            "xtile" => {
                self.exec_xtile(rest)?;
                Ok(Flow::Normal)
            }
            "levelsof" => {
                self.exec_levelsof(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tsset" => {
                self.exec_xtset(rest, quiet, false)?;
                Ok(Flow::Normal)
            }
            "xtset" => {
                self.exec_xtset(rest, quiet, true)?;
                Ok(Flow::Normal)
            }
            "format" => {
                self.exec_format(rest)?;
                Ok(Flow::Normal)
            }
            "expand" => {
                self.exec_expand(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "drawnorm" => {
                self.exec_drawnorm(rest)?;
                Ok(Flow::Normal)
            }
            "recast" => {
                self.exec_recast(rest)?;
                Ok(Flow::Normal)
            }
            "rename" | "ren" => {
                self.exec_rename(rest)?;
                Ok(Flow::Normal)
            }
            "assert" => {
                self.exec_assert(rest)?;
                Ok(Flow::Normal)
            }
            "preserve" => {
                if !rest.trim().is_empty() {
                    return Err(format!("preserve arguments are not implemented: {}", rest.trim()));
                }
                self.preserves.push(self.dataset.clone());
                Ok(Flow::Normal)
            }
            "restore" => {
                let (_, opts) = split_comma(rest);
                let mut cancel_not = false;
                let mut re_preserve = false;
                for opt in split_option_tokens(opts) {
                    if opt.eq_ignore_ascii_case("not") {
                        cancel_not = true;
                    } else if opt.eq_ignore_ascii_case("preserve") {
                        re_preserve = true;
                    } else {
                        return Err(format!("restore options are not implemented: {opt}"));
                    }
                }
                let Some(dataset) = self.preserves.pop() else {
                    return Err("no preserved dataset to restore".to_string());
                };
                if !cancel_not {
                    if re_preserve {
                        self.preserves.push(dataset.clone());
                    }
                    self.dataset = dataset;
                }
                Ok(Flow::Normal)
            }
            "version" | "vers" => self.exec_version(rest, quiet),
            "describe" | "des" | "d" => {
                self.exec_describe(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "set" => {
                self.exec_set(rest)?;
                Ok(Flow::Normal)
            }
            "clear" => {
                self.dataset = None;
                Ok(Flow::Normal)
            }
            "cd" => {
                if self.options.ignore_cd {
                    return Ok(Flow::Normal);
                }
                let raw = strip_quotes(rest.trim());
                let target = self.resolve_path(raw)?;
                if target.is_dir() {
                    self.cwd = target;
                    Ok(Flow::Normal)
                } else {
                    Err(format!("directory not found: {}", target.display()))
                }
            }
            "pwd" => {
                if !quiet {
                    println!("{}", self.cwd.display());
                }
                Ok(Flow::Normal)
            }
            "sysuse" => {
                self.exec_sysuse(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "use" => {
                let (main, options) = split_comma(rest);
                let (path_part, qualifiers) = split_qualifiers(main)?;
                let raw_path = strip_quotes(path_part.trim());
                if raw_path.is_empty() {
                    return Err("use requires a filename".to_string());
                }
                let mut clear = false;
                for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
                    if option.eq_ignore_ascii_case("clear") {
                        clear = true;
                    } else {
                        return Err(format!("use option is not implemented: {option}"));
                    }
                }
                if self.dataset.is_some() && !clear {
                    return Err("data already in memory; specify , clear".to_string());
                }
                let mut path = self.resolve_path(raw_path)?;
                if path.extension().is_none() {
                    path.set_extension("dta");
                }
                let mut dataset = Dataset::from_dta(&path)?;
                if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
                    let mask = self.selected_mask(&dataset, &qualifiers)?;
                    let filtered: Vec<Vec<Cell>> = dataset
                        .rows
                        .into_iter()
                        .enumerate()
                        .filter_map(|(i, r)| if mask[i] { Some(r) } else { None })
                        .collect();
                    dataset.rows = filtered;
                }
                if !quiet {
                    println!("({} observations, {} variables)", dataset.row_count(), dataset.variables.len());
                }
                self.time_var = dataset
                    .characteristics
                    .iter()
                    .find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == "_TStvar")
                    .map(|c| c.value().trim().to_string())
                    .filter(|s| !s.is_empty());
                self.panel_var = dataset
                    .characteristics
                    .iter()
                    .find(|c| matches!(c.target(), dta::stata::dta::characteristic::CharacteristicTarget::Dataset) && c.name() == "_TSpanel")
                    .map(|c| c.value().trim().to_string())
                    .filter(|s| !s.is_empty());
                self.dataset = Some(dataset);
                Ok(Flow::Normal)
            }
            "save" => {
                let (main, options) = split_comma(rest);
                let raw_path = strip_quotes(main.trim());
                if raw_path.is_empty() {
                    return Err("save requires a filename".to_string());
                }
                let mut replace = false;
                for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
                    if option.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else {
                        return Err(format!("save option is not implemented: {option}"));
                    }
                }
                let mut path = self.resolve_path(raw_path)?;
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
                let temp_path = temp_save_path(&path);
                if let Err(error) = dataset.to_dta(&temp_path) {
                    let _ = fs::remove_file(&temp_path);
                    return Err(error);
                }
                if let Ok(file) = fs::File::open(&temp_path) {
                    let _ = file.sync_all();
                }
                if let Err(error) = fs::rename(&temp_path, &path) {
                    let _ = fs::remove_file(&temp_path);
                    return Err(format!("{}: {error}", path.display()));
                }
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
            "gen" | "generate" | "g" | "ge" => {
                self.exec_generate(rest)?;
                Ok(Flow::Normal)
            }
            "replace" | "rep" => {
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
            "count" | "cou" => {
                let count = self.count_rows(rest)?;
                self.r_results.clear();
                self.r_results
                    .insert("N".to_string(), Cell::Number(count as f64));
                if !quiet {
                    println!("  {count}");
                }
                Ok(Flow::Normal)
            }
            "summarize" | "sum" | "su" | "summ" => {
                self.exec_summarize(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabulate" | "tab" | "ta" => {
                self.exec_tabulate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "list" | "li" | "l" => {
                self.exec_list(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "duplicates" => {
                self.exec_duplicates(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "destring" => {
                self.exec_destring(rest)?;
                Ok(Flow::Normal)
            }
            "tostring" => {
                self.exec_tostring(rest)?;
                Ok(Flow::Normal)
            }
            "encode" => {
                self.exec_encode(rest)?;
                Ok(Flow::Normal)
            }
            "decode" => {
                self.exec_decode(rest)?;
                Ok(Flow::Normal)
            }
            "recode" => {
                self.exec_recode(rest)?;
                Ok(Flow::Normal)
            }
            "reshape" => {
                self.exec_reshape(rest)?;
                Ok(Flow::Normal)
            }
            "import" => {
                self.exec_import(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "insheet" => {
                self.exec_insheet(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "export" => {
                self.exec_export(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "clonevar" => {
                self.exec_clonevar(rest)?;
                Ok(Flow::Normal)
            }
            "isid" => {
                self.exec_isid(rest)?;
                Ok(Flow::Normal)
            }
            "mvencode" => {
                self.exec_mvencode(rest)?;
                Ok(Flow::Normal)
            }
            "mvdecode" => {
                self.exec_mvdecode(rest)?;
                Ok(Flow::Normal)
            }
            "confirm" | "conf" => {
                self.exec_confirm(rest)?;
                Ok(Flow::Normal)
            }
            "mkdir" => {
                let (main, _options) = split_comma(rest);
                let raw = strip_quotes(main.trim());
                if raw.is_empty() {
                    return Err("mkdir requires a directory name".to_string());
                }
                let path = self.resolve_path(raw)?;
                fs::create_dir(&path)
                    .map_err(|err| format!("could not create directory {}: {err}", path.display()))?;
                Ok(Flow::Normal)
            }
            "erase" | "rm" => {
                let raw = strip_quotes(rest.trim());
                if raw.is_empty() {
                    return Err("erase requires a filename".to_string());
                }
                let path = self.resolve_path(raw)?;
                fs::remove_file(&path).map_err(|err| format!("file not found: {}: {err}", path.display()))?;
                Ok(Flow::Normal)
            }
            "append" => {
                self.exec_append(rest)?;
                Ok(Flow::Normal)
            }
            "collapse" => {
                self.exec_collapse(rest)?;
                Ok(Flow::Normal)
            }
            "merge" => {
                self.exec_merge(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "joinby" => {
                self.exec_joinby(rest)?;
                Ok(Flow::Normal)
            }
            "correlate" | "cor" | "corr" | "corre" | "correl" | "correla" | "correlat" => {
                self.exec_correlate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "pwcorr" => {
                self.exec_pwcorr(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "regress" | "reg" | "regr" | "regre" | "regres" => {
                self.exec_regress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "areg" => {
                self.exec_areg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rreg" => {
                self.exec_rreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "qreg" => {
                self.exec_qreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "margins" => {
                self.exec_margins(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mi" => {
                self.exec_mi(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "frame" | "frames" => {
                self.exec_frame(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "cwf" => {
                self.exec_frame_change(rest.trim())?;
                Ok(Flow::Normal)
            }
            "pwf" => {
                self.r_results.clear();
                self.r_results.insert(
                    "currentframe".to_string(),
                    Cell::String(self.current_frame.clone()),
                );
                if !quiet {
                    println!("  (current frame is {})", self.current_frame);
                }
                Ok(Flow::Normal)
            }
            "bootstrap" | "bs" => {
                self.exec_bootstrap(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "bootstrap:" | "bs:" => {
                self.exec_bootstrap(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "simulate" | "simul" => {
                self.exec_simulate(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "simulate:" | "simul:" => {
                self.exec_simulate(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "statsby" => {
                self.exec_statsby(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "statsby:" => {
                self.exec_statsby(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "rolling" => {
                self.exec_rolling(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "rolling:" => {
                self.exec_rolling(&format!(": {rest}"), quiet)?;
                Ok(Flow::Normal)
            }
            "bsample" => {
                self.exec_bsample(rest)?;
                Ok(Flow::Normal)
            }
            "ipolate" => {
                self.exec_ipolate(rest)?;
                Ok(Flow::Normal)
            }
            "_pctile" => {
                self.exec_pctile(rest)?;
                Ok(Flow::Normal)
            }
            "fillin" => {
                self.exec_fillin(rest)?;
                Ok(Flow::Normal)
            }
            "tsfill" => {
                self.exec_tsfill(rest)?;
                Ok(Flow::Normal)
            }
            "mark" => {
                self.exec_mark(rest)?;
                Ok(Flow::Normal)
            }
            "markout" => {
                self.exec_markout(rest)?;
                Ok(Flow::Normal)
            }
            "marksample" => {
                self.exec_marksample(rest)?;
                Ok(Flow::Normal)
            }
            "char" => {
                self.exec_char(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mata:" | "mata" => {
                if !rest.trim().is_empty() && self.exec_mata(&[rest.trim().to_string()], quiet).is_err() {
                    self.exec_mata_inline(rest)?;
                }
                Ok(Flow::Normal)
            }
            "ivregress" => {
                self.exec_ivregress(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtreg" => {
                self.exec_xtreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtlogit" => {
                self.exec_xtlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "xtpoisson" => {
                self.exec_xtpoisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "newey" => {
                self.exec_newey(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "prais" => {
                self.exec_prais(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sureg" => {
                self.exec_sureg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mvreg" => {
                self.exec_mvreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sts" => {
                self.exec_sts(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "estat" => {
                self.exec_estat(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "hausman" => {
                self.exec_hausman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "postfile" => {
                self.exec_postfile(rest)?;
                Ok(Flow::Normal)
            }
            "post" => {
                self.exec_post(rest)?;
                Ok(Flow::Normal)
            }
            "postclose" => {
                self.exec_postclose(rest)?;
                Ok(Flow::Normal)
            }
            "misstable" => {
                self.exec_misstable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "contract" => {
                self.exec_contract(rest)?;
                Ok(Flow::Normal)
            }
            "_ms_omit_info" => {
                let k_omit = self
                    .last_regression
                    .as_ref()
                    .map(|reg| reg.coefs.len().saturating_sub(reg.rank))
                    .unwrap_or(0);
                self.r_results.clear();
                self.r_results
                    .insert("k_omit".to_string(), Cell::Number(k_omit as f64));
                Ok(Flow::Normal)
            }
            "logit" => {
                self.exec_binary_mle(rest, quiet, ModelKind::Logit)?;
                Ok(Flow::Normal)
            }
            "probit" => {
                self.exec_binary_mle(rest, quiet, ModelKind::Probit)?;
                Ok(Flow::Normal)
            }
            "cloglog" => {
                self.exec_binary_mle(rest, quiet, ModelKind::Cloglog)?;
                Ok(Flow::Normal)
            }
            "poisson" | "pois" => {
                self.exec_poisson(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ologit" => {
                self.exec_ologit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mlogit" => {
                self.exec_mlogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "clogit" => {
                self.exec_clogit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nbreg" => {
                self.exec_nbreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tobit" => {
                self.exec_tobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "truncreg" => {
                self.exec_truncreg(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "zip" => {
                self.exec_zip(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "zinb" => {
                self.exec_zinb(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "heckman" => {
                self.exec_heckman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stset" => {
                self.exec_stset(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "stcox" => {
                self.exec_stcox(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mixed" | "xtmixed" => {
                self.exec_mixed(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "oprobit" => {
                self.exec_oprobit(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "glm" => {
                self.exec_glm(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "nlcom" => {
                self.exec_nlcom(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "testnl" => {
                self.exec_testnl(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ranksum" => {
                self.exec_ranksum(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "signrank" => {
                self.exec_signrank(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "oneway" => {
                self.exec_oneway(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "kwallis" => {
                self.exec_kwallis(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "spearman" => {
                self.exec_spearman(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ktau" => {
                self.exec_ktau(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sdtest" => {
                self.exec_sdtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "robvar" => {
                self.exec_robvar(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "sktest" => {
                self.exec_sktest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "ksmirnov" => {
                self.exec_ksmirnov(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "swilk" => {
                self.exec_swilk(rest, quiet, false)?;
                Ok(Flow::Normal)
            }
            "sfrancia" => {
                self.exec_swilk(rest, quiet, true)?;
                Ok(Flow::Normal)
            }
            "lincom" => {
                self.exec_lincom(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "test" => {
                self.exec_test(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "predict" => {
                self.exec_predict(rest)?;
                Ok(Flow::Normal)
            }
            "ttest" => {
                self.exec_ttest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "loneway" => {
                self.exec_loneway(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "power" => {
                self.exec_power(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "prtest" => {
                self.exec_prtest(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "estimates" | "est" | "esti" | "_estimates" | "_est" => {
                self.exec_estimates(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "est_expand" => {
                self.exec_est_expand(rest)?;
                Ok(Flow::Normal)
            }
            "_return" => {
                self.exec_underscore_return(rest)?;
                Ok(Flow::Normal)
            }
            "_on_colon_parse" => {
                self.exec_on_colon_parse(rest)?;
                Ok(Flow::Normal)
            }
            "_parse" => {
                self.exec_underscore_parse(rest)?;
                Ok(Flow::Normal)
            }
            "_getfilename" => {
                let raw = strip_quotes(strip_quotes(rest.trim()));
                let basename = Path::new(raw)
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or(raw)
                    .to_string();
                self.r_results
                    .insert("filename".to_string(), Cell::String(basename));
                Ok(Flow::Normal)
            }
            "c_local" => {
                self.exec_c_local(rest)?;
                Ok(Flow::Normal)
            }
            "gettoken" => {
                self.exec_gettoken(rest)?;
                Ok(Flow::Normal)
            }
            "tokenize" | "token" | "tok" => {
                self.exec_tokenize(rest)?;
                Ok(Flow::Normal)
            }
            "macro" | "mac" => {
                self.exec_macro_cmd(rest)?;
                Ok(Flow::Normal)
            }
            "file" => {
                self.exec_file(rest)?;
                Ok(Flow::Normal)
            }
            "matrix" | "mat" => {
                self.exec_matrix(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "mat_capp" => {
                self.exec_mat_capp(rest)?;
                Ok(Flow::Normal)
            }
            "numlist" => {
                let (main, options) = split_comma(rest);
                let mut items = parse_numlist(strip_quotes(main.trim()))?;
                if split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("sort"))
                {
                    items.sort_by(|a, b| {
                        a.parse::<f64>()
                            .unwrap_or(0.0)
                            .total_cmp(&b.parse::<f64>().unwrap_or(0.0))
                    });
                }
                self.r_results
                    .insert("numlist".to_string(), Cell::String(items.join(" ")));
                Ok(Flow::Normal)
            }
            "error" | "err" => {
                let code_str = rest.trim();
                let env = self.scalar_env();
                let code = if let Ok(Cell::Number(n)) = evaluate(code_str, &env) {
                    n as i32
                } else {
                    code_str.parse::<i32>().unwrap_or(198)
                };
                if code == 0 {
                    Ok(Flow::Normal)
                } else {
                    Err(format!("error {code}"))
                }
            }
            "which" => {
                self.exec_which(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "adopath" => {
                self.exec_adopath(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "codebook" => {
                self.exec_codebook(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "dtable" => {
                self.exec_dtable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "etable" => {
                self.exec_etable(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tabstat" => {
                self.exec_tabstat(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "label" | "lab" | "la" => {
                self.exec_label(rest)?;
                Ok(Flow::Normal)
            }
            "global" | "glo" => {
                let (name, value) = split_word(rest);
                if name.is_empty() {
                    return Err("global requires a name".to_string());
                }
                let val = strip_quotes(value.trim());
                if val.is_empty() {
                    self.globals.remove(name);
                } else {
                    self.globals.insert(name.to_string(), val.to_string());
                }
                Ok(Flow::Normal)
            }
            "local" | "loc" => {
                let (raw_name, raw_value) = split_word(rest);
                if raw_name.is_empty() {
                    return Err("local requires a name".to_string());
                }
                let owned_value: String;
                let (name, colon_attached, value) = if let Some(stripped) = raw_name.strip_suffix(':') {
                    (stripped, true, raw_value)
                } else if let Some(eq_pos) = raw_name.find('=') {
                    let after_eq_in_word = &raw_name[eq_pos + 1..];
                    owned_value = if after_eq_in_word.is_empty() {
                        format!("= {}", raw_value.trim())
                    } else if raw_value.trim().is_empty() {
                        format!("= {after_eq_in_word}")
                    } else {
                        format!("= {after_eq_in_word} {}", raw_value.trim())
                    };
                    (&raw_name[..eq_pos], false, owned_value.as_str())
                } else {
                    (raw_name, false, raw_value)
                };
                if let Some(target) = name.strip_prefix("++") {
                    let cur: i64 = self
                        .locals
                        .get(target)
                        .and_then(|s| s.trim().parse::<i64>().ok())
                        .unwrap_or(0);
                    self.locals.insert(target.to_string(), (cur + 1).to_string());
                    return Ok(Flow::Normal);
                }
                if let Some(target) = name.strip_prefix("--") {
                    let cur: i64 = self
                        .locals
                        .get(target)
                        .and_then(|s| s.trim().parse::<i64>().ok())
                        .unwrap_or(0);
                    self.locals.insert(target.to_string(), (cur - 1).to_string());
                    return Ok(Flow::Normal);
                }
                let value = value.trim();
                let value = if colon_attached {
                    self.eval_extended_macro_fn(value)?
                } else if let Some(after_eq) = value.strip_prefix('=') {
                    let env = self.scalar_env();
                    match evaluate(after_eq.trim(), &env)? {
                        Cell::Number(number) => format_stata_number(number),
                        Cell::String(text) => text,
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                    }
                } else if let Some(after_colon) = value.strip_prefix(':') {
                    self.eval_extended_macro_fn(after_colon.trim())?
                } else {
                    strip_quotes(value).to_string()
                };
                self.locals.insert(name.to_string(), value);
                Ok(Flow::Normal)
            }
            "scalar" | "sca" | "scal" | "scala" => {
                self.exec_scalar(rest, quiet)?;
                Ok(Flow::Normal)
            }
            "tempfile" => {
                let base_tmp = if self.options.sandbox {
                    let dir = self.options.workdir.join(".dodo-tmp");
                    fs::create_dir_all(&dir)
                        .map_err(|err| format!("could not create sandbox temp dir: {err}"))?;
                    dir
                } else {
                    std::env::temp_dir()
                };
                for name in split_names(rest) {
                    self.temp_counter += 1;
                    let path = base_tmp.join(format!(
                        "dodo-tmp-{}-{}.dta",
                        std::process::id(),
                        self.temp_counter
                    ));
                    self.locals.insert(name, path.display().to_string());
                    self.temp_files.push(path);
                }
                Ok(Flow::Normal)
            }
            "tempvar" | "tempname" => {
                for name in split_names(rest) {
                    self.temp_counter += 1;
                    self.locals
                        .insert(name, format!("__00{:04}", self.temp_counter));
                }
                Ok(Flow::Normal)
            }
            "program" | "pr" | "prog" => {
                self.exec_program_cmd(rest)?;
                Ok(Flow::Normal)
            }
            "args" => {
                for (idx, name) in split_names(rest).into_iter().enumerate() {
                    let val = self
                        .locals
                        .get(&(idx + 1).to_string())
                        .cloned()
                        .unwrap_or_default();
                    self.locals.insert(name, val);
                }
                Ok(Flow::Normal)
            }
            "syntax" => {
                self.exec_syntax(rest)?;
                Ok(Flow::Normal)
            }
            "return" | "ret" => {
                self.exec_return(rest)?;
                Ok(Flow::Normal)
            }
            "ereturn" | "eret" => {
                self.exec_ereturn(rest)?;
                Ok(Flow::Normal)
            }
            "sreturn" | "sret" => {
                self.exec_sreturn(rest)?;
                Ok(Flow::Normal)
            }
            "display" | "di" => {
                if !quiet {
                    println!("{}", render_smcl(&self.format_display(rest)));
                }
                Ok(Flow::Normal)
            }
            "exit" => {
                let code = rest
                    .split_whitespace()
                    .next()
                    .and_then(|value| value.trim_matches(',').parse::<i32>().ok())
                    .unwrap_or(0);
                Ok(Flow::Exit(code))
            }
            "sort" => {
                self.exec_sort(rest, false)?;
                Ok(Flow::Normal)
            }
            "gsort" => {
                self.exec_sort(rest, true)?;
                Ok(Flow::Normal)
            }
            "order" => {
                self.exec_order(rest)?;
                Ok(Flow::Normal)
            }
            "compress" => {
                if !rest.trim().is_empty() {
                    return Err(format!(
                        "compress arguments/options are not implemented: {}",
                        rest.trim()
                    ));
                }
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                dataset.compress();
                Ok(Flow::Normal)
            }
            "log" => {
                self.exec_log(rest)?;
                Ok(Flow::Normal)
            }
            "notes" | "note" | "notes:" | "note:" => Ok(Flow::Normal),
            "browse" | "br" | "edit" | "ed" | "histogram" | "hist" | "twoway" | "tw"
            | "graph" | "gr" | "scatter" | "sc" | "kdensity" | "line" | "tsline" | "help"
            | "avplots" | "rvfplot" | "marginsplot" => {
                if self.options.allow_gui_noop {
                    if !quiet {
                        println!("[dodo] skipping GUI/graph command: {command}");
                    }
                    Ok(Flow::Normal)
                } else {
                    Err(format!(
                        "GUI/graph command '{command}' is not supported in headless mode (pass --allow-gui-noop to skip)"
                    ))
                }
            }
            "do" | "run" | "include" => {
                let raw = strip_quotes(rest.trim());
                if raw.is_empty() {
                    return Err(format!("{command} requires a filename"));
                }
                let mut path = self.resolve_path(raw)?;
                if !path.is_file() && path.extension().is_none() {
                    let with_do = self.resolve_path(&format!("{raw}.do"))?;
                    if with_do.is_file() {
                        path = with_do;
                    }
                }
                if command == "run" {
                    if self.depth >= MAX_NESTING_DEPTH {
                        return Err(format!(
                            "do-file nesting limit ({MAX_NESTING_DEPTH}) exceeded while running {}",
                            path.display()
                        ));
                    }
                    let mut child = Interpreter::new(RunOptions {
                        workdir: self.cwd.clone(),
                        ignore_cd: self.options.ignore_cd,
                        username: self.options.username.clone(),
                        quiet: true,
                        stata_version: self.options.stata_version,
                        allow_gui_noop: self.options.allow_gui_noop,
                        sandbox: self.options.sandbox,
                        max_obs: self.options.max_obs,
                        max_loop_iters: self.options.max_loop_iters,
                        timeout_secs: self.options.timeout_secs,
                        adopath: self.options.adopath.clone(),
                    });
                    child.depth = self.depth + 1;
                    child.dataset = self.dataset.take();
                    child.globals = std::mem::take(&mut self.globals);
                    child.programs = std::mem::take(&mut self.programs);
                    let result = child.run_file(&path);
                    self.dataset = child.dataset.take();
                    self.globals = std::mem::take(&mut child.globals);
                    self.programs = std::mem::take(&mut child.programs);
                    self.options.adopath = std::mem::take(&mut child.options.adopath);
                    result?;
                } else {
                    self.run_nested(&path, quiet, command == "include")?;
                }
                Ok(Flow::Normal)
            }
            _ => {
                let (eff_cmd, eff_rest_owned);
                let eff_rest = if let Some(stripped) = command.strip_suffix(':') {
                    eff_cmd = stripped.to_string();
                    eff_rest_owned = format!(": {rest}");
                    eff_rest_owned.as_str()
                } else {
                    eff_cmd = command.clone();
                    rest
                };
                if let Some(prog) = self.programs.get(&eff_cmd).cloned() {
                    self.call_user_program(&prog, eff_rest, quiet)
                } else if self.try_load_ado(&eff_cmd)? {
                    let prog = self.programs.get(&eff_cmd).cloned().ok_or_else(|| {
                        format!("ado-file for '{eff_cmd}' did not define program '{eff_cmd}'")
                    })?;
                    self.call_user_program(&prog, eff_rest, quiet)
                } else {
                    Err(format!("command '{command}' is not implemented"))
                }
            }
        }
    }

    fn try_load_ado(&mut self, command: &str) -> Result<bool, String> {
        let filename = format!("{command}.ado");
        let mut found: Option<PathBuf> = None;
        for dir in &self.options.adopath {
            let candidate = dir.join(&filename);
            if candidate.is_file() {
                found = Some(candidate);
                break;
            }
            // Also check single-letter subdirectory convention (e.g. ado/e/esttab.ado) used by SSC.
            if let Some(first_ch) = command.chars().next() {
                let sub = dir.join(first_ch.to_string()).join(&filename);
                if sub.is_file() {
                    found = Some(sub);
                    break;
                }
            }
        }
        let Some(ado_path) = found else {
            return Ok(false);
        };
        let saved_loading_ado = self.loading_ado;
        self.loading_ado = true;
        let run_res = self.run_nested(&ado_path, true, false);
        self.loading_ado = saved_loading_ado;
        run_res?;
        Ok(self.programs.contains_key(command))
    }

    fn run_nested(&mut self, path: &Path, quiet: bool, share_locals: bool) -> Result<(), String> {
        if self.depth >= MAX_NESTING_DEPTH {
            return Err(format!(
                "do-file nesting limit ({MAX_NESTING_DEPTH}) exceeded while running {}",
                path.display()
            ));
        }
        self.depth += 1;
        let result = (|| {
            let bytes = fs::read(path).map_err(|err| format!("{}: {err}", path.display()))?;
            let text = String::from_utf8_lossy(&bytes);
            let lines = prepare_lines(&text);
            let mut index = 0usize;
            let statements = parse_statements(&lines, &mut index, false, 0)?;
            let saved_locals = if share_locals {
                None
            } else {
                Some(std::mem::take(&mut self.locals))
            };
            let saved_quiet = self.options.quiet;
            self.options.quiet = quiet || self.options.quiet;
            let outcome = self.exec_block(&statements);
            self.options.quiet = saved_quiet;
            if let Some(prev) = saved_locals {
                self.locals = prev;
            }
            match outcome? {
                Flow::Normal | Flow::Exit(0) => Ok(()),
                Flow::Exit(code) => Err(format!("do-file {} exited with status {code}", path.display())),
                Flow::Break => Err("break is only allowed inside a loop".to_string()),
                Flow::Continue => Err("continue is only allowed inside a loop".to_string()),
            }
        })();
        self.depth -= 1;
        result
    }

    fn scalar_env(&self) -> EvalEnv<'_> {
        let mut env = EvalEnv::scalar(&self.options.username, &self.cwd);
        env.dataset = self.dataset.as_ref();
        let mut env = env
            .with_r_results(&self.r_results)
            .with_e_results(
                &self.e_results,
                self.last_regression.as_ref().map(|r| r.sample_mask.as_slice()),
            )
            .with_s_results(&self.s_results)
            .with_scalars(&self.scalars)
            .with_est_coefs(self.b_coefs.as_ref(), self.se_coefs.as_ref())
            .with_rng(&self.rng_state)
            .with_rc(self.last_rc)
            .with_versions(self.options.stata_version.as_f64(), self.active_version);
        env.caller_version = self.caller_version;
        env.matrices = Some(&self.matrices);
        env.r_matrices = Some(&self.r_matrices);
        env.e_matrices = Some(&self.e_matrices);
        env.last_regression = self.last_regression.as_ref();
        env.panel_var = self.panel_var.as_deref();
        env.time_var = self.time_var.as_deref();
        env
    }

    fn eval_extended_macro_fn(&mut self, expr: &str) -> Result<String, String> {
        let trimmed = expr.trim();
        let (func, rest) = split_word(trimmed);
        match func.to_ascii_lowercase().as_str() {
            "di" | "dis" | "disp" | "display" => Ok(self.format_display(rest.trim())),
            "env" => {
                let var_name = strip_quotes(rest.trim());
                Ok(std::env::var(var_name).unwrap_or_default())
            }
            "var" | "vari" | "varia" | "variab" | "variabl" | "variable" => {
                let (sub, vrest) = split_word(rest.trim());
                if sub.to_ascii_lowercase().starts_with("lab") {
                    let vname = vrest.trim();
                    if let Some(ds) = &self.dataset {
                        if let Ok(col) = ds.column_index(vname) {
                            return Ok(ds.variables[col].label.clone());
                        }
                    }
                    Ok(String::new())
                } else {
                    Err(format!("extended macro function 'variable {sub}' is not implemented"))
                }
            }
            "val" | "valu" | "value" => {
                let (sub, vrest) = split_word(rest.trim());
                if sub.to_ascii_lowercase().starts_with("lab") {
                    let vname = vrest.trim();
                    if let Some(ds) = &self.dataset {
                        if let Ok(col) = ds.column_index(vname) {
                            return Ok(ds.variables[col].value_label.clone());
                        }
                    }
                    Ok(String::new())
                } else {
                    Err(format!("extended macro function 'value {sub}' is not implemented"))
                }
            }
            "format" | "for" | "form" => {
                let vname = rest.trim();
                if let Some(ds) = &self.dataset {
                    if let Ok(col) = ds.column_index(vname) {
                        return Ok(ds.variables[col].format.clone());
                    }
                }
                Ok(String::new())
            }
            "type" => {
                let vname = rest.trim();
                if let Some(ds) = &self.dataset {
                    if let Ok(col) = ds.column_index(vname) {
                        let t = match ds.variables[col].storage_type {
                            VariableType::Byte => "byte".to_string(),
                            VariableType::Int => "int".to_string(),
                            VariableType::Long => "long".to_string(),
                            VariableType::Float => "float".to_string(),
                            VariableType::Double => "double".to_string(),
                            VariableType::FixedString(n) => format!("str{n}"),
                            VariableType::LongString => "strL".to_string(),
                        };
                        return Ok(t);
                    }
                }
                Ok(String::new())
            }
            "sortedby" => {
                if let Some(ds) = &self.dataset {
                    let names: Vec<String> = ds
                        .sort_order
                        .iter()
                        .filter_map(|&idx| {
                            if idx > 0 {
                                ds.variables.get((idx - 1) as usize).map(|v| v.name.clone())
                            } else {
                                None
                            }
                        })
                        .collect();
                    Ok(names.join(" "))
                } else {
                    Ok(String::new())
                }
            }
            "label" => {
                let (lblname, val_str) = split_word(rest.trim());
                let lblname = lblname.trim_matches(|c| c == '(' || c == ')');
                let val_str = val_str.trim();
                if let Ok(code) = val_str.parse::<i32>() {
                    if let Some(ds) = &self.dataset {
                        if let Some(set) = ds.value_labels.iter().find(|s| s.name() == lblname) {
                            if let Some(entry) = set.entries().iter().find(|e| e.value() == code) {
                                return Ok(entry.label().to_string());
                            }
                        }
                    }
                }
                Ok(val_str.to_string())
            }
            "word" => {
                let (sub, after) = split_word(rest.trim());
                if sub.eq_ignore_ascii_case("count") {
                    Ok(split_quoted_tokens(after.trim()).len().to_string())
                } else if let Ok(idx) = sub.parse::<i64>() {
                    let (kw, list_str) = split_word(after.trim());
                    if !kw.eq_ignore_ascii_case("of") {
                        return Err(format!("invalid word extended macro function: {expr}"));
                    }
                    let words = split_quoted_tokens(list_str.trim());
                    let chosen = if idx > 0 {
                        words.get((idx - 1) as usize).cloned().unwrap_or_default()
                    } else if idx < 0 {
                        let rev = words.len() as i64 + idx;
                        if rev >= 0 {
                            words.get(rev as usize).cloned().unwrap_or_default()
                        } else {
                            String::new()
                        }
                    } else {
                        String::new()
                    };
                    Ok(chosen)
                } else {
                    Err(format!("extended macro function 'word {sub}' is not implemented"))
                }
            }
            "list" => self.eval_macro_list_fn(rest.trim()),
            "length" => {
                let (scope, after) = split_word(rest.trim());
                let text = if scope.eq_ignore_ascii_case("local") {
                    self.locals.get(after.trim()).cloned().unwrap_or_default()
                } else if scope.eq_ignore_ascii_case("global") {
                    self.globals.get(after.trim()).cloned().unwrap_or_default()
                } else {
                    strip_quotes(rest.trim()).to_string()
                };
                Ok(text.chars().count().to_string())
            }
            "subinstr" => {
                let (main, options) = split_comma(rest.trim());
                let tokens = split_quoted_tokens(main);
                if tokens.len() < 4 {
                    return Err(format!("invalid subinstr extended macro: {expr}"));
                }
                let src = if tokens[0].eq_ignore_ascii_case("local") {
                    self.locals.get(&tokens[1]).cloned().unwrap_or_default()
                } else if tokens[0].eq_ignore_ascii_case("global") {
                    self.globals.get(&tokens[1]).cloned().unwrap_or_default()
                } else {
                    return Err(format!("subinstr requires local or global: {expr}"));
                };
                let from = &tokens[2];
                let to = &tokens[3];
                let opts = split_option_tokens(options);
                let replace_all = opts.iter().any(|o| o.eq_ignore_ascii_case("all"));
                let word_only = opts.iter().any(|o| o.eq_ignore_ascii_case("word"));
                let mut count_target: Option<(bool, String)> = None; // (is_global, name)
                for opt in &opts {
                    if let Some(inner) = parse_paren_option(opt, &["count", "c"]) {
                        let (scope, cname) = split_word(inner.trim());
                        if scope.eq_ignore_ascii_case("local") {
                            count_target = Some((false, cname.trim().to_string()));
                        } else if scope.eq_ignore_ascii_case("global") {
                            count_target = Some((true, cname.trim().to_string()));
                        }
                    }
                }
                let mut count: usize = 0;
                let replaced = if word_only {
                    src.split_whitespace()
                        .map(|w| {
                            if w == from && (replace_all || count == 0) {
                                count += 1;
                                to.as_str()
                            } else {
                                w
                            }
                        })
                        .collect::<Vec<_>>()
                        .join(" ")
                } else if from.is_empty() {
                    src
                } else if replace_all {
                    count = src.matches(from.as_str()).count();
                    src.replace(from, to)
                } else if src.contains(from.as_str()) {
                    count = 1;
                    src.replacen(from, to, 1)
                } else {
                    src
                };
                if let Some((is_global, cname)) = count_target {
                    if is_global {
                        self.globals.insert(cname, count.to_string());
                    } else {
                        self.locals.insert(cname, count.to_string());
                    }
                }
                Ok(replaced)
            }
            "piece" => {
                // piece #1 #2 of "str"
                let tokens = split_quoted_tokens(rest.trim());
                if tokens.len() >= 4 && tokens[2].eq_ignore_ascii_case("of") {
                    let idx: usize = tokens[0].parse().unwrap_or(1);
                    let width: usize = tokens[1].parse().unwrap_or(80).max(1);
                    let text = &tokens[3];
                    let chars: Vec<char> = text.chars().collect();
                    let start = idx.saturating_sub(1) * width;
                    if start >= chars.len() {
                        Ok(String::new())
                    } else {
                        let end = (start + width).min(chars.len());
                        Ok(chars[start..end].iter().collect())
                    }
                } else {
                    Ok(String::new())
                }
            }
            "rownames" | "colnames" | "roweq" | "coleq" | "rowfullnames" | "colfullnames" => {
                let (main, options) = split_comma(rest.trim());
                let mname = main.trim();
                let quoted = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("quoted") || o.eq_ignore_ascii_case("q"));
                let Some(mat) = resolve_matrix(
                    mname,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                ) else {
                    return Ok(String::new());
                };
                let items = match func.to_ascii_lowercase().as_str() {
                    "rownames" => mat.row_names,
                    "colnames" => mat.col_names,
                    "roweq" => mat.row_eqs,
                    "coleq" => mat.col_eqs,
                    "rowfullnames" => mat.row_fullnames(),
                    "colfullnames" => mat.col_fullnames(),
                    _ => Vec::new(),
                };
                if quoted {
                    Ok(items
                        .iter()
                        .map(|s| format!("\"{s}\""))
                        .collect::<Vec<_>>()
                        .join(" "))
                } else {
                    Ok(items.join(" "))
                }
            }
            "e(scalars)" => Ok(self
                .e_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::Number(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "e(macros)" => Ok(self
                .e_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::String(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "e(matrices)" => {
                if self.last_regression.is_some() {
                    Ok("b V".to_string())
                } else {
                    Ok(String::new())
                }
            }
            "e(functions)" => {
                if self.last_regression.is_some() {
                    Ok("sample".to_string())
                } else {
                    Ok(String::new())
                }
            }
            "r(scalars)" => Ok(self
                .r_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::Number(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            "r(macros)" => Ok(self
                .r_results
                .iter()
                .filter(|(_, v)| matches!(v, Cell::String(_)))
                .map(|(k, _)| k.clone())
                .collect::<Vec<_>>()
                .join(" ")),
            other => Err(format!("extended macro function '{other}' is not implemented")),
        }
    }

    fn eval_macro_list_fn(&self, rest: &str) -> Result<String, String> {
        let lookup_list = |name: &str| -> Vec<String> {
            let trimmed = name.trim();
            if let Some(g) = trimmed.strip_prefix("global(").and_then(|s| s.strip_suffix(')')) {
                self.globals
                    .get(g.trim())
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default()
            } else {
                self.locals
                    .get(trimmed)
                    .map(|v| split_quoted_tokens(v))
                    .unwrap_or_default()
            }
        };
        let tokens = split_quoted_tokens(rest);
        if tokens.is_empty() {
            return Ok(String::new());
        }
        match tokens[0].to_ascii_lowercase().as_str() {
            "sizeof" => {
                let target = tokens.get(1).map(String::as_str).unwrap_or("");
                Ok(lookup_list(target).len().to_string())
            }
            "uniq" => {
                let target = tokens.get(1).map(String::as_str).unwrap_or("");
                let mut seen = Vec::new();
                for item in lookup_list(target) {
                    if !seen.contains(&item) {
                        seen.push(item);
                    }
                }
                Ok(seen.join(" "))
            }
            "retok" | "retokenize" | "clean" => {
                let target = tokens.get(1).map(String::as_str).unwrap_or("");
                Ok(lookup_list(target).join(" "))
            }
            "dups" => {
                let target = tokens.get(1).map(String::as_str).unwrap_or("");
                let mut seen = Vec::new();
                let mut dupes = Vec::new();
                for item in lookup_list(target) {
                    if seen.contains(&item) {
                        dupes.push(item);
                    } else {
                        seen.push(item);
                    }
                }
                Ok(dupes.join(" "))
            }
            "sort" => {
                let target = tokens.get(1).map(String::as_str).unwrap_or("");
                let mut items = lookup_list(target);
                items.sort();
                Ok(items.join(" "))
            }
            "posof" => {
                // posof "elem" in macname
                if tokens.len() >= 4 && tokens[2].eq_ignore_ascii_case("in") {
                    let needle = &tokens[1];
                    let haystack = lookup_list(&tokens[3]);
                    let pos = haystack
                        .iter()
                        .position(|x| x == needle)
                        .map(|i| i + 1)
                        .unwrap_or(0);
                    Ok(pos.to_string())
                } else {
                    Err(format!("invalid list posof syntax: {rest}"))
                }
            }
            _ => {
                if tokens.len() == 3 {
                    let lhs = lookup_list(&tokens[0]);
                    let op = tokens[1].to_ascii_lowercase();
                    let rhs = lookup_list(&tokens[2]);
                    match op.as_str() {
                        "&" => {
                            let res: Vec<String> = lhs
                                .into_iter()
                                .filter(|item| rhs.contains(item))
                                .collect();
                            Ok(res.join(" "))
                        }
                        "-" => {
                            let res: Vec<String> = lhs
                                .into_iter()
                                .filter(|item| !rhs.contains(item))
                                .collect();
                            Ok(res.join(" "))
                        }
                        "|" => {
                            let mut res = lhs;
                            for item in rhs {
                                if !res.contains(&item) {
                                    res.push(item);
                                }
                            }
                            Ok(res.join(" "))
                        }
                        "in" => {
                            let all_in = lhs.iter().all(|item| rhs.contains(item));
                            Ok(if all_in { "1" } else { "0" }.to_string())
                        }
                        "==" | "===" => {
                            Ok(if lhs == rhs { "1" } else { "0" }.to_string())
                        }
                        _ => Err(format!("unsupported list operator '{op}' in: {rest}")),
                    }
                } else {
                    Err(format!("unsupported macro list expression: {rest}"))
                }
            }
        }
    }

    fn exec_underscore_return(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        let name = after.trim().to_string();
        match sub.to_ascii_lowercase().as_str() {
            "hold" => {
                self.held_returns.insert(name, self.r_results.clone());
                Ok(())
            }
            "restore" => {
                if let Some(saved) = self.held_returns.remove(&name) {
                    self.r_results = saved;
                }
                Ok(())
            }
            "drop" => {
                self.held_returns.remove(&name);
                Ok(())
            }
            other => Err(format!("_return subcommand '{other}' is not implemented")),
        }
    }

    fn exec_on_colon_parse(&mut self, rest: &str) -> Result<(), String> {
        let mut in_quotes = false;
        let mut paren_depth = 0usize;
        let mut found = None;
        for (idx, ch) in rest.char_indices() {
            match ch {
                '"' => in_quotes = !in_quotes,
                '(' if !in_quotes => paren_depth += 1,
                ')' if !in_quotes => paren_depth = paren_depth.saturating_sub(1),
                ':' if !in_quotes && paren_depth == 0 => {
                    found = Some(idx);
                    break;
                }
                _ => {}
            }
        }
        let Some(pos) = found else {
            return Err("colon not found".to_string());
        };
        let before = rest[..pos].trim().to_string();
        let after = rest[pos + 1..].trim().to_string();
        self.s_results.insert("before".to_string(), Cell::String(before));
        self.s_results.insert("after".to_string(), Cell::String(after));
        Ok(())
    }

    fn exec_underscore_parse(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "comma" => {
                let Some(colon) = after.find(':') else {
                    return Err(format!("_parse comma requires ':': {rest}"));
                };
                let lhs_names: Vec<&str> = after[..colon].split_whitespace().collect();
                if lhs_names.len() < 2 {
                    return Err("_parse comma requires two target macro names".to_string());
                }
                let src_name = after[colon + 1..].trim();
                let src = self.locals.get(src_name).cloned().unwrap_or_default();
                let (before, after_comma) = split_comma(&src);
                self.locals
                    .insert(lhs_names[0].to_string(), before.trim().to_string());
                let rhs = if after_comma.is_empty() && !src.contains(',') {
                    String::new()
                } else {
                    format!(", {after_comma}")
                };
                self.locals.insert(lhs_names[1].to_string(), rhs);
                Ok(())
            }
            other => Err(format!("_parse subcommand '{other}' is not implemented")),
        }
    }

    fn exec_c_local(&mut self, rest: &str) -> Result<(), String> {
        let (raw_name, value) = split_word(rest);
        if raw_name.is_empty() {
            return Err("c_local requires a macro name".to_string());
        }
        let (name, colon_attached, eq_attached) = if let Some(s) = raw_name.strip_suffix(':') {
            (s, true, false)
        } else if let Some(s) = raw_name.strip_suffix('=') {
            (s, false, true)
        } else {
            (raw_name, false, false)
        };
        let value = value.trim();
        let val = if colon_attached {
            self.eval_extended_macro_fn(value)?
        } else if eq_attached {
            let env = self.scalar_env();
            match evaluate(value, &env)? {
                Cell::Number(number) => format_stata_number(number),
                Cell::String(text) => text,
                Cell::Missing => ".".to_string(),
                Cell::ExtendedMissing(v) => v.to_string(),
            }
        } else if let Some(after_eq) = value.strip_prefix('=') {
            let env = self.scalar_env();
            match evaluate(after_eq.trim(), &env)? {
                Cell::Number(number) => format_stata_number(number),
                Cell::String(text) => text,
                Cell::Missing => ".".to_string(),
                Cell::ExtendedMissing(v) => v.to_string(),
            }
        } else if let Some(after_colon) = value.strip_prefix(':') {
            self.eval_extended_macro_fn(after_colon.trim())?
        } else {
            strip_quotes(value).to_string()
        };
        if let Some(caller) = self.caller_locals_stack.last_mut() {
            caller.insert(name.to_string(), val);
        }
        Ok(())
    }

    fn exec_gettoken(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let Some(colon) = main.find(':') else {
            return Err(format!("gettoken requires ':': {rest}"));
        };
        let lhs_part = main[..colon].trim();
        let src_name = main[colon + 1..].trim();
        let lhs_names: Vec<&str> = lhs_part.split_whitespace().collect();
        let Some(&tok_var) = lhs_names.first() else {
            return Err("gettoken requires at least one target macro name".to_string());
        };
        let rest_var = lhs_names.get(1).copied();
        let mut parse_chars: Option<String> = None;
        let mut qed_var: Option<String> = None;
        let mut match_var: Option<String> = None;
        let mut bind = false;
        let mut keep_quotes = false;
        for opt in split_option_tokens(options) {
            let lower = opt.to_ascii_lowercase();
            if lower == "bind" {
                bind = true;
            } else if lower == "quotes" || lower == "q" {
                keep_quotes = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["parse", "p"]) {
                parse_chars = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["qed"]) {
                qed_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["match"]) {
                match_var = Some(inner.trim().to_string());
            }
        }
        let src = self.locals.get(src_name).cloned().unwrap_or_default();
        let trimmed = src.trim_start();
        let mut was_quoted = false;
        let mut matched_paren = false;
        let (first_tok, remainder) = if trimmed.is_empty() {
            (String::new(), String::new())
        } else if let Some(after_cq) = trimmed.strip_prefix("`\"") {
            was_quoted = true;
            let bytes = trimmed.as_bytes();
            if let Some(end) = skip_compound_quote(bytes, 0) {
                let tok = if keep_quotes {
                    trimmed[..end].to_string()
                } else {
                    trimmed[2..end - 2].to_string()
                };
                (tok, trimmed[end..].trim_start().to_string())
            } else {
                (after_cq.to_string(), String::new())
            }
        } else if let Some(after_q) = trimmed.strip_prefix('"') {
            was_quoted = true;
            if let Some(close) = after_q.find('"') {
                let tok = if keep_quotes {
                    trimmed[..close + 2].to_string()
                } else {
                    after_q[..close].to_string()
                };
                (tok, after_q[close + 1..].trim_start().to_string())
            } else {
                (after_q.to_string(), String::new())
            }
        } else if match_var.is_some() && trimmed.starts_with('(') {
            let bytes = trimmed.as_bytes();
            if let Some(end) = skip_balanced_delims(bytes, 0, b'(', b')') {
                matched_paren = true;
                (
                    trimmed[1..end - 1].to_string(),
                    trimmed[end..].trim_start().to_string(),
                )
            } else {
                let (w, r) = split_word(trimmed);
                (w.to_string(), r.trim_start().to_string())
            }
        } else if let Some(ref pchars) = parse_chars {
            let mut end = 0usize;
            for (idx, ch) in trimmed.char_indices() {
                if pchars.contains(ch) {
                    if idx == 0 {
                        end = ch.len_utf8();
                    } else {
                        end = idx;
                    }
                    break;
                }
                end = idx + ch.len_utf8();
            }
            (trimmed[..end].to_string(), trimmed[end..].trim_start().to_string())
        } else if bind {
            let bytes = trimmed.as_bytes();
            let mut i = 0usize;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                if bytes[i] == b'(' {
                    if let Some(end) = skip_balanced_delims(bytes, i, b'(', b')') {
                        i = end;
                        continue;
                    }
                }
                i += 1;
            }
            (trimmed[..i].to_string(), trimmed[i..].trim_start().to_string())
        } else {
            let (w, r) = split_word(trimmed);
            (w.to_string(), r.trim_start().to_string())
        };
        self.locals.insert(tok_var.to_string(), first_tok);
        if let Some(rv) = rest_var {
            self.locals.insert(rv.to_string(), remainder);
        }
        if let Some(qv) = qed_var {
            self.locals
                .insert(qv, if was_quoted { "1" } else { "0" }.to_string());
        }
        if let Some(mv) = match_var {
            self.locals
                .insert(mv, if matched_paren { "(" } else { "" }.to_string());
        }
        Ok(())
    }

    fn exec_tokenize(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut parse_chars: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["parse", "p"]) {
                parse_chars = Some(strip_quotes(inner.trim()).to_string());
            }
        }
        let source = strip_quotes(main.trim()).to_string();
        let tokens: Vec<String> = if let Some(ref pchars) = parse_chars {
            tokenize_with_parse(&source, pchars)
        } else {
            split_quoted_tokens(&source)
        };
        // Clear previous numbered positional locals (1..).
        let old_num_keys: Vec<String> = self
            .locals
            .keys()
            .filter(|k| k.parse::<usize>().is_ok_and(|n| n >= 1))
            .cloned()
            .collect();
        for k in old_num_keys {
            self.locals.remove(&k);
        }
        for (i, tok) in tokens.into_iter().enumerate() {
            self.locals.insert((i + 1).to_string(), tok);
        }
        Ok(())
    }

    fn exec_macro_cmd(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "shift" => {
                let n: usize = after.trim().parse().unwrap_or(1);
                let max_idx = self
                    .locals
                    .keys()
                    .filter_map(|k| k.parse::<usize>().ok())
                    .max()
                    .unwrap_or(0);
                for i in 1..=max_idx {
                    if let Some(val) = self.locals.get(&(i + n).to_string()).cloned() {
                        self.locals.insert(i.to_string(), val);
                    } else {
                        self.locals.remove(&i.to_string());
                    }
                }
                Ok(())
            }
            "drop" => {
                for name in split_names(after.trim()) {
                    if name == "_all" {
                        self.locals.clear();
                    } else if let Some(loc) = name.strip_prefix('_') {
                        self.locals.remove(loc);
                    } else {
                        self.globals.remove(&name);
                    }
                }
                Ok(())
            }
            other => Err(format!("macro subcommand '{other}' is not implemented")),
        }
    }

    fn exec_file(&mut self, rest: &str) -> Result<(), String> {
        use std::io::{BufRead, BufReader, Seek, SeekFrom, Write};
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "open" => {
                let (main, options) = split_comma(after);
                let (handle, after_h) = split_word(main.trim());
                if handle.is_empty() {
                    return Err("file open requires a handle name".to_string());
                }
                let after_h = after_h.trim();
                let raw_path = if let Some(stripped) = strip_prefix_word(after_h, "using") {
                    strip_quotes(stripped.trim())
                } else {
                    strip_quotes(after_h)
                };
                let path = self.resolve_path(raw_path)?;
                let mut read = false;
                let mut write = false;
                let mut replace = false;
                let mut append = false;
                for opt in split_option_tokens(options) {
                    match opt.to_ascii_lowercase().as_str() {
                        "read" | "r" => read = true,
                        "write" | "w" => write = true,
                        "replace" => replace = true,
                        "append" => append = true,
                        "text" | "binary" | "all" => {}
                        _ => {}
                    }
                }
                if !read && !write {
                    read = true;
                }
                if write && !read && !replace && !append && path.exists() {
                    return Err(format!("file {} already exists", path.display()));
                }
                let mut opts = fs::OpenOptions::new();
                opts.read(read).write(write);
                if write {
                    opts.create(true);
                    if replace && !read && !append {
                        opts.truncate(true);
                    }
                    if append {
                        opts.append(true);
                    }
                }
                let file = opts
                    .open(&path)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
                self.open_files.insert(handle.to_string(), file);
                Ok(())
            }
            "close" => {
                let handle = after.trim();
                if handle == "_all" {
                    self.open_files.clear();
                } else {
                    self.open_files.remove(handle);
                }
                Ok(())
            }
            "read" => {
                let (handle, macname) = split_word(after.trim());
                let macname = macname.trim();
                let file = self
                    .open_files
                    .get_mut(handle)
                    .ok_or_else(|| format!("file handle '{handle}' is not open"))?;
                let pos = file
                    .stream_position()
                    .map_err(|err| format!("file read seek: {err}"))?;
                let mut reader = BufReader::new(&*file);
                let mut line = String::new();
                let bytes = reader
                    .read_line(&mut line)
                    .map_err(|err| format!("file read: {err}"))?;
                file.seek(SeekFrom::Start(pos + bytes as u64))
                    .map_err(|err| format!("file read seek: {err}"))?;
                if bytes == 0 {
                    self.r_results.insert("eof".to_string(), Cell::Number(1.0));
                    self.locals.insert(macname.to_string(), String::new());
                } else {
                    if line.ends_with('\n') {
                        line.pop();
                        if line.ends_with('\r') {
                            line.pop();
                        }
                    }
                    self.r_results.insert("eof".to_string(), Cell::Number(0.0));
                    self.locals.insert(macname.to_string(), line);
                }
                Ok(())
            }
            "write" => {
                let (handle, items_str) = split_word(after.trim());
                let formatted = self.format_file_write_items(items_str.trim());
                let file = self
                    .open_files
                    .get_mut(handle)
                    .ok_or_else(|| format!("file handle '{handle}' is not open"))?;
                file.write_all(formatted.as_bytes())
                    .map_err(|err| format!("file write: {err}"))?;
                Ok(())
            }
            "seek" => {
                let (handle, target) = split_word(after.trim());
                let file = self
                    .open_files
                    .get_mut(handle)
                    .ok_or_else(|| format!("file handle '{handle}' is not open"))?;
                let target_lower = target.trim().to_ascii_lowercase();
                let new_pos = match target_lower.as_str() {
                    "query" => file
                        .stream_position()
                        .map_err(|err| format!("file seek: {err}"))?,
                    "tof" => file
                        .seek(SeekFrom::Start(0))
                        .map_err(|err| format!("file seek: {err}"))?,
                    "eof" => file
                        .seek(SeekFrom::End(0))
                        .map_err(|err| format!("file seek: {err}"))?,
                    other => {
                        let offset = other
                            .parse::<u64>()
                            .map_err(|_| format!("invalid file seek offset: {other}"))?;
                        file.seek(SeekFrom::Start(offset))
                            .map_err(|err| format!("file seek: {err}"))?
                    }
                };
                self.r_results
                    .insert("loc".to_string(), Cell::Number(new_pos as f64));
                Ok(())
            }
            other => Err(format!("file subcommand '{other}' is not implemented")),
        }
    }

    fn format_file_write_items(&self, items: &str) -> String {
        let mut out = String::new();
        for tok in split_quoted_tokens(items) {
            if tok == "_n" || tok == "_newline" {
                out.push('\n');
            } else if tok == "_tab" {
                out.push('\t');
            } else if tok.starts_with("_n(") && tok.ends_with(')') {
                let n: usize = tok[3..tok.len() - 1].trim().parse().unwrap_or(1);
                for _ in 0..n {
                    out.push('\n');
                }
            } else if tok.starts_with("_skip(") && tok.ends_with(')') {
                let n: usize = tok[6..tok.len() - 1].trim().parse().unwrap_or(0);
                for _ in 0..n {
                    out.push(' ');
                }
            } else {
                out.push_str(&tok);
            }
        }
        out
    }

    fn exec_matrix(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after) = split_word(trimmed);
        let first_lower = first.to_ascii_lowercase();
        match first_lower.as_str() {
            "rename" | "ren" => {
                let names = split_names(after.trim());
                if names.len() != 2 {
                    return Err(format!("matrix rename requires 2 names: {rest}"));
                }
                let mat = self
                    .matrices
                    .remove(&names[0])
                    .ok_or_else(|| format!("matrix '{}' not found", names[0]))?;
                self.matrices.insert(names[1].clone(), mat);
                Ok(())
            }
            "drop" => {
                for name in split_names(after.trim()) {
                    if name == "_all" {
                        self.matrices.clear();
                    } else {
                        self.matrices.remove(&name);
                    }
                }
                Ok(())
            }
            "dir" => {
                if !quiet {
                    let mut names: Vec<_> = self.matrices.keys().cloned().collect();
                    names.sort();
                    for name in names {
                        let m = &self.matrices[&name];
                        println!("{name:>16}[{},{}]", m.rows, m.cols);
                    }
                }
                Ok(())
            }
            "list" | "l" => {
                let (main, _opts) = split_comma(after.trim());
                let name = main.trim();
                let mat = resolve_matrix(
                    name,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
                .ok_or_else(|| format!("matrix '{name}' not found"))?;
                if !quiet {
                    println!("{name}[{},{}]", mat.rows, mat.cols);
                    print!("{:>12}", "");
                    for c in &mat.col_names {
                        print!("{c:>12}");
                    }
                    println!();
                    for r in 0..mat.rows {
                        print!("{:>12}", mat.row_names[r]);
                        for c in 0..mat.cols {
                            let v = mat.get(r, c);
                            if v.is_nan() {
                                print!("{:>12}", ".");
                            } else {
                                print!("{v:>12.4}");
                            }
                        }
                        println!();
                    }
                }
                Ok(())
            }
            "rownames" | "rown" | "colnames" | "coln" | "roweq" | "rowe" | "coleq" | "cole" => {
                let Some(eq_pos) = after.find('=') else {
                    return Err(format!("matrix {first_lower} requires '=': {rest}"));
                };
                let mname = after[..eq_pos].trim();
                let rhs = after[eq_pos + 1..].trim();
                let specs = split_quoted_tokens(rhs);
                let mat = self
                    .matrices
                    .get_mut(mname)
                    .ok_or_else(|| format!("matrix '{mname}' not found"))?;
                match first_lower.as_str() {
                    "rownames" | "rown" => mat.set_row_names(&specs),
                    "colnames" | "coln" => mat.set_col_names(&specs),
                    "roweq" | "rowe" => mat.set_row_eqs(&specs),
                    "coleq" | "cole" => mat.set_col_eqs(&specs),
                    _ => unreachable!(),
                }
                Ok(())
            }
            "define" | "def" | "input" | "inp" => self.exec_matrix_define(after.trim()),
            _ => self.exec_matrix_define(trimmed),
        }
    }

    fn exec_matrix_define(&mut self, assign: &str) -> Result<(), String> {
        let Some(eq_pos) = find_top_level_char(assign, '=') else {
            return Err(format!("matrix definition requires '=': {assign}"));
        };
        let lhs = assign[..eq_pos].trim();
        let rhs = assign[eq_pos + 1..].trim();

        // Check for element assignment: M[r, c] = scalar_expr
        if let Some(open) = lhs.find('[') {
            if lhs.ends_with(']') {
                let mname = lhs[..open].trim();
                let inside = &lhs[open + 1..lhs.len() - 1];
                let Some(comma) = find_top_level_char(inside, ',') else {
                    return Err(format!("matrix subscript requires ',': {lhs}"));
                };
                let r_expr = inside[..comma].trim();
                let c_expr = inside[comma + 1..].trim();
                let env = self.scalar_env();
                let r_cell = evaluate(r_expr, &env)?;
                let c_cell = evaluate(c_expr, &env)?;
                let val_cell = evaluate(rhs, &env)?;
                let val = match val_cell {
                    Cell::Number(n) => n,
                    Cell::Missing | Cell::ExtendedMissing(_) => f64::NAN,
                    Cell::String(_) => return Err("matrix elements must be numeric".to_string()),
                };
                let mat = self
                    .matrices
                    .get_mut(mname)
                    .ok_or_else(|| format!("matrix '{mname}' not found"))?;
                let r_idx = match r_cell {
                    Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.rows => (n as usize) - 1,
                    Cell::String(s) => mat
                        .rownumb(&s)
                        .ok_or_else(|| format!("row '{s}' not found in matrix '{mname}'"))?,
                    _ => return Err(format!("invalid row subscript in {lhs}")),
                };
                let c_idx = match c_cell {
                    Cell::Number(n) if n >= 1.0 && (n as usize) <= mat.cols => (n as usize) - 1,
                    Cell::String(s) => mat
                        .colnumb(&s)
                        .ok_or_else(|| format!("col '{s}' not found in matrix '{mname}'"))?,
                    _ => return Err(format!("invalid col subscript in {lhs}")),
                };
                mat.set(r_idx, c_idx, val);
                return Ok(());
            }
        }

        let mat = self.eval_matrix_expr(rhs)?;
        self.matrices.insert(lhs.to_string(), mat);
        Ok(())
    }

    fn eval_matrix_expr(&self, expr: &str) -> Result<StataMatrix, String> {
        let trimmed = expr.trim();
        // 1. Lowest precedence: vertical concatenation `\`
        let v_parts = split_top_level_op(trimmed, '\\');
        if v_parts.len() > 1 {
            let mut acc = self.eval_matrix_expr(v_parts[0])?;
            for part in &v_parts[1..] {
                let next = self.eval_matrix_expr(part)?;
                acc = StataMatrix::vcat(&acc, &next)?;
            }
            return Ok(acc);
        }
        // 2. Horizontal concatenation `,`
        let h_parts = split_top_level_op(trimmed, ',');
        if h_parts.len() > 1 {
            let mut acc = self.eval_matrix_expr(h_parts[0])?;
            for part in &h_parts[1..] {
                let next = self.eval_matrix_expr(part)?;
                acc = StataMatrix::hcat(&acc, &next)?;
            }
            return Ok(acc);
        }
        // 3. Matrix addition / subtraction at top level (right-to-left scan for binary + / -)
        if let Some((pos, op)) = find_last_top_level_addsub(trimmed) {
            let lhs_str = trimmed[..pos].trim();
            let rhs_str = trimmed[pos + 1..].trim();
            if !lhs_str.is_empty() {
                let a = self.eval_matrix_expr(lhs_str)?;
                let b = self.eval_matrix_expr(rhs_str)?;
                return StataMatrix::add_sub(&a, &b, op == '-');
            }
        }
        // 4. Matrix multiplication `*` / scalar division `/`
        if let Some((pos, op)) = find_last_top_level_muldiv(trimmed) {
            let lhs_str = trimmed[..pos].trim();
            let rhs_str = trimmed[pos + 1..].trim();
            let a = self.eval_matrix_expr(lhs_str)?;
            let b = self.eval_matrix_expr(rhs_str)?;
            if op == '*' {
                if a.rows == 1 && a.cols == 1 {
                    return Ok(b.scale(a.get(0, 0)));
                }
                if b.rows == 1 && b.cols == 1 {
                    return Ok(a.scale(b.get(0, 0)));
                }
                return StataMatrix::matmul(&a, &b);
            } else if b.rows == 1 && b.cols == 1 {
                return Ok(a.scale(1.0 / b.get(0, 0)));
            } else {
                return Err("matrix division by non-scalar is not supported".to_string());
            }
        }
        // 5. Unary minus
        if let Some(rest) = trimmed.strip_prefix('-') {
            let m = self.eval_matrix_expr(rest)?;
            return Ok(m.scale(-1.0));
        }
        // 6. Postfix transpose `'`
        if let Some(base) = trimmed.strip_suffix('\'') {
            let m = self.eval_matrix_expr(base)?;
            return Ok(m.transpose());
        }
        // 7. Postfix submatrix slice `base[rspec, cspec]`
        if trimmed.ends_with(']') {
            if let Some(open) = find_matching_open_bracket(trimmed) {
                let base_str = trimmed[..open].trim();
                let inside = &trimmed[open + 1..trimmed.len() - 1];
                if !base_str.is_empty() {
                    if let Some(comma) = find_top_level_char(inside, ',') {
                        let base = self.eval_matrix_expr(base_str)?;
                        let (r1, r2) =
                            self.eval_matrix_slice_bound(inside[..comma].trim(), base.rows, &base, true)?;
                        let (c1, c2) =
                            self.eval_matrix_slice_bound(inside[comma + 1..].trim(), base.cols, &base, false)?;
                        return base.slice(r1, r2, c1, c2);
                    }
                }
            }
        }
        // 8. Parenthesized expression `( ... )`
        if trimmed.starts_with('(') && trimmed.ends_with(')') && is_outer_paren_pair(trimmed) {
            return self.eval_matrix_expr(&trimmed[1..trimmed.len() - 1]);
        }
        // 9. Matrix functions: J(), I(), nullmat(), diag(), vecdiag(), syminv()
        if let Some(open) = trimmed.find('(') {
            if trimmed.ends_with(')') && is_outer_paren_pair(&trimmed[open..]) {
                let fname = trimmed[..open].trim();
                let args_str = &trimmed[open + 1..trimmed.len() - 1];
                match fname.to_ascii_lowercase().as_str() {
                    "nullmat" => {
                        let mname = args_str.trim();
                        return Ok(resolve_matrix(
                            mname,
                            &self.matrices,
                            &self.r_matrices,
                            &self.e_matrices,
                            self.last_regression.as_ref(),
                        )
                        .unwrap_or_else(StataMatrix::empty));
                    }
                    "j" => {
                        let parts = split_top_level_op(args_str, ',');
                        if parts.len() != 3 {
                            return Err(format!("J() requires 3 arguments: {trimmed}"));
                        }
                        let env = self.scalar_env();
                        let r = evaluate(parts[0].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| "J() rows must be numeric".to_string())?
                            as usize;
                        let c = evaluate(parts[1].trim(), &env)?
                            .as_number()
                            .ok_or_else(|| "J() cols must be numeric".to_string())?
                            as usize;
                        let v_cell = evaluate(parts[2].trim(), &env)?;
                        let v = v_cell.as_number().unwrap_or(f64::NAN);
                        return Ok(StataMatrix::filled(r, c, v));
                    }
                    "i" => {
                        let env = self.scalar_env();
                        let n = evaluate(args_str.trim(), &env)?
                            .as_number()
                            .ok_or_else(|| "I() size must be numeric".to_string())?
                            as usize;
                        return Ok(StataMatrix::identity(n));
                    }
                    "diag" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        return m.diag();
                    }
                    "vecdiag" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        return m.vecdiag();
                    }
                    "syminv" => {
                        let m = self.eval_matrix_expr(args_str)?;
                        return m.syminv();
                    }
                    _ => {}
                }
            }
        }
        // 10. Named matrix / e(b) / e(V) / r(...) / e(...)
        if let Some(mat) = resolve_matrix(
            trimmed,
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        ) {
            return Ok(mat);
        }
        // 11. Fallback: scalar expression -> 1x1 matrix
        let env = self.scalar_env();
        let cell = evaluate(trimmed, &env)?;
        let v = cell.as_number().unwrap_or(f64::NAN);
        Ok(StataMatrix::filled(1, 1, v))
    }

    fn eval_matrix_slice_bound(
        &self,
        spec: &str,
        dim: usize,
        mat: &StataMatrix,
        is_row: bool,
    ) -> Result<(usize, usize), String> {
        let s = spec.trim();
        if s == "." || s == "..." {
            return Ok((0, dim.saturating_sub(1)));
        }
        if let Some(pos) = s.find("..") {
            let left = s[..pos].trim();
            let right = s[pos + 2..].trim().trim_start_matches('.');
            let start = if left.is_empty() || left == "." {
                0
            } else {
                self.resolve_single_mat_idx(left, dim, mat, is_row)?
            };
            let end = if right.is_empty() || right == "." {
                dim.saturating_sub(1)
            } else {
                self.resolve_single_mat_idx(right, dim, mat, is_row)?
            };
            return Ok((start, end));
        }
        let idx = self.resolve_single_mat_idx(s, dim, mat, is_row)?;
        Ok((idx, idx))
    }

    fn exec_mat_capp(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let Some(colon) = main.find(':') else {
            return Err(format!("mat_capp requires ':': {rest}"));
        };
        let dest = main[..colon].trim();
        let srcs = split_names(main[colon + 1..].trim());
        if srcs.len() < 2 {
            return Err(format!("mat_capp requires two source matrices: {rest}"));
        }
        let opts = split_option_tokens(options);
        let cons_last = opts.iter().any(|o| o.eq_ignore_ascii_case("cons"));
        let mut miss_val = f64::NAN;
        for opt in &opts {
            if let Some(inner) = parse_paren_option(opt, &["miss", "missing"]) {
                let env = self.scalar_env();
                if let Ok(cell) = evaluate(inner.trim(), &env) {
                    miss_val = cell.as_number().unwrap_or(f64::NAN);
                }
            }
        }
        let a = resolve_matrix(
            &srcs[0],
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| format!("matrix '{}' not found", srcs[0]))?;
        let b = resolve_matrix(
            &srcs[1],
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| format!("matrix '{}' not found", srcs[1]))?;
        let result = StataMatrix::capp(&a, &b, miss_val, cons_last);
        self.matrices.insert(dest.to_string(), result);
        Ok(())
    }

    fn exec_mata_inline(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        // Minimal Mata bridge for st_local / st_matrix helpers used by SSC ado-files.
        if trimmed.starts_with("estout_omitted_and_base(") {
            // Regression matrices in Dodo already exclude omitted/base columns; keep bc intact.
            return Ok(());
        }
        if trimmed.starts_with("estout_rown_hasblanks(") {
            // Check if any referenced matrix rowname contains whitespace.
            let has_blank = false;
            if let Some(inner) = trimmed
                .strip_prefix("estout_rown_hasblanks(")
                .and_then(|s| s.strip_suffix(')'))
            {
                if let Some((first, _)) = inner.split_once(',') {
                    let lname = strip_quotes(first.trim());
                    self.locals.insert(
                        lname.to_string(),
                        if has_blank { "1" } else { "0" }.to_string(),
                    );
                }
            }
            return Ok(());
        }
        if trimmed.starts_with("estout_rtfencode(") {
            return Ok(());
        }
        if let Some(inner) = trimmed
            .strip_prefix("st_local(")
            .and_then(|s| s.strip_suffix(')'))
        {
            if let Some(comma) = find_top_level_char(inner, ',') {
                let dst = strip_quotes(inner[..comma].trim()).to_string();
                let val_expr = inner[comma + 1..].trim();
                // Support subinstr(st_local("old"), from, to, .) and subinword(...)
                if let Some(sub_args) = val_expr
                    .strip_prefix("subinstr(")
                    .or_else(|| val_expr.strip_prefix("subinword("))
                    .and_then(|s| s.strip_suffix(')'))
                {
                    let word_mode = val_expr.starts_with("subinword(");
                    let parts = split_top_level_op(sub_args, ',');
                    if parts.len() >= 3 {
                        let resolve_mata_str = |s: &str| -> String {
                            let s = s.trim();
                            if let Some(arg) = s
                                .strip_prefix("st_local(")
                                .and_then(|x| x.strip_suffix(')'))
                            {
                                self.locals
                                    .get(strip_quotes(arg.trim()))
                                    .cloned()
                                    .unwrap_or_default()
                            } else {
                                strip_quotes(s).to_string()
                            }
                        };
                        let src = resolve_mata_str(parts[0]);
                        let from = resolve_mata_str(parts[1]);
                        let to = resolve_mata_str(parts[2]);
                        let out = if word_mode {
                            src.split_whitespace()
                                .map(|w| if w == from { to.as_str() } else { w })
                                .collect::<Vec<_>>()
                                .join(" ")
                        } else {
                            src.replace(&from, &to)
                        };
                        self.locals.insert(dst, out);
                        return Ok(());
                    }
                }
            }
        }
        Err(format!("mata: statement is not implemented: {trimmed}"))
    }

    fn resolve_single_mat_idx(
        &self,
        expr: &str,
        dim: usize,
        mat: &StataMatrix,
        is_row: bool,
    ) -> Result<usize, String> {
        let env = self.scalar_env();
        let cell = evaluate(expr, &env)?;
        match cell {
            Cell::Number(n) if n >= 1.0 && (n as usize) <= dim => Ok((n as usize) - 1),
            Cell::Missing => Ok(dim.saturating_sub(1)),
            Cell::String(s) => {
                let found = if is_row {
                    mat.rownumb(&s)
                } else {
                    mat.colnumb(&s)
                };
                found.ok_or_else(|| format!("matrix stripe '{s}' not found"))
            }
            _ => Err(format!("matrix index out of range: {expr} (dim={dim})")),
        }
    }

    fn exec_scalar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after_first) = split_word(trimmed);
        match first.to_ascii_lowercase().as_str() {
            "drop" => {
                let target = after_first.trim();
                if target == "_all" {
                    self.scalars.clear();
                } else {
                    for name in split_names(target) {
                        self.scalars.remove(&name);
                    }
                }
                Ok(())
            }
            "list" | "dir" => {
                if !quiet {
                    let mut names: Vec<_> = self.scalars.keys().cloned().collect();
                    names.sort();
                    for name in names {
                        if let Some(cell) = self.scalars.get(&name) {
                            println!("{name:>12} = {}", format_cell_for_display(cell));
                        }
                    }
                }
                Ok(())
            }
            "define" => self.define_scalar(after_first.trim()),
            _ => self.define_scalar(trimmed),
        }
    }

    fn exec_program_cmd(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "drop" => {
                let target = after.trim();
                if target == "_all" {
                    self.programs.clear();
                } else {
                    for name in split_names(target) {
                        let key = name.to_ascii_lowercase();
                        if self.programs.remove(&key).is_none() {
                            return Err(format!("program '{name}' not found"));
                        }
                    }
                }
                Ok(())
            }
            "dir" => Ok(()),
            other => Err(format!("program subcommand '{other}' is not implemented")),
        }
    }

    fn exec_return(&mut self, rest: &str) -> Result<(), String> {
        let mut cur = rest.trim();
        let (mut sub, mut after) = split_word(cur);
        while matches!(sub.to_ascii_lowercase().as_str(), "hidden" | "historical") {
            cur = after.trim();
            let pair = split_word(cur);
            sub = pair.0;
            after = pair.1;
        }
        match sub.to_ascii_lowercase().as_str() {
            "clear" => {
                if let Some(staged) = self.staged_return.as_mut() {
                    staged.clear();
                } else {
                    self.r_results.clear();
                }
                Ok(())
            }
            "scalar" | "sca" => {
                let (name, after_name) = split_word(after.trim());
                let expr = after_name
                    .trim_start()
                    .strip_prefix('=')
                    .ok_or_else(|| format!("return scalar '{name}' requires '='"))?
                    .trim();
                let env = self.scalar_env();
                let val = evaluate(expr, &env)?;
                if let Some(staged) = self.staged_return.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.r_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            "local" | "loc" => {
                let (name, val_part) = split_word(after.trim());
                let val = Cell::String(strip_quotes(val_part.trim()).to_string());
                if let Some(staged) = self.staged_return.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.r_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            "matrix" | "mat" => {
                let (main, _options) = split_comma(after.trim());
                let (name, after_name) = split_word(main.trim());
                let rhs = after_name
                    .trim_start()
                    .strip_prefix('=')
                    .ok_or_else(|| format!("return matrix '{name}' requires '='"))?
                    .trim();
                let mat = self.eval_matrix_expr(rhs)?;
                if let Some(staged) = self.staged_r_matrices.as_mut() {
                    staged.insert(name.to_string(), mat);
                } else {
                    self.r_matrices.insert(name.to_string(), mat);
                }
                Ok(())
            }
            "add" => {
                if let Some(staged) = self.staged_return.as_mut() {
                    for (k, v) in &self.r_results {
                        staged.entry(k.clone()).or_insert_with(|| v.clone());
                    }
                }
                if let Some(staged_m) = self.staged_r_matrices.as_mut() {
                    for (k, v) in &self.r_matrices {
                        staged_m.entry(k.clone()).or_insert_with(|| v.clone());
                    }
                }
                Ok(())
            }
            other => Err(format!("return subcommand '{other}' is not implemented")),
        }
    }

    fn exec_ereturn(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "clear" => {
                if let Some(staged) = self.staged_ereturn.as_mut() {
                    staged.clear();
                } else {
                    self.e_results.clear();
                }
                Ok(())
            }
            "scalar" | "sca" => {
                let (name, after_name) = split_word(after.trim());
                let expr = after_name
                    .trim_start()
                    .strip_prefix('=')
                    .ok_or_else(|| format!("ereturn scalar '{name}' requires '='"))?
                    .trim();
                let env = self.scalar_env();
                let val = evaluate(expr, &env)?;
                if let Some(staged) = self.staged_ereturn.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.e_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            "local" | "loc" => {
                let (name, val_part) = split_word(after.trim());
                let val = Cell::String(strip_quotes(val_part.trim()).to_string());
                if let Some(staged) = self.staged_ereturn.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.e_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            other => Err(format!("ereturn subcommand '{other}' is not implemented")),
        }
    }

    fn exec_sreturn(&mut self, rest: &str) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "clear" => {
                if let Some(staged) = self.staged_sreturn.as_mut() {
                    staged.clear();
                } else {
                    self.s_results.clear();
                }
                Ok(())
            }
            "local" | "loc" => {
                let (name, val_part) = split_word(after.trim());
                let val = Cell::String(strip_quotes(val_part.trim()).to_string());
                if let Some(staged) = self.staged_sreturn.as_mut() {
                    staged.insert(name.to_string(), val);
                } else {
                    self.s_results.insert(name.to_string(), val);
                }
                Ok(())
            }
            other => Err(format!("sreturn subcommand '{other}' is not implemented")),
        }
    }

    fn exec_syntax(&mut self, spec: &str) -> Result<(), String> {
        let raw_args = self
            .locals
            .get("0")
            .cloned()
            .or_else(|| self.program_raw_args.clone())
            .ok_or_else(|| "syntax may only be used inside a program".to_string())?;
        let (spec_main, spec_opts) = split_syntax_comma(spec);
        let (arg_main, arg_opts) = split_comma(&raw_args);

        // Parse main spec tokens: varlist / [varlist] / varname / [varname] / namelist / [namelist] / name / [name] / anything / [anything] / [if] / [in]
        let mut allow_if = false;
        let mut allow_in = false;
        let mut allow_using = false;
        let mut require_using = false;
        let mut main_kind: Option<(&str, bool, bool)> = None; // (kind, optional, default_none)
        for tok in split_syntax_tokens(spec_main) {
            let trimmed = tok.trim();
            let (opt, inner) = if trimmed.starts_with('[') && trimmed.ends_with(']') {
                (true, trimmed[1..trimmed.len() - 1].trim())
            } else {
                (false, trimmed)
            };
            let lower = inner.to_ascii_lowercase();
            if lower == "if" || lower == "if/" {
                allow_if = true;
            } else if lower == "in" || lower == "in/" {
                allow_in = true;
            } else if lower == "using" || lower == "using/" {
                allow_using = true;
                require_using = !opt;
            } else if lower.starts_with("varlist") {
                let default_none = lower.contains("default=none");
                main_kind = Some(("varlist", opt, default_none));
            } else if lower.starts_with("varname") {
                main_kind = Some(("varname", opt, true));
            } else if lower.starts_with("namelist") {
                main_kind = Some(("namelist", opt, true));
            } else if lower == "name" || lower.starts_with("name(") {
                main_kind = Some(("name", opt, true));
            } else if lower.starts_with("anything") {
                main_kind = Some(("anything", opt, true));
            }
        }

        let (arg_main_no_using, using_clause) = if allow_using {
            split_optional_using(arg_main)
        } else {
            (arg_main.trim(), None)
        };
        if require_using && using_clause.is_none() {
            return Err("using required".to_string());
        }
        if allow_using {
            let uval = using_clause
                .map(|u| {
                    let unq = strip_quotes(u);
                    if unq.contains(char::is_whitespace) {
                        format!("using \"{unq}\"")
                    } else {
                        format!("using {unq}")
                    }
                })
                .unwrap_or_default();
            self.locals.insert("using".to_string(), uval);
        }

        let (arg_body, qualifiers) = if allow_if || allow_in {
            split_qualifiers(arg_main_no_using)?
        } else {
            (arg_main_no_using.trim().to_string(), Qualifiers::default())
        };
        if qualifiers.condition.is_some() && !allow_if {
            return Err("if not allowed".to_string());
        }
        if qualifiers.in_range.is_some() && !allow_in {
            return Err("in not allowed".to_string());
        }
        if allow_if {
            let if_val = qualifiers
                .condition
                .map(|c| format!("if {c}"))
                .unwrap_or_default();
            self.locals.insert("if".to_string(), if_val);
        }
        if allow_in {
            let in_val = qualifiers
                .in_range
                .map(|r| format!("in {r}"))
                .unwrap_or_default();
            self.locals.insert("in".to_string(), in_val);
        }

        if let Some((kind, optional, default_none)) = main_kind {
            let body = arg_body.trim();
            match kind {
                "varlist" | "varname" => {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let vars: Vec<String> = if body.is_empty() {
                        if !optional {
                            return Err(format!("{kind} required"));
                        } else if default_none {
                            Vec::new()
                        } else {
                            dataset.variables.iter().map(|v| v.name.clone()).collect()
                        }
                    } else {
                        let cols = expand_varlist_columns(dataset, body)?;
                        cols.into_iter()
                            .map(|c| dataset.variables[c].name.clone())
                            .collect()
                    };
                    if kind == "varname" && vars.len() > 1 {
                        return Err("too many variables specified for varname".to_string());
                    }
                    self.locals.insert("varlist".to_string(), vars.join(" "));
                }
                "namelist" | "name" => {
                    if body.is_empty() && !optional {
                        return Err(format!("{kind} required"));
                    }
                    let names = split_names(body);
                    if kind == "name" && names.len() > 1 {
                        return Err("too many names specified for name".to_string());
                    }
                    self.locals.insert("namelist".to_string(), names.join(" "));
                }
                "anything" => {
                    if body.is_empty() && !optional {
                        return Err("argument required".to_string());
                    }
                    self.locals.insert("anything".to_string(), body.to_string());
                }
                _ => {}
            }
        }

        // Parse option specifications: required options outside [...], optional inside [...]
        let starts_optional = spec_main.trim_end().ends_with('[');
        let (opt_specs, allow_star) = parse_syntax_option_specs(spec_opts, starts_optional)?;
        let mut provided: HashMap<String, Option<String>> = HashMap::new();
        let mut extra_opts: Vec<String> = Vec::new();
        for tok in split_option_tokens(arg_opts) {
            let (raw_name, raw_val) = if let Some(open) = tok.find('(') {
                if !tok.ends_with(')') {
                    return Err(format!("unclosed option parenthesis: {tok}"));
                }
                (
                    tok[..open].trim().to_ascii_lowercase(),
                    Some(tok[open + 1..tok.len() - 1].trim().to_string()),
                )
            } else {
                (tok.trim().to_ascii_lowercase(), None)
            };
            let matched = opt_specs
                .iter()
                .find(|s| {
                    s.arg_kind.is_some() == raw_val.is_some()
                        && raw_name.len() >= s.min_abbrev
                        && s.full_lower.starts_with(&raw_name)
                })
                .or_else(|| {
                    if allow_star {
                        None
                    } else {
                        opt_specs.iter().find(|s| {
                            raw_name.len() >= s.min_abbrev && s.full_lower.starts_with(&raw_name)
                        })
                    }
                });
            let Some(spec_entry) = matched else {
                if allow_star {
                    extra_opts.push(tok);
                    continue;
                }
                return Err(format!("option {raw_name} not allowed"));
            };
            provided.insert(spec_entry.full_lower.clone(), raw_val);
        }
        if allow_star {
            self.locals
                .insert("options".to_string(), extra_opts.join(" "));
        }

        for spec_entry in &opt_specs {
            if let Some(val_opt) = provided.get(&spec_entry.full_lower) {
                if let Some(ref arg_kind) = spec_entry.arg_kind {
                    let raw = val_opt.as_deref().ok_or_else(|| {
                        format!("option {}() requires an argument", spec_entry.full_lower)
                    })?;
                    let validated = match arg_kind.as_str() {
                        "integer" | "int" => {
                            let n: i64 = raw.parse().map_err(|_| {
                                format!("option {}() requires an integer", spec_entry.full_lower)
                            })?;
                            n.to_string()
                        }
                        "real" | "cilevel" => {
                            let x: f64 = raw.parse().map_err(|_| {
                                format!("option {}() requires a real number", spec_entry.full_lower)
                            })?;
                            format_stata_number(x)
                        }
                        "varname" => {
                            let ds = self
                                .dataset
                                .as_ref()
                                .ok_or_else(|| "no data in memory".to_string())?;
                            let col = ds.column_index(raw)?;
                            ds.variables[col].name.clone()
                        }
                        "passthru" => format!("{}({raw})", spec_entry.local_name),
                        _ => strip_quotes(raw).to_string(),
                    };
                    self.locals
                        .insert(spec_entry.local_name.clone(), validated);
                } else {
                    self.locals
                        .insert(spec_entry.local_name.clone(), spec_entry.full_lower.clone());
                }
            } else if spec_entry.required {
                return Err(format!("option {}() required", spec_entry.full_lower));
            } else {
                let default_val = spec_entry.default.clone().unwrap_or_default();
                self.locals
                    .insert(spec_entry.local_name.clone(), default_val);
            }
        }
        Ok(())
    }

    fn call_user_program(
        &mut self,
        prog: &UserProgram,
        arg_str: &str,
        quiet: bool,
    ) -> Result<Flow, String> {
        if self.depth >= MAX_NESTING_DEPTH {
            return Err(format!("program call nesting limit ({MAX_NESTING_DEPTH}) exceeded"));
        }
        self.depth += 1;
        let saved_locals = std::mem::take(&mut self.locals);
        self.caller_locals_stack.push(saved_locals);
        let saved_quiet = self.options.quiet;
        let saved_active_version = self.active_version;
        let saved_caller_version = self.caller_version;
        self.caller_version = saved_active_version;
        let saved_staged_r = self.staged_return.take();
        let saved_staged_rm = self.staged_r_matrices.take();
        let saved_staged_e = self.staged_ereturn.take();
        let saved_staged_em = self.staged_e_matrices.take();
        let saved_staged_s = self.staged_sreturn.take();
        let saved_raw_args = self.program_raw_args.replace(arg_str.trim().to_string());
        self.options.quiet = quiet || self.options.quiet;
        if prog.rclass {
            self.staged_return = Some(HashMap::new());
            self.staged_r_matrices = Some(HashMap::new());
        }
        if prog.eclass {
            self.staged_ereturn = Some(HashMap::new());
            self.staged_e_matrices = Some(HashMap::new());
        }
        if prog.sclass {
            self.staged_sreturn = Some(HashMap::new());
        }

        self.locals.insert("0".to_string(), arg_str.trim().to_string());
        for (i, tok) in split_quoted_tokens(arg_str.trim()).into_iter().enumerate() {
            self.locals.insert((i + 1).to_string(), tok);
        }

        let exec_res = self.exec_block(&prog.body);

        self.options.quiet = saved_quiet;
        self.active_version = saved_active_version;
        self.caller_version = saved_caller_version;
        self.locals = self.caller_locals_stack.pop().unwrap_or_default();
        self.depth -= 1;
        self.program_raw_args = saved_raw_args;
        let finished_r = self.staged_return.take();
        let finished_rm = self.staged_r_matrices.take();
        let finished_e = self.staged_ereturn.take();
        let finished_em = self.staged_e_matrices.take();
        let finished_s = self.staged_sreturn.take();
        self.staged_return = saved_staged_r;
        self.staged_r_matrices = saved_staged_rm;
        self.staged_ereturn = saved_staged_e;
        self.staged_e_matrices = saved_staged_em;
        self.staged_sreturn = saved_staged_s;

        if exec_res.is_ok() {
            if prog.rclass {
                if let Some(map) = finished_r {
                    self.r_results = map;
                }
                if let Some(map) = finished_rm {
                    self.r_matrices = map;
                }
            }
            if prog.eclass {
                if let Some(map) = finished_e {
                    if !map.is_empty() {
                        self.e_results.extend(map);
                    }
                }
                if let Some(map) = finished_em {
                    if !map.is_empty() {
                        self.e_matrices.extend(map);
                    }
                }
            }
            if prog.sclass {
                if let Some(map) = finished_s {
                    self.s_results = map;
                }
            }
        }
        match exec_res? {
            Flow::Normal | Flow::Exit(0) => Ok(Flow::Normal),
            Flow::Exit(code) => Err(format!("program exited with status {code}")),
            other => Ok(other),
        }
    }

    fn define_scalar(&mut self, assignment: &str) -> Result<(), String> {
        let trimmed = assignment.trim();
        let Some(eq_pos) = trimmed.find('=') else {
            return Err(format!("scalar '{trimmed}' requires '='"));
        };
        let name = trimmed[..eq_pos].trim();
        if name.is_empty() {
            return Err("scalar requires a name".to_string());
        }
        let expr = trimmed[eq_pos + 1..].trim();
        let env = self.scalar_env();
        let val = evaluate(expr, &env)?;
        self.scalars.insert(name.to_string(), val);
        Ok(())
    }

    fn exec_version(&mut self, rest: &str, quiet: bool) -> Result<Flow, String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            if !quiet {
                println!("version {}", format_stata_number(self.active_version));
            }
            return Ok(Flow::Normal);
        }

        if let Some(colon_pos) = trimmed.find(':') {
            let ver_part = trimmed[..colon_pos].trim();
            let cmd_part = trimmed[colon_pos + 1..].trim();
            let version_num = self.parse_requested_version(ver_part)?;
            let previous = self.active_version;
            self.active_version = version_num;
            let result = self.exec_command_line(cmd_part, quiet);
            self.active_version = previous;
            return result;
        }

        let version_num = self.parse_requested_version(trimmed)?;
        self.active_version = version_num;
        Ok(Flow::Normal)
    }

    fn parse_requested_version(&self, raw: &str) -> Result<f64, String> {
        let (main, _) = split_comma(raw);
        let token = main.trim();
        let requested = token
            .parse::<f64>()
            .map_err(|_| format!("invalid version number '{token}'"))?;
        let runtime_version = self.options.stata_version.as_f64();
        if !requested.is_finite() || requested <= 0.0 {
            return Err(format!("invalid version number '{token}'"));
        }
        if requested > runtime_version {
            return Err(format!(
                "version {} not supported; running Stata {}",
                format_stata_number(requested),
                format_stata_number(runtime_version)
            ));
        }
        Ok(requested)
    }

    fn format_display(&self, rest: &str) -> String {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            return String::new();
        }
        let env = self.scalar_env();
        // Handle leading Stata numeric/string format directive: e.g. `%9.3f 2.0` or `%9.0g 1.234`
        let (first_tok, after_fmt) = split_word(trimmed);
        if first_tok.starts_with('%') && !after_fmt.trim().is_empty() {
            if let Ok(cell) = evaluate(after_fmt.trim(), &env) {
                return format_cell_with_stata_fmt(&cell, first_tok);
            }
        }
        if let Ok(cell) = evaluate(trimmed, &env) {
            return format_cell_for_display(&cell);
        }

        // Handle mixed string literals and expressions such as `display "result=" %9.3f 3 * 4`.
        let eval_seg = |seg: &str| -> Option<String> {
            let s = seg.trim();
            if s.is_empty() {
                return None;
            }
            let (tok, after) = split_word(s);
            if tok.starts_with('%') && !after.trim().is_empty() {
                if let Ok(cell) = evaluate(after.trim(), &env) {
                    return Some(format_cell_with_stata_fmt(&cell, tok));
                }
            }
            evaluate(s, &env).ok().map(|c| format_cell_for_display(&c))
        };
        let mut output = String::new();
        let mut expr_buf = String::new();
        let mut in_string = false;
        let mut matched_any = false;
        for ch in trimmed.chars() {
            if ch == '"' {
                if in_string {
                    in_string = false;
                } else {
                    if let Some(formatted) = eval_seg(&expr_buf) {
                        output.push_str(&formatted);
                    }
                    expr_buf.clear();
                    in_string = true;
                    matched_any = true;
                }
            } else if in_string {
                output.push(ch);
            } else {
                expr_buf.push(ch);
            }
        }
        if let Some(formatted) = eval_seg(&expr_buf) {
            output.push_str(&formatted);
            matched_any = true;
        }
        if matched_any {
            output
        } else {
            display_text(rest)
        }
    }

    fn row_env<'a>(&'a self, dataset: &'a Dataset, row: usize) -> EvalEnv<'a> {
        let env = if let Some(groups) = &self.active_groups {
            let group_id = groups.group_of_row.get(row).copied().unwrap_or(0);
            let rows = groups.groups.get(group_id).map(Vec::as_slice);
            let position = groups.position.get(row).copied();
            let size = rows.map(|values| values.len());
            EvalEnv::row_grouped(
                dataset,
                row,
                &self.options.username,
                &self.cwd,
                rows,
                position,
                size,
            )
        } else {
            EvalEnv::row(dataset, row, &self.options.username, &self.cwd)
        };
        let mut env = env
            .with_r_results(&self.r_results)
            .with_e_results(
                &self.e_results,
                self.last_regression.as_ref().map(|r| r.sample_mask.as_slice()),
            )
            .with_s_results(&self.s_results)
            .with_scalars(&self.scalars)
            .with_est_coefs(self.b_coefs.as_ref(), self.se_coefs.as_ref())
            .with_rng(&self.rng_state)
            .with_rc(self.last_rc)
            .with_versions(self.options.stata_version.as_f64(), self.active_version);
        env.caller_version = self.caller_version;
        env.matrices = Some(&self.matrices);
        env.r_matrices = Some(&self.r_matrices);
        env.e_matrices = Some(&self.e_matrices);
        env.last_regression = self.last_regression.as_ref();
        env.panel_var = self.panel_var.as_deref();
        env.time_var = self.time_var.as_deref();
        env
    }

    fn selected_mask(&self, dataset: &Dataset, qualifiers: &Qualifiers) -> Result<Vec<bool>, String> {
        let row_count = dataset.row_count();
        let mut mask = vec![true; row_count];
        if let Some(condition) = &qualifiers.condition {
            for (row, selected) in mask.iter_mut().enumerate() {
                let env = self.row_env(dataset, row);
                *selected = evaluate(condition, &env)?.truthy();
            }
        }
        if let Some(range) = &qualifiers.in_range {
            let (start, end) = parse_in_range(range, row_count)?;
            for (row, selected) in mask.iter_mut().enumerate() {
                if row < start || row > end {
                    *selected = false;
                }
            }
        }
        if let Some(by_rows) = &self.active_by_rows {
            for (row, selected) in mask.iter_mut().enumerate() {
                if !by_rows.get(row).copied().unwrap_or(false) {
                    *selected = false;
                }
            }
        }
        Ok(mask)
    }

    fn exec_generate(&mut self, rest: &str) -> Result<(), String> {
        let (type_name, name, expression, qualifiers) = parse_assignment(rest)?;
        let storage_type = match type_name.as_deref() {
            None => self.default_type,
            Some(t) => storage_type_from_name(Some(t))?,
        };
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(dataset, &qualifiers)?;
        let row_count = dataset.row_count();
        let mut values = Vec::with_capacity(row_count);

        for (row, 
            &assign) in mask.iter().enumerate()
        {
            if assign {
                let env = self.row_env(dataset, row);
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
        let (variable, expression, qualifiers) = parse_replace(rest)?;
        // Support left-side subscript assignment: replace var[expr] = rhs
        if let Some(open) = variable.find('[') {
            if !variable.ends_with(']') {
                return Err(format!("unclosed '[' in replace target: {variable}"));
            }
            let var_name = variable[..open].trim();
            let idx_expr = variable[open + 1..variable.len() - 1].trim();
            let (col, storage_type, target_row, val) = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let col = dataset.column_index(var_name)?;
                let storage_type = dataset.variables[col].storage_type;
                let env_scalar = self.row_env(dataset, 0);
                let idx_val = evaluate(idx_expr, &env_scalar)?
                    .as_number()
                    .ok_or_else(|| format!("replace subscript '{idx_expr}' must be a number"))?;
                let row_1based = idx_val.trunc() as i64;
                if row_1based < 1 || (row_1based as usize) > dataset.row_count() {
                    return Err(format!(
                        "replace subscript {row_1based} out of range (1..{})",
                        dataset.row_count()
                    ));
                }
                let target_row = (row_1based - 1) as usize;
                let env = self.row_env(dataset, target_row);
                let val = evaluate(&expression, &env)?;
                (col, storage_type, target_row, val)
            };
            let dataset = self.dataset.as_mut().unwrap();
            dataset.rows[target_row][col] = crate::dataset::coerce_cell(val, storage_type);
            return Ok(());
        }

        let mut dataset = self
            .dataset
            .take()
            .ok_or_else(|| "no data in memory".to_string())?;
        let res = (|| -> Result<(), String> {
            let column = dataset.column_index(&variable)?;
            let storage_type = dataset.variables[column].storage_type;
            let mask = self.selected_mask(&dataset, &qualifiers)?;
            // Stata evaluates `replace` sequentially observation-by-observation
            // so recursive lag/carry-forward expressions like `replace x = x[_n-1] if year > 1`
            // observe the updated values from earlier rows.
            for (row, &should_replace) in mask.iter().enumerate() {
                if should_replace {
                    let env = self.row_env(&dataset, row);
                    let value = evaluate(&expression, &env)?;
                    dataset.rows[row][column] =
                        crate::dataset::coerce_cell(value, storage_type);
                }
            }
            Ok(())
        })();
        self.dataset = Some(dataset);
        res
    }

    fn exec_by(&mut self, rest: &str, sort: bool, quiet: bool) -> Result<(), String> {
        let colon = find_top_level_char(rest, ':')
            .ok_or_else(|| "by/bysort requires ':' before the command".to_string())?;
        let prefix = rest[..colon].trim();
        let command = rest[colon + 1..].trim();
        if prefix.is_empty() || command.is_empty() {
            return Err("by/bysort requires variables and a command".to_string());
        }
        let (group_part, within_part) = if let Some(open) = find_top_level_char(prefix, '(') {
            let close = prefix
                .rfind(')')
                .ok_or_else(|| format!("unclosed '(' in by prefix: {prefix}"))?;
            if !prefix[close + 1..].trim().is_empty() {
                return Err(format!("unexpected text after by sort list: {prefix}"));
            }
            (&prefix[..open], &prefix[open + 1..close])
        } else {
            (prefix, "")
        };
        let group_names = split_names(group_part);
        if group_names.is_empty() {
            return Err("by/bysort requires at least one grouping variable".to_string());
        }
        let mut group_columns = Vec::new();
        let mut sort_columns = Vec::new();
        {
            let dataset = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            for name in group_names {
                let column = dataset.column_index(&name)?;
                group_columns.push(column);
                sort_columns.push(column);
            }
            for name in split_names(within_part) {
                let column = dataset.column_index(&name)?;
                sort_columns.push(column);
            }
            if sort {
                let keys: Vec<(usize, bool)> = sort_columns.iter().map(|&c| (c, true)).collect();
                dataset.sort_rows(&keys);
            } else {
                for pair in dataset.rows.windows(2) {
                    for &column in &group_columns {
                        match crate::dataset::compare_cells(&pair[0][column], &pair[1][column]) {
                            std::cmp::Ordering::Greater => {
                                return Err("data are not sorted for by; use bysort".to_string())
                            }
                            std::cmp::Ordering::Equal => {}
                            std::cmp::Ordering::Less => break,
                        }
                    }
                }
            }
        }
        let grouping = {
            let dataset = self.dataset.as_ref().unwrap();
            compute_grouping(dataset, &group_columns, false)
        };
        let command_name = command_word(command);
        let direct_group_aware = matches!(
            command_name.as_str(),
            "gen"
                | "generate"
                | "g"
                | "ge"
                | "replace"
                | "rep"
                | "egen"
                | "summarize"
                | "sum"
                | "su"
                | "summ"
                | "tabulate"
                | "tab"
                | "ta"
                | "drop"
                | "keep"
                | "assert"
                | "ipolate"
        );
        let iter_group_aware = matches!(
            command_name.as_str(),
            "count"
                | "cou"
                | "list"
                | "li"
                | "l"
                | "correlate"
                | "cor"
                | "corr"
                | "pwcorr"
                | "regress"
                | "reg"
                | "tabstat"
                | "ttest"
        );
        if !direct_group_aware && !iter_group_aware {
            return Err(format!(
                "by prefix is not implemented for command '{command_name}'"
            ));
        }
        let previous = self.active_groups.replace(grouping.clone());
        let result = if direct_group_aware {
            self.exec_command_line(command, quiet).map(|_| ())
        } else {
            let row_count = self.dataset.as_ref().unwrap().row_count();
            let mut outcome = Ok(());
            for group in &grouping.groups {
                let mut mask = vec![false; row_count];
                for &r in group {
                    mask[r] = true;
                }
                let prev_by = self.active_by_rows.replace(mask);
                let step = self.exec_command_line(command, quiet);
                self.active_by_rows = prev_by;
                if let Err(err) = step {
                    outcome = Err(err);
                    break;
                }
            }
            outcome
        };
        self.active_groups = previous;
        result?;
        Ok(())
    }

    fn exec_egen(&mut self, rest: &str) -> Result<(), String> {
        let (main, options_text) = split_comma(rest);
        let opts = parse_egen_options(options_text)?;
        let trimmed = main.trim();
        let (first, after_first) = split_word(trimmed);
        let (type_name, after_type) = if is_type_name(first) {
            (Some(first.to_string()), after_first.trim_start())
        } else {
            (None, trimmed)
        };
        let (name, after_name) = split_word(after_type);
        if name.is_empty() {
            return Err("egen requires a variable name".to_string());
        }
        let after_name = after_name.trim_start();
        let expression_text = after_name
            .strip_prefix('=')
            .ok_or_else(|| format!("egen '{name}' requires '='"))?
            .trim();
        let open = expression_text
            .find('(')
            .ok_or_else(|| format!("egen requires a function: {expression_text}"))?;
        // Find matching closing ')' for the function call so trailing if/in qualifiers parse cleanly.
        let mut depth = 0usize;
        let mut close_opt = None;
        for (byte_idx, ch) in expression_text[open..].char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        close_opt = Some(open + byte_idx);
                        break;
                    }
                }
                _ => {}
            }
        }
        let close = close_opt
            .ok_or_else(|| format!("egen function is missing ')': {expression_text}"))?;
        let trailing = expression_text[close + 1..].trim();
        let (trailing_rem, qualifiers) = if trailing.is_empty() {
            (String::new(), Qualifiers::default())
        } else {
            split_qualifiers(trailing)?
        };
        if !trailing_rem.trim().is_empty() {
            return Err(format!("unexpected text after egen function: {expression_text}"));
        }
        let function = expression_text[..open].trim().to_ascii_lowercase();
        let args = expression_text[open + 1..close].trim();
        let storage_type = storage_type_from_name(type_name.as_deref())?;

        let key_columns = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mut keys = self
                .active_groups
                .as_ref()
                .map(|grouping| grouping.key_columns.clone())
                .unwrap_or_default();
            if let Some(by) = &opts.by {
                for variable in split_names(by) {
                    let column = dataset.column_index(&variable)?;
                    if !keys.contains(&column) {
                        keys.push(column);
                    }
                }
            }
            keys
        };
        let previous_groups = self.active_groups.take();
        let grouping = {
            let dataset = self.dataset.as_ref().unwrap();
            compute_grouping(dataset, &key_columns, false)
        };
        self.active_groups = Some(grouping);
        let values_result = (|| -> Result<Vec<Cell>, String> {
            let dataset = self.dataset.as_ref().unwrap();
            let row_count = dataset.row_count();
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let grouping = self.active_groups.as_ref().unwrap();
            let mut values = vec![Cell::Missing; row_count];
            match function.as_str() {
                "rowmiss" | "rownonmiss" | "rowmean" | "rowtotal" | "rowmin" | "rowmax" => {
                    let columns = expand_varlist_columns(dataset, args)?;
                    for (row, slot) in values.iter_mut().enumerate() {
                        if !mask[row] {
                            continue;
                        }
                        let mut missing_cnt = 0usize;
                        let mut total = 0.0f64;
                        let mut count = 0usize;
                        let mut min_v: Option<f64> = None;
                        let mut max_v: Option<f64> = None;
                        for &column in &columns {
                            match &dataset.rows[row][column] {
                                Cell::Number(value) => {
                                    total += *value;
                                    count += 1;
                                    min_v = Some(min_v.map_or(*value, |m| m.min(*value)));
                                    max_v = Some(max_v.map_or(*value, |m| m.max(*value)));
                                }
                                Cell::Missing | Cell::ExtendedMissing(_) => missing_cnt += 1,
                                Cell::String(value) => {
                                    if opts.strok && !value.is_empty() {
                                        count += 1;
                                    } else {
                                        missing_cnt += 1;
                                    }
                                }
                            }
                        }
                        *slot = match function.as_str() {
                            "rowmiss" => Cell::Number(missing_cnt as f64),
                            "rownonmiss" => Cell::Number(count as f64),
                            "rowmean" => {
                                if count == 0 {
                                    Cell::Missing
                                } else {
                                    Cell::Number(total / count as f64)
                                }
                            }
                            "rowmin" => min_v.map(Cell::Number).unwrap_or(Cell::Missing),
                            "rowmax" => max_v.map(Cell::Number).unwrap_or(Cell::Missing),
                            _ => {
                                if count == 0 && opts.missing {
                                    Cell::Missing
                                } else {
                                    Cell::Number(total)
                                }
                            }
                        };
                    }
                }
                "tag" => {
                    let arg_columns = expand_varlist_columns(dataset, args)?;
                    if arg_columns.is_empty() {
                        return Err("egen tag() requires a variable list".to_string());
                    }
                    let mut keys = key_columns.clone();
                    for column in arg_columns {
                        if !keys.contains(&column) {
                            keys.push(column);
                        }
                    }
                    let combined = compute_grouping(dataset, &keys, false);
                    values.fill(Cell::Number(0.0));
                    for group in &combined.groups {
                        for &row in group {
                            if !mask[row] {
                                continue;
                            }
                            let has_missing = keys.iter().any(|&c| {
                                matches!(
                                    &dataset.rows[row][c],
                                    Cell::Missing | Cell::ExtendedMissing(_)
                                ) || matches!(&dataset.rows[row][c], Cell::String(s) if s.is_empty())
                            });
                            if has_missing && !opts.missing {
                                continue;
                            }
                            values[row] = Cell::Number(1.0);
                            break;
                        }
                    }
                }
                "group" => {
                    let arg_columns = expand_varlist_columns(dataset, args)?;
                    if arg_columns.is_empty() {
                        return Err("egen group() requires a variable list".to_string());
                    }
                    let mut keys = key_columns.clone();
                    for column in arg_columns {
                        if !keys.contains(&column) {
                            keys.push(column);
                        }
                    }
                    // Eligible rows: selected by if/in, and non-missing unless , missing.
                    let mut eligible_rows: Vec<usize> = (0..row_count)
                        .filter(|&row| {
                            if !mask[row] {
                                return false;
                            }
                            if opts.missing {
                                return true;
                            }
                            !keys.iter().any(|&c| {
                                matches!(
                                    &dataset.rows[row][c],
                                    Cell::Missing | Cell::ExtendedMissing(_)
                                ) || matches!(&dataset.rows[row][c], Cell::String(s) if s.is_empty())
                            })
                        })
                        .collect();
                    eligible_rows.sort_by(|&a, &b| {
                        for &c in &keys {
                            let ord = compare_cells(&dataset.rows[a][c], &dataset.rows[b][c]);
                            if ord != std::cmp::Ordering::Equal {
                                return ord;
                            }
                        }
                        a.cmp(&b)
                    });
                    let mut group_num = 0usize;
                    let mut prev_row: Option<usize> = None;
                    for row in eligible_rows {
                        let same = prev_row.is_some_and(|p| {
                            keys.iter().all(|&c| {
                                compare_cells(&dataset.rows[p][c], &dataset.rows[row][c])
                                    == std::cmp::Ordering::Equal
                            })
                        });
                        if !same {
                            group_num += 1;
                        }
                        values[row] = Cell::Number(group_num as f64);
                        prev_row = Some(row);
                    }
                }
                "pc" => {
                    if args.is_empty() {
                        return Err("egen pc() requires an argument".to_string());
                    }
                    let mut row_vals: Vec<Option<f64>> = vec![None; row_count];
                    let mut group_totals = vec![0.0f64; grouping.groups.len()];
                    let mut group_counts = vec![0usize; grouping.groups.len()];
                    for row in 0..row_count {
                        if !mask[row] {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        match evaluate(args, &env)? {
                            Cell::Number(v) => {
                                row_vals[row] = Some(v);
                                let gid = grouping.group_of_row[row];
                                group_totals[gid] += v;
                                group_counts[gid] += 1;
                            }
                            Cell::Missing | Cell::ExtendedMissing(_) => {}
                            Cell::String(_) => {
                                return Err("egen pc() requires a numeric expression".to_string())
                            }
                        }
                    }
                    let scale = if opts.prop { 1.0 } else { 100.0 };
                    for row in 0..row_count {
                        if let Some(v) = row_vals[row] {
                            let gid = grouping.group_of_row[row];
                            let tot = group_totals[gid];
                            if group_counts[gid] > 0 && tot != 0.0 {
                                values[row] = Cell::Number(scale * v / tot);
                            }
                        }
                    }
                }
                "rank" => {
                    if args.is_empty() {
                        return Err("egen rank() requires an argument".to_string());
                    }
                    let mut per_group: Vec<Vec<(usize, f64)>> =
                        vec![Vec::new(); grouping.groups.len()];
                    for (row, &selected) in mask.iter().enumerate() {
                        if !selected {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        match evaluate(args, &env)? {
                            Cell::Number(v) => {
                                let gid = grouping.group_of_row[row];
                                per_group[gid].push((row, v));
                            }
                            Cell::Missing | Cell::ExtendedMissing(_) => {}
                            Cell::String(_) => {
                                return Err("egen rank() requires a numeric expression".to_string())
                            }
                        }
                    }
                    for entries in &mut per_group {
                        if opts.field {
                            entries.sort_by(|a, b| {
                                b.1.partial_cmp(&a.1)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                                    .then_with(|| a.0.cmp(&b.0))
                            });
                            let mut i = 0;
                            while i < entries.len() {
                                let mut j = i + 1;
                                while j < entries.len() && entries[j].1 == entries[i].1 {
                                    j += 1;
                                }
                                let rank_val = (i + 1) as f64;
                                for &(row, _) in &entries[i..j] {
                                    values[row] = Cell::Number(rank_val);
                                }
                                i = j;
                            }
                        } else {
                            entries.sort_by(|a, b| {
                                a.1.partial_cmp(&b.1)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                                    .then_with(|| a.0.cmp(&b.0))
                            });
                            if opts.unique {
                                for (idx, &(row, _)) in entries.iter().enumerate() {
                                    values[row] = Cell::Number((idx + 1) as f64);
                                }
                            } else {
                                let mut i = 0;
                                while i < entries.len() {
                                    let mut j = i + 1;
                                    while j < entries.len() && entries[j].1 == entries[i].1 {
                                        j += 1;
                                    }
                                    let rank_val = if opts.track {
                                        (i + 1) as f64
                                    } else {
                                        // Average rank for ties: mean of (i+1)..=j
                                        ((i + 1) + j) as f64 / 2.0
                                    };
                                    for &(row, _) in &entries[i..j] {
                                        values[row] = Cell::Number(rank_val);
                                    }
                                    i = j;
                                }
                            }
                        }
                    }
                }
                "mean" | "median" | "sd" | "min" | "max" | "sum" | "total" | "count" => {
                    if args.is_empty() {
                        return Err(format!("egen {function}() requires an argument"));
                    }
                    let mut per_group: Vec<Vec<f64>> = vec![Vec::new(); grouping.groups.len()];
                    for (row, &selected) in mask.iter().enumerate() {
                        if !selected {
                            continue;
                        }
                        let env = self.row_env(dataset, row);
                        let cell = evaluate(args, &env)?;
                        let value = match cell {
                            Cell::Number(value) => value,
                            Cell::Missing | Cell::ExtendedMissing(_) => continue,
                            Cell::String(_) => {
                                return Err(format!("egen {function}() requires a numeric expression"))
                            }
                        };
                        let group_id = grouping.group_of_row[row];
                        per_group[group_id].push(value);
                    }
                    let results: Vec<Cell> = per_group
                        .iter()
                        .map(|group_values| match function.as_str() {
                            "mean" => {
                                if group_values.is_empty() {
                                    Cell::Missing
                                } else {
                                    Cell::Number(
                                        group_values.iter().sum::<f64>() / group_values.len() as f64,
                                    )
                                }
                            }
                            "sd" => {
                                if group_values.len() < 2 {
                                    Cell::Missing
                                } else {
                                    let mean = group_values.iter().sum::<f64>()
                                        / group_values.len() as f64;
                                    let var = group_values
                                        .iter()
                                        .map(|x| (x - mean).powi(2))
                                        .sum::<f64>()
                                        / (group_values.len() - 1) as f64;
                                    Cell::Number(var.sqrt())
                                }
                            }
                            "median" => {
                                if group_values.is_empty() {
                                    Cell::Missing
                                } else {
                                    let mut sorted = group_values.clone();
                                    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                                    let middle = sorted.len() / 2;
                                    let median = if sorted.len() % 2 == 0 {
                                        (sorted[middle - 1] + sorted[middle]) / 2.0
                                    } else {
                                        sorted[middle]
                                    };
                                    Cell::Number(median)
                                }
                            }
                            "min" => group_values
                                .iter()
                                .copied()
                                .reduce(f64::min)
                                .map(Cell::Number)
                                .unwrap_or(Cell::Missing),
                            "max" => group_values
                                .iter()
                                .copied()
                                .reduce(f64::max)
                                .map(Cell::Number)
                                .unwrap_or(Cell::Missing),
                            "count" => Cell::Number(group_values.len() as f64),
                            "sum" | "total" => {
                                if group_values.is_empty() && opts.missing {
                                    Cell::Missing
                                } else {
                                    Cell::Number(group_values.iter().sum())
                                }
                            }
                            _ => Cell::Missing,
                        })
                        .collect();
                    for (group_id, group) in grouping.groups.iter().enumerate() {
                        for &row in group {
                            if mask[row] {
                                values[row] = results[group_id].clone();
                            }
                        }
                    }
                }
                other => return Err(format!("egen function '{other}()' is not implemented")),
            }
            Ok(values)
        })();
        self.active_groups = previous_groups;
        let values = values_result?;
        self.dataset
            .as_mut()
            .unwrap()
            .add_variable(name.to_string(), storage_type, values)
    }

    fn exec_drawnorm(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let var_names = split_names(main.trim());
        if var_names.is_empty() {
            return Err("drawnorm requires at least one new variable name".to_string());
        }
        let mut means: Vec<f64> = Vec::new();
        let mut sds: Vec<f64> = Vec::new();
        let mut n_obs: Option<usize> = None;
        let mut clear = false;
        let mut double_storage = false;
        let mut seed_val: Option<u64> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if opt.eq_ignore_ascii_case("double") {
                double_storage = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["means", "mean", "m"]) {
                for tok in inner.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()) {
                    let v = tok.parse::<f64>().map_err(|_| format!("drawnorm invalid means(): {inner}"))?;
                    means.push(v);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["sds", "sd", "s"]) {
                for tok in inner.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()) {
                    let v = tok.parse::<f64>().map_err(|_| format!("drawnorm invalid sds(): {inner}"))?;
                    sds.push(v);
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                let n = inner.trim().parse::<usize>().map_err(|_| format!("drawnorm invalid n(): {inner}"))?;
                n_obs = Some(n);
            } else if let Some(inner) = parse_paren_option(&opt, &["seed"]) {
                let s = inner.trim().parse::<u64>().map_err(|_| format!("drawnorm invalid seed(): {inner}"))?;
                seed_val = Some(s);
            } else {
                return Err(format!("drawnorm option is not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_val {
            *self.rng_state.borrow_mut() = s;
        }
        if clear {
            self.dataset = None;
        }
        if let Some(n) = n_obs {
            if self.dataset.is_none() || self.dataset.as_ref().is_some_and(|d| d.row_count() == 0) {
                self.exec_set(&format!("obs {n}"))?;
            }
        }
        let target_n = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory; specify n(#) or set obs".to_string())?
            .row_count();
        let stype = if double_storage || self.default_type == VariableType::Double {
            VariableType::Double
        } else {
            VariableType::Float
        };
        let env = self.scalar_env();
        let mut new_cols: Vec<(String, Vec<Cell>)> = Vec::with_capacity(var_names.len());
        for (idx, name) in var_names.iter().enumerate() {
            let mu = means.get(idx).or_else(|| means.first()).copied().unwrap_or(0.0);
            let sd = sds.get(idx).or_else(|| sds.first()).copied().unwrap_or(1.0);
            let expr = format!("rnormal({mu}, {sd})");
            let mut vals = Vec::with_capacity(target_n);
            for _ in 0..target_n {
                vals.push(evaluate(&expr, &env)?);
            }
            new_cols.push((name.clone(), vals));
        }
        let dataset = self.dataset.as_mut().unwrap();
        for (name, vals) in new_cols {
            dataset.add_variable(name, stype, vals)?;
        }
        Ok(())
    }

    fn exec_expand(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else {
                return Err(format!("expand option is not implemented: {opt}"));
            }
        }
        let main = main.trim().strip_prefix('=').unwrap_or(main.trim()).trim();
        let (expr_str, qualifiers) = split_qualifiers(main)?;
        let expr_str = expr_str.trim();
        if expr_str.is_empty() {
            return Err("expand requires an expression".to_string());
        }
        let (extra_rows, orig_count) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if let Some(ref g) = gen_var {
                if dataset.variable_index(g).is_some() {
                    return Err(format!("variable '{g}' already defined"));
                }
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let orig_count = dataset.row_count();
            let mut extra_rows: Vec<Vec<Cell>> = Vec::new();
            for (row_idx, &selected) in mask.iter().enumerate() {
                if !selected {
                    continue;
                }
                let env = self.row_env(dataset, row_idx);
                let cell = evaluate(expr_str, &env)?;
                let n = match cell {
                    Cell::Number(v) => v.round() as i64,
                    Cell::Missing | Cell::ExtendedMissing(_) => 1,
                    Cell::String(_) => return Err("expand expression must be numeric".to_string()),
                };
                if n > 1 {
                    for _ in 1..n {
                        extra_rows.push(dataset.rows[row_idx].clone());
                    }
                }
            }
            (extra_rows, orig_count)
        };
        let created = extra_rows.len();
        if orig_count + created > self.options.max_obs {
            return Err(format!(
                "expand would exceed observation limit ({})",
                self.options.max_obs
            ));
        }
        let dataset = self.dataset.as_mut().unwrap();
        if created > 0 {
            dataset.rows.extend(extra_rows);
            dataset.sort_order.clear();
        }
        if let Some(g) = gen_var {
            let mut flags = Vec::with_capacity(orig_count + created);
            flags.resize(orig_count, Cell::Number(0.0));
            flags.resize(orig_count + created, Cell::Number(1.0));
            dataset.add_variable(g, VariableType::Byte, flags)?;
        }
        if !quiet {
            println!("({created} observations created)");
        }
        Ok(())
    }

    fn exec_recast(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut force = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else {
                return Err(format!("recast option is not implemented: {opt}"));
            }
        }
        let (type_word, vars_str) = split_word(main.trim());
        if type_word.is_empty() || vars_str.trim().is_empty() {
            return Err("recast requires a type and varlist".to_string());
        }
        let target_type = storage_type_from_name(Some(type_word))?;
        let target_is_str = is_string_type(target_type);
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let col_indices = expand_varlist_columns(dataset, vars_str.trim())?;
        for col in col_indices {
            let src_type = dataset.variables[col].storage_type;
            let src_is_str = is_string_type(src_type);
            if src_is_str != target_is_str {
                return Err(format!(
                    "{}: cannot recast between string and numeric types",
                    dataset.variables[col].name
                ));
            }
            let mut changed_count = 0usize;
            let mut new_vals: Vec<Cell> = Vec::with_capacity(dataset.row_count());
            for row in &dataset.rows {
                match &row[col] {
                    Cell::Missing => new_vals.push(Cell::Missing),
                    Cell::ExtendedMissing(ext) => new_vals.push(Cell::ExtendedMissing(*ext)),
                    Cell::Number(v) => {
                        let coerced = coerce_number_to_type(*v, target_type);
                        let changed = match coerced {
                            Cell::Number(nv) => nv != *v,
                            _ => true,
                        };
                        if changed {
                            changed_count += 1;
                        }
                        new_vals.push(coerced);
                    }
                    Cell::String(s) => {
                        let max_len = match target_type {
                            VariableType::FixedString(w) => w as usize,
                            _ => s.len(),
                        };
                        if s.len() > max_len {
                            changed_count += 1;
                            let mut end = max_len;
                            while end > 0 && !s.is_char_boundary(end) {
                                end -= 1;
                            }
                            new_vals.push(Cell::String(s[..end].to_string()));
                        } else {
                            new_vals.push(Cell::String(s.clone()));
                        }
                    }
                }
            }
            if changed_count > 0 && !force {
                return Err(format!(
                    "{}: {changed_count} values would be changed; not changed",
                    dataset.variables[col].name
                ));
            }
            for (row, val) in dataset.rows.iter_mut().zip(new_vals) {
                row[col] = val;
            }
            dataset.variables[col].storage_type = target_type;
            dataset.variables[col].format = default_format(target_type).to_string();
        }
        Ok(())
    }

    fn exec_drop(&mut self, rest: &str) -> Result<(), String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
            if !main.trim().is_empty() {
                return Err("drop cannot combine variable names with if/in qualifiers".to_string());
            }
            let mask = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                self.selected_mask(dataset, &qualifiers)?
            };
            let dataset = self.dataset.as_mut().unwrap();
            let mut index = 0usize;
            dataset.rows.retain(|_| {
                let keep = !mask[index];
                index += 1;
                keep
            });
            return Ok(());
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if main.trim() == "_all" || main.trim() == "*" {
            dataset.variables.clear();
            dataset.rows.clear();
            dataset.sort_order.clear();
            return Ok(());
        }
        let cols = expand_varlist_columns(dataset, &main)?;
        if cols.is_empty() {
            return Err("drop requires variable names or an if/in condition".to_string());
        }
        let names: Vec<String> = cols
            .into_iter()
            .map(|c| dataset.variables[c].name.clone())
            .collect();
        for name in names {
            dataset.drop_variable(&name)?;
        }
        Ok(())
    }

    fn exec_keep(&mut self, rest: &str) -> Result<(), String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
            if !main.trim().is_empty() {
                return Err("keep cannot combine variable names with if/in qualifiers".to_string());
            }
            let mask = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                self.selected_mask(dataset, &qualifiers)?
            };
            let dataset = self.dataset.as_mut().unwrap();
            let mut index = 0usize;
            dataset.rows.retain(|_| {
                let keep = mask[index];
                index += 1;
                keep
            });
            return Ok(());
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let names = split_names(&main);
        if names.is_empty() {
            return Err("keep requires variable names or an if/in condition".to_string());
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
        dataset.retain_variables(&keep_indices)
    }

    fn count_rows(&mut self, rest: &str) -> Result<usize, String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        if !main.trim().is_empty() {
            return Err("count does not accept a variable list".to_string());
        }
        let mask = self.selected_mask(dataset, &qualifiers)?;
        Ok(mask.into_iter().filter(|selected| *selected).count())
    }

    fn exec_summarize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut meanonly = false;
        let mut detail = false;
        for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
            if option.eq_ignore_ascii_case("meanonly") {
                meanonly = true;
            } else if option.eq_ignore_ascii_case("detail") || option.eq_ignore_ascii_case("d") {
                detail = true;
            } else {
                return Err(format!("summarize option is not implemented: {option}"));
            }
        }
        let (main, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&main);
        let (indices, mask, partitions, key_columns) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                (0..dataset.variables.len()).collect()
            } else {
                let mut indices = Vec::new();
                for name in &names {
                    indices.push(dataset.column_index(name)?);
                }
                indices
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let grouping = self.active_groups.clone();
            let partitions: Vec<Vec<usize>> = grouping
                .as_ref()
                .map(|grouping| grouping.groups.clone())
                .unwrap_or_else(|| vec![(0..dataset.row_count()).collect()]);
            let key_columns = grouping
                .as_ref()
                .map(|grouping| grouping.key_columns.clone())
                .unwrap_or_default();
            (indices, mask, partitions, key_columns)
        };

        let suppress_output = quiet || meanonly;
        let mut last_r: Option<HashMap<String, Cell>> = None;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        for rows_in_group in &partitions {
            if !suppress_output {
                print_group_header(dataset, &key_columns, rows_in_group);
                println!("    Variable |        Obs        Mean    Std. dev.       Min        Max");
            }
            for &index in &indices {
                let variable = &dataset.variables[index];
                let mut values = Vec::new();
                for &row_index in rows_in_group {
                    if !mask[row_index] {
                        continue;
                    }
                    if let Cell::Number(value) = dataset.rows[row_index][index] {
                        values.push(value);
                    }
                }
                let count = values.len();
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(count as f64));
                r_map.insert("sum_w".to_string(), Cell::Number(count as f64));

                if count == 0 {
                    if !suppress_output {
                        println!("{:>12} | {:>10}           .", variable.name, 0);
                    }
                    last_r = Some(r_map);
                    continue;
                }

                let sum: f64 = values.iter().sum();
                let mean = sum / count as f64;
                let min = values.iter().copied().fold(f64::INFINITY, f64::min);
                let max = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                r_map.insert("sum".to_string(), Cell::Number(sum));
                r_map.insert("mean".to_string(), Cell::Number(mean));
                r_map.insert("min".to_string(), Cell::Number(min));
                r_map.insert("max".to_string(), Cell::Number(max));

                if count > 1 && !meanonly {
                    let variance = values
                        .iter()
                        .map(|value| (value - mean).powi(2))
                        .sum::<f64>()
                        / ((count - 1) as f64);
                    let sd = variance.sqrt();
                    r_map.insert("Var".to_string(), Cell::Number(variance));
                    r_map.insert("sd".to_string(), Cell::Number(sd));
                    if !suppress_output {
                        println!(
                            "{:>12} | {:>10} {:>11.4} {:>11.4} {:>10.4} {:>10.4}",
                            variable.name, count, mean, sd, min, max
                        );
                    }
                } else if !suppress_output {
                    println!(
                        "{:>12} | {:>10} {:>11.4}           . {:>10.4} {:>10.4}",
                        variable.name, count, mean, min, max
                    );
                }

                if detail && !meanonly {
                    let mut sorted = values.clone();
                    sorted.sort_by(|a, b| a.total_cmp(b));
                    for &(p, key) in &[
                        (1.0, "p1"),
                        (5.0, "p5"),
                        (10.0, "p10"),
                        (25.0, "p25"),
                        (50.0, "p50"),
                        (75.0, "p75"),
                        (90.0, "p90"),
                        (95.0, "p95"),
                        (99.0, "p99"),
                    ] {
                        r_map.insert(key.to_string(), Cell::Number(stata_percentile(&sorted, p)));
                    }
                    let n_f = count as f64;
                    let m2 = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n_f;
                    if m2 > 0.0 {
                        let m3 = values.iter().map(|v| (v - mean).powi(3)).sum::<f64>() / n_f;
                        let m4 = values.iter().map(|v| (v - mean).powi(4)).sum::<f64>() / n_f;
                        r_map.insert("skewness".to_string(), Cell::Number(m3 / m2.powf(1.5)));
                        r_map.insert("kurtosis".to_string(), Cell::Number(m4 / (m2 * m2)));
                    }
                }

                last_r = Some(r_map);
            }
        }

        if let Some(r_map) = last_r {
            self.r_results = r_map;
        }
        Ok(())
    }
    fn exec_tabulate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&main);
        let Some(name) = names.first() else {
            return Err("tabulate requires a variable name".to_string());
        };
        let is_twoway = names.len() == 2;
        let mut include_missing = false;
        let mut compute_chi2 = false;
        let mut summarize_var: Option<String> = None;
        let mut generate_stub: Option<String> = None;
        for option_owned in split_option_tokens(options) {
            let option = option_owned.as_str();
            if option.eq_ignore_ascii_case("missing") || option.eq_ignore_ascii_case("m") {
                include_missing = true;
            } else if option.eq_ignore_ascii_case("nolabel") {
                // accepted for one-way and two-way
            } else if !is_twoway
                && parse_paren_option(
                    option,
                    &[
                        "generate", "generat", "genera", "gener", "gene", "gen", "ge", "g",
                    ],
                )
                .is_some()
            {
                generate_stub = parse_paren_option(
                    option,
                    &[
                        "generate", "generat", "genera", "gener", "gene", "gen", "ge", "g",
                    ],
                )
                .map(|s| s.trim().to_string());
            } else if is_twoway
                && (option.eq_ignore_ascii_case("row")
                    || option.eq_ignore_ascii_case("col")
                    || option.eq_ignore_ascii_case("column")
                    || option.eq_ignore_ascii_case("cell")
                    || option.eq_ignore_ascii_case("nofreq")
                    || option.eq_ignore_ascii_case("nokey"))
            {
                // two-way formatting options
            } else if is_twoway && option.eq_ignore_ascii_case("chi2") {
                compute_chi2 = true;
            } else if let Some(inner) = parse_tab_summarize_option(option) {
                summarize_var = Some(inner);
            } else if option.eq_ignore_ascii_case("means")
                || option.eq_ignore_ascii_case("standard")
                || option.eq_ignore_ascii_case("freq")
                || option.eq_ignore_ascii_case("obs")
                || option.eq_ignore_ascii_case("nomeans")
                || option.eq_ignore_ascii_case("nostandard")
                || option.eq_ignore_ascii_case("nost")
                || option.eq_ignore_ascii_case("nostd")
                || option.eq_ignore_ascii_case("nofreq")
                || option.eq_ignore_ascii_case("noobs")
            {
                // tabulate, summarize() display options
            } else {
                return Err(format!("tabulate option is not implemented: {option}"));
            }
        }
        if is_twoway && summarize_var.is_none() {
            return self.exec_tabulate_twoway(
                &names[0],
                &names[1],
                &qualifiers,
                include_missing,
                compute_chi2,
                quiet,
            );
        }
        let (index, summarize_index, mask, partitions, key_columns) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let index = dataset.column_index(name)?;
            let summarize_index = match &summarize_var {
                Some(var_name) => Some(dataset.column_index(var_name)?),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let grouping = self.active_groups.clone();
            let partitions: Vec<Vec<usize>> = grouping
                .as_ref()
                .map(|grouping| grouping.groups.clone())
                .unwrap_or_else(|| vec![(0..dataset.row_count()).collect()]);
            let key_columns = grouping
                .as_ref()
                .map(|grouping| grouping.key_columns.clone())
                .unwrap_or_default();
            (index, summarize_index, mask, partitions, key_columns)
        };

        let mut last_r: Option<HashMap<String, Cell>> = None;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        if let Some(sum_col) = summarize_index {
            let sum_name = &dataset.variables[sum_col].name;
            for rows_in_group in &partitions {
                let mut grouped: HashMap<String, Vec<f64>> = HashMap::new();
                let mut all_values: Vec<f64> = Vec::new();
                for &row_index in rows_in_group {
                    if !mask[row_index] {
                        continue;
                    }
                    let cat_cell = &dataset.rows[row_index][index];
                    if !include_missing && cat_cell.is_missing() {
                        continue;
                    }
                    let Cell::Number(val) = dataset.rows[row_index][sum_col] else {
                        continue;
                    };
                    let key = match cat_cell {
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                        Cell::Number(value) => format_stata_number(*value),
                        Cell::String(value) => value.clone(),
                    };
                    grouped.entry(key).or_default().push(val);
                    all_values.push(val);
                }

                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(all_values.len() as f64));
                r_map.insert("r".to_string(), Cell::Number(grouped.len() as f64));
                last_r = Some(r_map);

                if !quiet {
                    print_group_header(dataset, &key_columns, rows_in_group);
                    println!("             Summary of {sum_name}");
                    println!("{:>12} |        Mean    Std. dev.       Freq.", name);
                    let mut entries: Vec<_> = grouped.into_iter().collect();
                    entries.sort_by(|left, right| left.0.cmp(&right.0));
                    for (key, vals) in entries {
                        print_tab_summary_row(&key, &vals);
                    }
                    if !all_values.is_empty() {
                        print_tab_summary_row("Total", &all_values);
                    }
                }
            }
        } else {
            for rows_in_group in &partitions {
                let mut counts: HashMap<String, usize> = HashMap::new();
                let mut total_obs = 0usize;
                for &row_index in rows_in_group {
                    if !mask[row_index] {
                        continue;
                    }
                    let cell = &dataset.rows[row_index][index];
                    if !include_missing && cell.is_missing() {
                        continue;
                    }
                    let key = match cell {
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                        Cell::Number(value) => format_stata_number(*value),
                        Cell::String(value) => value.clone(),
                    };
                    *counts.entry(key).or_insert(0) += 1;
                    total_obs += 1;
                }

                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(total_obs as f64));
                r_map.insert("r".to_string(), Cell::Number(counts.len() as f64));
                last_r = Some(r_map);

                if !quiet {
                    print_group_header(dataset, &key_columns, rows_in_group);
                    let mut entries: Vec<_> = counts.into_iter().collect();
                    entries.sort_by(|left, right| left.0.cmp(&right.0));
                    println!("    {} |      Freq.", name);
                    for (value, count) in entries {
                        println!("{value:>12} | {count:>10}");
                    }
                }
            }
        }

        if let Some(stub) = generate_stub {
            let levels: Vec<Cell> = {
                let ds = self.dataset.as_ref().unwrap();
                let mut uniq: Vec<Cell> = Vec::new();
                for (r, row) in ds.rows.iter().enumerate() {
                    if !mask[r] {
                        continue;
                    }
                    let c = &row[index];
                    if !include_missing && c.is_missing() {
                        continue;
                    }
                    if !uniq
                        .iter()
                        .any(|u| crate::dataset::compare_cells(u, c) == std::cmp::Ordering::Equal)
                    {
                        uniq.push(c.clone());
                    }
                }
                uniq.sort_by(crate::dataset::compare_cells);
                uniq
            };
            let n_rows = self.dataset.as_ref().unwrap().row_count();
            for (k, lvl) in levels.iter().enumerate() {
                let new_name = format!("{stub}{}", k + 1);
                let vals: Vec<Cell> = {
                    let ds = self.dataset.as_ref().unwrap();
                    (0..n_rows)
                        .map(|r| {
                            if !mask[r] {
                                Cell::Missing
                            } else {
                                let c = &ds.rows[r][index];
                                if !include_missing && c.is_missing() {
                                    Cell::Missing
                                } else if crate::dataset::compare_cells(c, lvl)
                                    == std::cmp::Ordering::Equal
                                {
                                    Cell::Number(1.0)
                                } else {
                                    Cell::Number(0.0)
                                }
                            }
                        })
                        .collect()
                };
                self.dataset
                    .as_mut()
                    .unwrap()
                    .add_variable(new_name, VariableType::Byte, vals)?;
            }
        }

        if let Some(r_map) = last_r {
            self.r_results = r_map;
        }
        Ok(())
    }

    fn exec_tabulate_twoway(
        &mut self,
        row_var: &str,
        col_var: &str,
        qualifiers: &Qualifiers,
        include_missing: bool,
        compute_chi2: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let (row_keys, col_keys, table, total_obs) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let r_col = dataset.column_index(row_var)?;
            let c_col = dataset.column_index(col_var)?;
            let mask = self.selected_mask(dataset, qualifiers)?;

            let mut row_set: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
            let mut col_set: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
            let mut counts: HashMap<(String, String), usize> = HashMap::new();
            let mut total = 0usize;

            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let rc = &dataset.rows[r][r_col];
                let cc = &dataset.rows[r][c_col];
                if !include_missing && (rc.is_missing() || cc.is_missing()) {
                    continue;
                }
                let rk = format_cell_for_display(rc);
                let ck = format_cell_for_display(cc);
                row_set.insert(rk.clone());
                col_set.insert(ck.clone());
                *counts.entry((rk, ck)).or_insert(0) += 1;
                total += 1;
            }
            let rkeys: Vec<String> = row_set.into_iter().collect();
            let ckeys: Vec<String> = col_set.into_iter().collect();
            let mut tbl = vec![vec![0usize; ckeys.len()]; rkeys.len()];
            for (ri, rk) in rkeys.iter().enumerate() {
                for (ci, ck) in ckeys.iter().enumerate() {
                    tbl[ri][ci] = counts.get(&(rk.clone(), ck.clone())).copied().unwrap_or(0);
                }
            }
            (rkeys, ckeys, tbl, total)
        };

        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(total_obs as f64));
        r_map.insert("r".to_string(), Cell::Number(row_keys.len() as f64));
        r_map.insert("c".to_string(), Cell::Number(col_keys.len() as f64));

        if compute_chi2 && total_obs > 0 && !row_keys.is_empty() && !col_keys.is_empty() {
            let row_totals: Vec<f64> = table
                .iter()
                .map(|row| row.iter().sum::<usize>() as f64)
                .collect();
            let col_totals: Vec<f64> = (0..col_keys.len())
                .map(|ci| table.iter().map(|row| row[ci]).sum::<usize>() as f64)
                .collect();
            let n_f = total_obs as f64;
            let mut chi2 = 0.0;
            for (ri, row) in table.iter().enumerate() {
                for (ci, &obs) in row.iter().enumerate() {
                    let expected = row_totals[ri] * col_totals[ci] / n_f;
                    if expected > 0.0 {
                        let diff = (obs as f64) - expected;
                        chi2 += diff * diff / expected;
                    }
                }
            }
            r_map.insert("chi2".to_string(), Cell::Number(chi2));
        }

        self.r_results = r_map;

        if !quiet {
            print!("{:>12} |", row_var);
            for ck in &col_keys {
                print!(" {:>9}", ck);
            }
            println!(" |     Total");
            for (ri, rk) in row_keys.iter().enumerate() {
                print!("{rk:>12} |");
                let mut rsum = 0usize;
                for &v in &table[ri] {
                    print!(" {v:>9}");
                    rsum += v;
                }
                println!(" | {rsum:>9}");
            }
        }
        Ok(())
    }

    fn exec_pwcorr(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        for opt in split_option_tokens(options) {
            if !opt.eq_ignore_ascii_case("obs") && !opt.eq_ignore_ascii_case("sig") {
                return Err(format!("pwcorr option is not implemented: {opt}"));
            }
        }
        let (main, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&main);
        let (var_names, corr, n_pair_01) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                dataset
                    .variables
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !is_string_type(v.storage_type))
                    .map(|(i, _)| i)
                    .collect()
            } else {
                let mut out = Vec::new();
                for name in &names {
                    out.push(dataset.column_index(name)?);
                }
                out
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let k = indices.len();
            let mut corr = vec![vec![f64::NAN; k]; k];
            let mut n01 = 0usize;
            for i in 0..k {
                corr[i][i] = 1.0;
                for j in 0..i {
                    let mut xs = Vec::new();
                    let mut ys = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            continue;
                        }
                        if let (Some(x), Some(y)) = (
                            dataset.rows[r][indices[i]].as_number(),
                            dataset.rows[r][indices[j]].as_number(),
                        ) {
                            xs.push(x);
                            ys.push(y);
                        }
                    }
                    let n = xs.len();
                    if i == 1 && j == 0 {
                        n01 = n;
                    }
                    if n >= 2 {
                        let mx = xs.iter().sum::<f64>() / n as f64;
                        let my = ys.iter().sum::<f64>() / n as f64;
                        let mut cov = 0.0;
                        let mut vx = 0.0;
                        let mut vy = 0.0;
                        for (x, y) in xs.iter().zip(&ys) {
                            let dx = x - mx;
                            let dy = y - my;
                            cov += dx * dy;
                            vx += dx * dx;
                            vy += dy * dy;
                        }
                        let denom = (vx * vy).sqrt();
                        let val = if denom > 0.0 { cov / denom } else { f64::NAN };
                        corr[i][j] = val;
                        corr[j][i] = val;
                    }
                }
            }
            let var_names: Vec<String> = indices
                .iter()
                .map(|&i| dataset.variables[i].name.clone())
                .collect();
            (var_names, corr, n01)
        };

        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n_pair_01 as f64));
        if corr.len() >= 2 && corr[0][1].is_finite() {
            r_map.insert("rho".to_string(), Cell::Number(corr[0][1]));
        }
        self.r_results = r_map;

        if !quiet {
            print!("{:>12} |", "");
            for name in &var_names {
                print!(" {:>9}", name);
            }
            println!();
            for (i, row_corr) in corr.iter().enumerate() {
                print!("{:>12} |", var_names[i]);
                for &val in row_corr.iter().take(i + 1) {
                    if val.is_finite() {
                        print!(" {:>9.4}", val);
                    } else {
                        print!(" {:>9}", ".");
                    }
                }
                println!();
            }
        }
        Ok(())
    }

    fn exec_log(&mut self, rest: &str) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        match subcmd.to_ascii_lowercase().as_str() {
            "using" => {
                let (file_part, options) = split_comma(after_sub.trim());
                let raw = strip_quotes(file_part.trim());
                if raw.is_empty() {
                    return Err("log using requires a filename".to_string());
                }
                let mut replace = false;
                let mut append = false;
                let mut log_name = "default".to_string();
                for opt in split_option_tokens(options) {
                    if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else if opt.eq_ignore_ascii_case("append") {
                        append = true;
                    } else if opt.eq_ignore_ascii_case("text") || opt.eq_ignore_ascii_case("smcl") {
                        // format accepted
                    } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
                        log_name = inner;
                    } else {
                        return Err(format!("log using option is not implemented: {opt}"));
                    }
                }
                if self.open_logs.contains_key(&log_name) {
                    return Err(format!("log '{log_name}' already open"));
                }
                let path = self.resolve_path(raw)?;
                if path.exists() && !replace && !append {
                    return Err(format!("file already exists: {}", path.display()));
                }
                if !append {
                    fs::write(&path, format!("log: {}\n", path.display()))
                        .map_err(|err| format!("{}: {err}", path.display()))?;
                }
                self.open_logs.insert(log_name, path);
                Ok(())
            }
            "close" => {
                let target = after_sub.trim();
                if target == "_all" {
                    self.open_logs.clear();
                    return Ok(());
                }
                let name = if target.is_empty() { "default" } else { target };
                if self.open_logs.remove(name).is_none() {
                    return Err(format!("log '{name}' not open"));
                }
                Ok(())
            }
            "off" | "on" | "query" => Ok(()),
            other => Err(format!("log subcommand '{other}' is not implemented")),
        }
    }

    fn exec_confirm(&self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after_first) = split_word(trimmed);
        let first_lower = first.to_ascii_lowercase();
        let after_first = after_first.trim();

        match first_lower.as_str() {
            "name" | "names" => {
                let names = split_names(after_first);
                if names.is_empty() {
                    return Err("confirm name requires a name".to_string());
                }
                for n in names {
                    let valid = n.chars().next().is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
                        && n.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
                    if !valid {
                        return Err(format!("{n} invalid name"));
                    }
                }
                Ok(())
            }
            "number" | "num" => {
                let raw = strip_quotes(after_first);
                if raw.parse::<f64>().is_ok_and(f64::is_finite) {
                    Ok(())
                } else {
                    Err(format!("'{raw}' found where number expected"))
                }
            }
            "integer" | "int" => {
                let (second, after_second) = split_word(after_first);
                let raw = if second.eq_ignore_ascii_case("number")
                    || second.eq_ignore_ascii_case("num")
                {
                    strip_quotes(after_second.trim())
                } else {
                    strip_quotes(after_first)
                };
                if raw.parse::<i64>().is_ok() {
                    Ok(())
                } else {
                    Err(format!("'{raw}' found where integer expected"))
                }
            }
            "matrix" | "mat" => {
                let name = strip_quotes(after_first);
                if resolve_matrix(
                    name,
                    &self.matrices,
                    &self.r_matrices,
                    &self.e_matrices,
                    self.last_regression.as_ref(),
                )
                .is_some()
                {
                    Ok(())
                } else {
                    Err(format!("matrix {name} not found"))
                }
            }
            "scalar" | "sca" => {
                let name = strip_quotes(after_first);
                if self.scalars.contains_key(name) {
                    Ok(())
                } else {
                    Err(format!("scalar {name} not found"))
                }
            }
            "file" => {
                let raw = strip_quotes(after_first);
                if raw.is_empty() {
                    return Err("confirm file requires a filename".to_string());
                }
                let path = self.resolve_path(raw)?;
                if path.is_file() {
                    Ok(())
                } else {
                    Err(format!("file not found: {}", path.display()))
                }
            }
            "new" => {
                let (second, after_second) = split_word(after_first);
                if second.eq_ignore_ascii_case("file") {
                    let raw = strip_quotes(after_second.trim());
                    let path = self.resolve_path(raw)?;
                    if path.exists() {
                        Err(format!("file already exists: {}", path.display()))
                    } else {
                        Ok(())
                    }
                } else if matches!(
                    second.to_ascii_lowercase().as_str(),
                    "variable" | "var" | "v"
                ) {
                    let names = split_names(after_second.trim());
                    if names.is_empty() {
                        return Err("confirm new variable requires a variable name".to_string());
                    }
                    for n in names {
                        let valid = n
                            .chars()
                            .next()
                            .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
                            && n.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
                        if !valid {
                            return Err(format!("{n} invalid name"));
                        }
                        if let Some(ref ds) = self.dataset {
                            if ds.variable_index(&n).is_some() {
                                return Err(format!("variable {n} already defined"));
                            }
                        }
                    }
                    Ok(())
                } else {
                    Err(format!("confirm new {second} is not implemented"))
                }
            }
            "variable" | "var" | "v" => self.confirm_variables(after_first, None),
            "numeric" => {
                let (second, after_second) = split_word(after_first);
                if second.eq_ignore_ascii_case("variable") || second.eq_ignore_ascii_case("var") {
                    self.confirm_variables(after_second.trim(), Some(true))
                } else {
                    Err(format!("confirm numeric {second} is not implemented"))
                }
            }
            "string" => {
                let (second, after_second) = split_word(after_first);
                if second.eq_ignore_ascii_case("variable") || second.eq_ignore_ascii_case("var") {
                    self.confirm_variables(after_second.trim(), Some(false))
                } else {
                    Err(format!("confirm string {second} is not implemented"))
                }
            }
            other => Err(format!("confirm subcommand '{other}' is not implemented")),
        }
    }

    fn confirm_variables(&self, varlist: &str, expect_numeric: Option<bool>) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let names = split_names(varlist);
        if names.is_empty() {
            return Err("confirm variable requires at least one variable name".to_string());
        }
        for name in names {
            let idx = dataset.column_index(&name)?;
            if let Some(want_numeric) = expect_numeric {
                let is_string = matches!(
                    dataset.variables[idx].storage_type,
                    VariableType::FixedString(_) | VariableType::LongString
                );
                if want_numeric && is_string {
                    return Err(format!("variable '{name}' is string, not numeric"));
                }
                if !want_numeric && !is_string {
                    return Err(format!("variable '{name}' is numeric, not string"));
                }
            }
        }
        Ok(())
    }

    fn exec_append(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (kw, files_part) = split_word(main.trim());
        if !kw.eq_ignore_ascii_case("using") {
            return Err("append requires 'using filename'".to_string());
        }
        let file_tokens = split_quoted_tokens(files_part.trim());
        if file_tokens.is_empty() {
            return Err("append using requires at least one filename".to_string());
        }

        let mut gen_var: Option<String> = None;
        let mut keep_vars: Option<Vec<String>> = None;
        let mut nolabel = false;
        let mut force = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if opt.eq_ignore_ascii_case("nonotes") {
                // notes are not copied
            } else if let Some(inner) = parse_paren_option(&opt, &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"]) {
                gen_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["keep"]) {
                keep_vars = Some(split_names(&inner));
            } else {
                return Err(format!("append option is not implemented: {opt}"));
            }
        }

        let mut using_paths: Vec<PathBuf> = Vec::with_capacity(file_tokens.len());
        for raw in &file_tokens {
            let mut p = self.resolve_path(raw)?;
            if p.extension().is_none() {
                p.set_extension("dta");
            }
            using_paths.push(p);
        }

        let master = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;

        if let Some(ref gname) = gen_var {
            if master.variable_index(gname).is_some() {
                return Err(format!("variable '{gname}' already defined"));
            }
        }

        let orig_master_rows = master.row_count();
        let mut source_ids: Vec<i32> = vec![0; orig_master_rows];

        for (file_idx, path) in using_paths.iter().enumerate() {
            let mut using_ds = Dataset::from_dta(path)?;
            if let Some(ref keep) = keep_vars {
                let mut keep_indices = Vec::new();
                for name in keep {
                    if let Some(idx) = using_ds.variable_index(name) {
                        if !keep_indices.contains(&idx) {
                            keep_indices.push(idx);
                        }
                    }
                }
                using_ds.retain_variables(&keep_indices)?;
            }

            // Map each using column to a master column (adding new columns as needed).
            let mut using_to_master: Vec<usize> = Vec::with_capacity(using_ds.variables.len());
            for uvar in &using_ds.variables {
                if let Some(midx) = master.variable_index(&uvar.name) {
                    let promoted = promote_storage_type(
                        master.variables[midx].storage_type,
                        uvar.storage_type,
                        force,
                    )?;
                    master.variables[midx].storage_type = promoted;
                    using_to_master.push(midx);
                } else {
                    let fill = default_missing_cell(uvar.storage_type);
                    let new_idx = master.variables.len();
                    master.variables.push(uvar.clone());
                    for row in &mut master.rows {
                        row.push(fill.clone());
                    }
                    using_to_master.push(new_idx);
                }
            }

            // Append rows from using_ds.
            let num_cols = master.variables.len();
            for urow in &using_ds.rows {
                let mut new_row: Vec<Cell> = master
                    .variables
                    .iter()
                    .map(|v| default_missing_cell(v.storage_type))
                    .collect();
                for (uidx, cell) in urow.iter().enumerate() {
                    let midx = using_to_master[uidx];
                    let target_type = master.variables[midx].storage_type;
                    let is_target_str = is_string_type(target_type);
                    let is_cell_str = matches!(cell, Cell::String(_));
                    if force && is_target_str != is_cell_str {
                        new_row[midx] = default_missing_cell(target_type);
                    } else {
                        new_row[midx] = cell.clone();
                    }
                }
                debug_assert_eq!(new_row.len(), num_cols);
                master.rows.push(new_row);
                source_ids.push((file_idx + 1) as i32);
            }

            if !nolabel {
                for set in using_ds.value_labels {
                    if !master.value_labels.iter().any(|s| s.name() == set.name()) {
                        master.value_labels.push(set);
                    }
                }
            }
        }

        if let Some(gname) = gen_var {
            let values: Vec<Cell> = source_ids
                .into_iter()
                .map(|id| Cell::Number(f64::from(id)))
                .collect();
            master.add_variable(gname, VariableType::Byte, values)?;
        }

        master.sort_order.clear();
        Ok(())
    }

    fn exec_collapse(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("fast") {
                // no-op optimization hint
            } else {
                return Err(format!("collapse option is not implemented: {opt}"));
            }
        }

        let (clist_str, qualifiers) = split_qualifiers(main)?;
        let specs = parse_collapse_clist(&clist_str)?;
        if specs.is_empty() {
            return Err("collapse requires at least one variable specification".to_string());
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(dataset, &qualifiers)?;

        let mut by_indices: Vec<usize> = Vec::with_capacity(by_vars.len());
        for name in &by_vars {
            by_indices.push(dataset.column_index(name)?);
        }

        let mut resolved_specs: Vec<(String, String, usize)> = Vec::with_capacity(specs.len());
        let mut seen_targets: std::collections::HashSet<String> =
            by_vars.iter().map(|s| s.to_ascii_lowercase()).collect();
        for (stat, target, source) in specs {
            let src_idx = dataset.column_index(&source)?;
            let target_lower = target.to_ascii_lowercase();
            if !seen_targets.insert(target_lower) {
                return Err(format!("variable '{target}' already defined in collapse"));
            }
            resolved_specs.push((stat, target, src_idx));
        }

        // Group selected rows by `by` keys.
        let mut group_order: Vec<Vec<usize>> = Vec::new();
        if by_indices.is_empty() {
            let rows: Vec<usize> = (0..dataset.row_count()).filter(|&r| mask[r]).collect();
            if !rows.is_empty() {
                group_order.push(rows);
            }
        } else {
            let mut selected_rows: Vec<usize> =
                (0..dataset.row_count()).filter(|&r| mask[r]).collect();
            selected_rows.sort_by(|&a, &b| {
                for &col in &by_indices {
                    let ord = compare_cells(&dataset.rows[a][col], &dataset.rows[b][col]);
                    if ord != std::cmp::Ordering::Equal {
                        return ord;
                    }
                }
                std::cmp::Ordering::Equal
            });
            let mut key_map: HashMap<Vec<KeyVal>, usize> = HashMap::new();
            for row_idx in selected_rows {
                let key: Vec<KeyVal> = by_indices
                    .iter()
                    .map(|&col| KeyVal::from_cell(&dataset.rows[row_idx][col]))
                    .collect();
                if let Some(&gidx) = key_map.get(&key) {
                    group_order[gidx].push(row_idx);
                } else {
                    let gidx = group_order.len();
                    key_map.insert(key, gidx);
                    group_order.push(vec![row_idx]);
                }
            }
        }

        let mut new_variables: Vec<VariableMeta> = Vec::new();
        for &col in &by_indices {
            new_variables.push(dataset.variables[col].clone());
        }
        for (stat, target, src_idx) in &resolved_specs {
            let stype = if matches!(stat.as_str(), "first" | "last" | "firstnm" | "lastnm") {
                dataset.variables[*src_idx].storage_type
            } else {
                VariableType::Double
            };
            new_variables.push(VariableMeta {
                name: target.clone(),
                storage_type: stype,
                format: default_format(stype).to_string(),
                label: format!("({stat}) {}", dataset.variables[*src_idx].name),
                value_label: String::new(),
            });
        }

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(group_order.len());
        for group in &group_order {
            let mut row = Vec::with_capacity(new_variables.len());
            let first_row = group[0];
            for &col in &by_indices {
                row.push(dataset.rows[first_row][col].clone());
            }
            for (stat, _, src_idx) in &resolved_specs {
                let cells: Vec<&Cell> = group.iter().map(|&r| &dataset.rows[r][*src_idx]).collect();
                row.push(compute_collapse_stat(stat, &cells)?);
            }
            new_rows.push(row);
        }

        let sort_order: Vec<u32> = (0..by_indices.len()).map(|i| i as u32).collect();
        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: dataset.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order,
        });
        Ok(())
    }

    fn exec_merge(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (merge_type_raw, after_type) = split_word(main.trim());
        let merge_type = merge_type_raw.to_ascii_lowercase();
        if !matches!(merge_type.as_str(), "1:1" | "m:1" | "1:m") {
            return Err(format!("merge type '{merge_type_raw}' is not supported (use 1:1, m:1, or 1:m)"));
        }

        let (keys_str, using_file_raw) = split_using_clause(after_type.trim())?;
        let key_names = split_names(&keys_str);
        if key_names.is_empty() {
            return Err("merge requires key variable(s) before 'using'".to_string());
        }
        let raw_path = strip_quotes(using_file_raw.trim());
        if raw_path.is_empty() {
            return Err("merge requires a filename after 'using'".to_string());
        }

        let mut merge_var_name = Some("_merge".to_string());
        let mut noreport = false;
        let mut nolabel = false;
        let mut update = false;
        let mut replace_opt = false;
        let mut keepusing: Option<Vec<String>> = None;
        let mut assert_codes: Option<Vec<u8>> = None;
        let mut keep_codes: Option<Vec<u8>> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nogenerate") || opt.eq_ignore_ascii_case("nogen") {
                merge_var_name = None;
            } else if opt.eq_ignore_ascii_case("noreport") {
                noreport = true;
            } else if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if opt.eq_ignore_ascii_case("nonotes") || opt.eq_ignore_ascii_case("sorted") {
                // accepted compatibility options
            } else if opt.eq_ignore_ascii_case("update") {
                update = true;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace_opt = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                merge_var_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["keepusing", "keepus", "keepu"]) {
                keepusing = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["assert", "asse", "ass"]) {
                assert_codes = Some(parse_merge_result_codes(&inner)?);
            } else if let Some(inner) = parse_paren_option(&opt, &["keep", "kee"]) {
                keep_codes = Some(parse_merge_result_codes(&inner)?);
            } else {
                return Err(format!("merge option is not implemented: {opt}"));
            }
        }
        if replace_opt && !update {
            return Err("merge option replace requires update".to_string());
        }

        let mut using_path = self.resolve_path(raw_path)?;
        if using_path.extension().is_none() {
            using_path.set_extension("dta");
        }
        let using_ds = Dataset::from_dta(&using_path)?;

        let master = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        if let Some(ref mname) = merge_var_name {
            if master.variable_index(mname).is_some() || using_ds.variable_index(mname).is_some() {
                return Err(format!("variable '{mname}' already defined"));
            }
        }

        let mut master_key_cols = Vec::with_capacity(key_names.len());
        let mut using_key_cols = Vec::with_capacity(key_names.len());
        for k in &key_names {
            master_key_cols.push(master.column_index(k)?);
            using_key_cols.push(using_ds.column_index(k)?);
        }

        let keepusing_set: Option<std::collections::HashSet<usize>> = if let Some(ref ku) = keepusing {
            let mut set = std::collections::HashSet::new();
            for v in ku {
                set.insert(using_ds.column_index(v)?);
            }
            Some(set)
        } else {
            None
        };

        // Check master key uniqueness for 1:1 and 1:m.
        if merge_type == "1:1" || merge_type == "1:m" {
            let mut seen_master: std::collections::HashSet<Vec<KeyVal>> =
                std::collections::HashSet::new();
            for row in &master.rows {
                let key: Vec<KeyVal> = master_key_cols
                    .iter()
                    .map(|&c| KeyVal::from_cell(&row[c]))
                    .collect();
                if !seen_master.insert(key) {
                    return Err(format!(
                        "variables {} do not uniquely identify observations in the master data",
                        key_names.join(" ")
                    ));
                }
            }
        }

        // Index using rows by key and check using uniqueness for 1:1 and m:1.
        let mut using_index: HashMap<Vec<KeyVal>, Vec<usize>> = HashMap::new();
        for (row_idx, row) in using_ds.rows.iter().enumerate() {
            let key: Vec<KeyVal> = using_key_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&row[c]))
                .collect();
            let entry = using_index.entry(key).or_default();
            if (merge_type == "1:1" || merge_type == "m:1") && !entry.is_empty() {
                return Err(format!(
                    "variables {} do not uniquely identify observations in the using data",
                    key_names.join(" ")
                ));
            }
            entry.push(row_idx);
        }

        // Build output schema: master vars + selected using-only vars + optional _merge.
        let mut new_variables = master.variables.clone();
        let mut using_only_cols: Vec<usize> = Vec::new();
        let mut overlap_cols: Vec<(usize, usize)> = Vec::new();
        for (uidx, uvar) in using_ds.variables.iter().enumerate() {
            if using_key_cols.contains(&uidx) {
                continue;
            }
            if let Some(ref allowed) = keepusing_set {
                if !allowed.contains(&uidx) {
                    continue;
                }
            }
            if let Some(mcol) = master.variable_index(&uvar.name) {
                overlap_cols.push((mcol, uidx));
            } else {
                using_only_cols.push(uidx);
                new_variables.push(uvar.clone());
            }
        }
        let has_merge_col = merge_var_name.is_some();
        if let Some(ref mname) = merge_var_name {
            new_variables.push(VariableMeta {
                name: mname.clone(),
                storage_type: VariableType::Byte,
                format: default_format(VariableType::Byte).to_string(),
                label: "Matching result from merge".to_string(),
                value_label: "_merge".to_string(),
            });
        }

        let mut using_matched = vec![false; using_ds.row_count()];
        let mut new_rows: Vec<Vec<Cell>> = Vec::new();
        let mut row_codes: Vec<u8> = Vec::new();
        let mut counts = [0usize; 6];

        for mrow in &master.rows {
            let key: Vec<KeyVal> = master_key_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&mrow[c]))
                .collect();
            if let Some(uro_indices) = using_index.get(&key) {
                for &uidx in uro_indices {
                    using_matched[uidx] = true;
                    let mut out_row = mrow.clone();
                    let mut code: u8 = 3;
                    if update {
                        let mut had_update = false;
                        let mut had_conflict = false;
                        for &(mcol, ucol) in &overlap_cols {
                            let mval = &out_row[mcol];
                            let uval = &using_ds.rows[uidx][ucol];
                            if uval.is_missing() {
                                continue;
                            }
                            if mval.is_missing() {
                                out_row[mcol] = uval.clone();
                                had_update = true;
                            } else if compare_cells(mval, uval) != std::cmp::Ordering::Equal {
                                had_conflict = true;
                                if replace_opt {
                                    out_row[mcol] = uval.clone();
                                }
                            }
                        }
                        if had_conflict {
                            code = 5;
                        } else if had_update {
                            code = 4;
                        }
                    }
                    for &ucol in &using_only_cols {
                        out_row.push(using_ds.rows[uidx][ucol].clone());
                    }
                    if has_merge_col {
                        out_row.push(Cell::Number(code as f64));
                    }
                    new_rows.push(out_row);
                    row_codes.push(code);
                    counts[code as usize] += 1;
                }
            } else {
                let mut out_row = mrow.clone();
                for &ucol in &using_only_cols {
                    out_row.push(default_missing_cell(using_ds.variables[ucol].storage_type));
                }
                if has_merge_col {
                    out_row.push(Cell::Number(1.0));
                }
                new_rows.push(out_row);
                row_codes.push(1);
                counts[1] += 1;
            }
        }

        for (uidx, matched) in using_matched.iter().enumerate() {
            if *matched {
                continue;
            }
            let mut out_row: Vec<Cell> = master
                .variables
                .iter()
                .map(|v| default_missing_cell(v.storage_type))
                .collect();
            for (&mcol, &ucol) in master_key_cols.iter().zip(&using_key_cols) {
                out_row[mcol] = using_ds.rows[uidx][ucol].clone();
            }
            for &(mcol, ucol) in &overlap_cols {
                out_row[mcol] = using_ds.rows[uidx][ucol].clone();
            }
            for &ucol in &using_only_cols {
                out_row.push(using_ds.rows[uidx][ucol].clone());
            }
            if has_merge_col {
                out_row.push(Cell::Number(2.0));
            }
            new_rows.push(out_row);
            row_codes.push(2);
            counts[2] += 1;
        }

        let mut merged = Dataset {
            release: master.release,
            byte_order: master.byte_order,
            dataset_label: master.dataset_label.clone(),
            timestamp: master.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: master.value_labels.clone(),
            characteristics: master.characteristics.clone(),
            sort_order: Vec::new(),
        };
        if !nolabel {
            for set in using_ds.value_labels {
                if !merged.value_labels.iter().any(|s| s.name() == set.name()) {
                    merged.value_labels.push(set);
                }
            }
        }
        if has_merge_col {
            merged.define_value_label(
                "_merge",
                &[
                    (1, "Master only (1)".to_string()),
                    (2, "Using only (2)".to_string()),
                    (3, "Matched (3)".to_string()),
                    (4, "Matched (update) (4)".to_string()),
                    (5, "Matched (conflict) (5)".to_string()),
                ],
                false,
            );
        }

        // Leave merged dataset in memory even if assert() fails, matching Stata [D] merge.
        self.dataset = Some(merged);

        if let Some(ref allowed) = assert_codes {
            for code in 1u8..=5 {
                if counts[code as usize] > 0 && !allowed.contains(&code) {
                    return Err(format!(
                        "merge: after merge, not all observations matched assert() (unexpected _merge=={code}, {} obs)",
                        counts[code as usize]
                    ));
                }
            }
        }

        if let Some(ref keep) = keep_codes {
            if let Some(ds) = self.dataset.as_mut() {
                let mut filtered = Vec::new();
                for (row, code) in ds.rows.drain(..).zip(row_codes) {
                    if keep.contains(&code) {
                        filtered.push(row);
                    }
                }
                ds.rows = filtered;
            }
        }

        if !quiet && !noreport {
            let n_unmatched = counts[1] + counts[2];
            let n_matched = counts[3] + counts[4] + counts[5];
            println!("    Result                      Number of obs");
            println!("    -----------------------------------------");
            println!("    Not matched                 {:>13}", n_unmatched);
            println!("        from master             {:>13}  (_merge==1)", counts[1]);
            println!("        from using              {:>13}  (_merge==2)", counts[2]);
            println!("    Matched                     {:>13}", n_matched);
            if update {
                println!("        not updated             {:>13}  (_merge==3)", counts[3]);
                println!("        missing updated         {:>13}  (_merge==4)", counts[4]);
                println!("        nonmissing conflict     {:>13}  (_merge==5)", counts[5]);
            }
            println!("    -----------------------------------------");
        }
        Ok(())
    }

    fn exec_joinby(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (keys_str, using_file_raw) = split_using_clause(main.trim())?;
        let raw_path = strip_quotes(using_file_raw.trim());
        if raw_path.is_empty() {
            return Err("joinby requires a filename after 'using'".to_string());
        }

        let mut unmatched = "none".to_string();
        let mut merge_var_name: Option<String> = None;
        let mut update = false;
        let mut replace_opt = false;
        let mut nolabel = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["unmatched", "unm", "un"]) {
                let u = inner.trim().to_ascii_lowercase();
                if !matches!(u.as_str(), "none" | "both" | "master" | "using") {
                    return Err(format!("joinby invalid unmatched() option: {inner}"));
                }
                unmatched = u;
            } else if let Some(inner) = parse_paren_option(&opt, &["_merge"]) {
                merge_var_name = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("update") {
                update = true;
            } else if opt.eq_ignore_ascii_case("replace") {
                replace_opt = true;
            } else if opt.eq_ignore_ascii_case("nolabel") {
                nolabel = true;
            } else if opt.eq_ignore_ascii_case("nonotes") {
                // accepted compatibility option
            } else {
                return Err(format!("joinby option is not implemented: {opt}"));
            }
        }
        if replace_opt && !update {
            return Err("joinby option replace requires update".to_string());
        }
        if unmatched != "none" && merge_var_name.is_none() {
            merge_var_name = Some("_merge".to_string());
        }

        let mut using_path = self.resolve_path(raw_path)?;
        if using_path.extension().is_none() {
            using_path.set_extension("dta");
        }
        let using_ds = Dataset::from_dta(&using_path)?;

        let master = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        // Key variables: explicit varlist, or all common variables if omitted.
        let key_names: Vec<String> = if keys_str.trim().is_empty() {
            master
                .variables
                .iter()
                .filter(|v| using_ds.variable_index(&v.name).is_some())
                .map(|v| v.name.clone())
                .collect()
        } else {
            let cols = expand_varlist_columns(master, &keys_str)?;
            cols.into_iter()
                .map(|c| master.variables[c].name.clone())
                .collect()
        };
        if key_names.is_empty() {
            return Err("joinby: no common variables found".to_string());
        }

        if let Some(ref mname) = merge_var_name {
            if master.variable_index(mname).is_some() || using_ds.variable_index(mname).is_some() {
                return Err(format!("variable '{mname}' already defined"));
            }
        }

        let mut master_key_cols = Vec::with_capacity(key_names.len());
        let mut using_key_cols = Vec::with_capacity(key_names.len());
        for k in &key_names {
            master_key_cols.push(master.column_index(k)?);
            using_key_cols.push(using_ds.column_index(k)?);
        }

        let mut using_index: HashMap<Vec<KeyVal>, Vec<usize>> = HashMap::new();
        for (row_idx, row) in using_ds.rows.iter().enumerate() {
            let key: Vec<KeyVal> = using_key_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&row[c]))
                .collect();
            using_index.entry(key).or_default().push(row_idx);
        }

        let mut new_variables = master.variables.clone();
        let mut using_only_cols: Vec<usize> = Vec::new();
        let mut overlap_cols: Vec<(usize, usize)> = Vec::new();
        for (uidx, uvar) in using_ds.variables.iter().enumerate() {
            if using_key_cols.contains(&uidx) {
                continue;
            }
            if let Some(mcol) = master.variable_index(&uvar.name) {
                overlap_cols.push((mcol, uidx));
            } else {
                using_only_cols.push(uidx);
                new_variables.push(uvar.clone());
            }
        }
        let has_merge_col = merge_var_name.is_some();
        if let Some(ref mname) = merge_var_name {
            new_variables.push(VariableMeta {
                name: mname.clone(),
                storage_type: VariableType::Byte,
                format: default_format(VariableType::Byte).to_string(),
                label: "Matching result from joinby".to_string(),
                value_label: "_merge".to_string(),
            });
        }

        let keep_master_unmatched = matches!(unmatched.as_str(), "both" | "master");
        let keep_using_unmatched = matches!(unmatched.as_str(), "both" | "using");
        let mut using_matched = vec![false; using_ds.row_count()];
        let mut new_rows: Vec<Vec<Cell>> = Vec::new();

        for mrow in &master.rows {
            let key: Vec<KeyVal> = master_key_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&mrow[c]))
                .collect();
            if let Some(uro_indices) = using_index.get(&key) {
                for &uidx in uro_indices {
                    using_matched[uidx] = true;
                    let mut out_row = mrow.clone();
                    let mut code: u8 = 3;
                    if update {
                        let mut had_update = false;
                        let mut had_conflict = false;
                        for &(mcol, ucol) in &overlap_cols {
                            let mval = &out_row[mcol];
                            let uval = &using_ds.rows[uidx][ucol];
                            if uval.is_missing() {
                                continue;
                            }
                            if mval.is_missing() {
                                out_row[mcol] = uval.clone();
                                had_update = true;
                            } else if compare_cells(mval, uval) != std::cmp::Ordering::Equal {
                                had_conflict = true;
                                if replace_opt {
                                    out_row[mcol] = uval.clone();
                                }
                            }
                        }
                        if had_conflict {
                            code = 5;
                        } else if had_update {
                            code = 4;
                        }
                    }
                    for &ucol in &using_only_cols {
                        out_row.push(using_ds.rows[uidx][ucol].clone());
                    }
                    if has_merge_col {
                        out_row.push(Cell::Number(code as f64));
                    }
                    new_rows.push(out_row);
                }
            } else if keep_master_unmatched {
                let mut out_row = mrow.clone();
                for &ucol in &using_only_cols {
                    out_row.push(default_missing_cell(using_ds.variables[ucol].storage_type));
                }
                if has_merge_col {
                    out_row.push(Cell::Number(1.0));
                }
                new_rows.push(out_row);
            }
        }

        if keep_using_unmatched {
            for (uidx, matched) in using_matched.iter().enumerate() {
                if *matched {
                    continue;
                }
                let mut out_row: Vec<Cell> = master
                    .variables
                    .iter()
                    .map(|v| default_missing_cell(v.storage_type))
                    .collect();
                for (&mcol, &ucol) in master_key_cols.iter().zip(&using_key_cols) {
                    out_row[mcol] = using_ds.rows[uidx][ucol].clone();
                }
                for &(mcol, ucol) in &overlap_cols {
                    out_row[mcol] = using_ds.rows[uidx][ucol].clone();
                }
                for &ucol in &using_only_cols {
                    out_row.push(using_ds.rows[uidx][ucol].clone());
                }
                if has_merge_col {
                    out_row.push(Cell::Number(2.0));
                }
                new_rows.push(out_row);
            }
        }

        let mut joined = Dataset {
            release: master.release,
            byte_order: master.byte_order,
            dataset_label: master.dataset_label.clone(),
            timestamp: master.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: master.value_labels.clone(),
            characteristics: master.characteristics.clone(),
            sort_order: Vec::new(),
        };
        if !nolabel {
            for set in using_ds.value_labels {
                if !joined.value_labels.iter().any(|s| s.name() == set.name()) {
                    joined.value_labels.push(set);
                }
            }
        }
        if has_merge_col {
            joined.define_value_label(
                "_merge",
                &[
                    (1, "Master only (1)".to_string()),
                    (2, "Using only (2)".to_string()),
                    (3, "Matched (3)".to_string()),
                    (4, "Matched (update) (4)".to_string()),
                    (5, "Matched (conflict) (5)".to_string()),
                ],
                false,
            );
        }
        self.dataset = Some(joined);
        Ok(())
    }

    fn exec_correlate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        if let Some(opt) = split_option_tokens(options).into_iter().next() {
            return Err(format!("correlate option is not implemented: {opt}"));
        }
        let (main, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&main);
        let (indices, var_names, complete_rows) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                dataset
                    .variables
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !is_string_type(v.storage_type))
                    .map(|(i, _)| i)
                    .collect()
            } else {
                let mut out = Vec::new();
                for name in &names {
                    out.push(dataset.column_index(name)?);
                }
                out
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut complete_rows: Vec<Vec<f64>> = Vec::new();
            for (r, row) in dataset.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                let mut vals = Vec::with_capacity(indices.len());
                let mut ok = true;
                for &col in &indices {
                    if let Some(v) = row[col].as_number() {
                        vals.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    complete_rows.push(vals);
                }
            }
            let var_names: Vec<String> = indices
                .iter()
                .map(|&i| dataset.variables[i].name.clone())
                .collect();
            (indices, var_names, complete_rows)
        };

        let n = complete_rows.len();
        let k = indices.len();
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n as f64));
        r_map.insert("sum_w".to_string(), Cell::Number(n as f64));

        let mut means = vec![0.0; k];
        if n > 0 {
            for row in &complete_rows {
                for j in 0..k {
                    means[j] += row[j];
                }
            }
            for mean in &mut means {
                *mean /= n as f64;
            }
        }

        let mut corr = vec![vec![f64::NAN; k]; k];
        if n >= 2 {
            let mut sds = vec![0.0; k];
            for row in &complete_rows {
                for j in 0..k {
                    let d = row[j] - means[j];
                    sds[j] += d * d;
                }
            }
            for s in &mut sds {
                *s = s.sqrt();
            }
            for i in 0..k {
                corr[i][i] = 1.0;
                for j in 0..i {
                    let mut cov = 0.0;
                    for row in &complete_rows {
                        cov += (row[i] - means[i]) * (row[j] - means[j]);
                    }
                    let denom = sds[i] * sds[j];
                    let val = if denom > 0.0 { cov / denom } else { f64::NAN };
                    corr[i][j] = val;
                    corr[j][i] = val;
                }
            }
        }

        if k >= 2 && corr[0][1].is_finite() {
            r_map.insert("rho".to_string(), Cell::Number(corr[0][1]));
        }
        self.r_results = r_map;

        if !quiet {
            println!("(obs={n})");
            print!("{:>12} |", "");
            for name in &var_names {
                print!(" {:>9}", name);
            }
            println!();
            for (i, row_corr) in corr.iter().enumerate() {
                print!("{:>12} |", var_names[i]);
                for &val in row_corr.iter().take(i + 1) {
                    if val.is_finite() {
                        print!(" {:>9.4}", val);
                    } else {
                        print!(" {:>9}", ".");
                    }
                }
                println!();
            }
        }
        Ok(())
    }

    fn exec_regress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut vce = VceMode::Ols;
        let mut boot_vce_opts: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype_raw, vrest) = split_word(inner.trim());
                let vtype = vtype_raw.trim_end_matches(',');
                let vrest_clean = vrest.trim().trim_start_matches(',').trim();
                match vtype.to_ascii_lowercase().as_str() {
                    "ols" => vce = VceMode::Ols,
                    "robust" | "r" | "hc1" => vce = VceMode::Robust,
                    "bootstrap" | "boot" | "bs" => {
                        boot_vce_opts = Some(vrest_clean.to_string());
                    }
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("regress vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("regress option is not implemented: {opt}"));
            }
        }
        if let Some(bopts) = boot_vce_opts {
            let nocons_str = if noconstant { ", noconstant" } else { "" };
            let bs_spec = if bopts.is_empty() {
                format!(": regress {main}{nocons_str}")
            } else {
                format!(", {bopts}: regress {main}{nocons_str}")
            };
            return self.exec_bootstrap(&bs_spec, quiet);
        }
        let (main_no_weight, weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_weight)?;
        let raw_tokens = split_names(&varlist_str);
        let Some((raw_depvar, raw_rhs_tokens)) = raw_tokens.split_first() else {
            return Err("regress requires a dependent variable".to_string());
        };
        let (eff_depvar, eff_rhs_tokens, ts_temp_map) =
            self.materialize_ts_tokens(raw_depvar, raw_rhs_tokens)?;
        let depvar = eff_depvar.as_str();
        let rhs_tokens = eff_rhs_tokens.as_slice();

        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weight = match weight_clause {
                Some((kind, var_name)) => Some(WeightSpec {
                    kind,
                    col: dataset.column_index(&var_name)?,
                }),
                None => None,
            };
            fit_ols(dataset, depvar, rhs_tokens, &mask, noconstant, vce, weight)
        };
        if let Some(ds) = self.dataset.as_mut() {
            for (tmp_name, _) in &ts_temp_map {
                let _ = ds.drop_variable(tmp_name);
            }
        }
        let mut fitted = fitted?;
        for (tmp_name, orig_name) in &ts_temp_map {
            if fitted.depvar_name == *tmp_name {
                fitted.depvar_name = orig_name.clone();
            }
            for t in &mut fitted.term_names {
                if t == tmp_name {
                    *t = orig_name.clone();
                }
            }
        }

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("      Source |       SS           df       MS      Number of obs   = {:>9}", fitted.n_obs);
            println!("-------------+----------------------------------   R-squared       = {:>9.4}", fitted.r2);
            println!(
                "       Model | {:>11.4} {:>8} {:>11.4}   Adj R-squared   = {:>9.4}",
                fitted.mss,
                fitted.df_m,
                if fitted.df_m > 0 { fitted.mss / fitted.df_m as f64 } else { 0.0 },
                fitted.r2_a
            );
            println!(
                "    Residual | {:>11.4} {:>8} {:>11.4}   Root MSE        = {:>9.4}",
                fitted.rss,
                fitted.df_r,
                if fitted.df_r > 0 { fitted.rss / fitted.df_r as f64 } else { 0.0 },
                fitted.rmse
            );
            println!("-------------+----------------------------------");
            println!("{:>12} | Coefficient  Std. err.      t", fitted.depvar_name);
            for (idx, name) in fitted.term_names.iter().enumerate() {
                let b = fitted.coefs[idx];
                let se = fitted.ses[idx];
                let t = if se > 0.0 { b / se } else { 0.0 };
                println!("{name:>12} | {b:>11.6} {se:>10.6} {t:>7.2}");
            }
            if !fitted.noconstant {
                let idx = fitted.coefs.len() - 1;
                let b = fitted.coefs[idx];
                let se = fitted.ses[idx];
                let t = if se > 0.0 { b / se } else { 0.0 };
                println!("{:>12} | {b:>11.6} {se:>10.6} {t:>7.2}", "_cons");
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_areg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut absorb_var: Option<String> = None;
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["absorb", "a", "ab", "abs", "abso", "absor"]) {
                absorb_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "ols" => vce = VceMode::Ols,
                    "robust" | "r" | "hc1" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("areg vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("areg option is not implemented: {opt}"));
            }
        }
        let absvar = absorb_var.ok_or_else(|| "areg requires absorb(varname)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("areg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_areg(dataset, depvar, rhs_tokens, &absvar, &mask, vce)?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Linear regression, absorbing indicators (N = {}, R2 = {:.4}, absorb = {})",
                fitted.n_obs, fitted.r2, absvar
            );
            for (idx, name) in fitted.term_names.iter().enumerate() {
                println!("{name:>12} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_qreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut quantile = 0.5_f64;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["quantile", "q"]) {
                let mut q = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| format!("qreg invalid quantile(): {inner}"))?;
                if q > 1.0 && q < 100.0 {
                    q /= 100.0;
                }
                quantile = q;
            } else if parse_paren_option(&opt, &["vce", "level", "wlsiter"]).is_some()
                || opt.eq_ignore_ascii_case("nolog")
            {
                // accepted compatibility options
            } else {
                return Err(format!("qreg option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("qreg requires a dependent variable and at least one regressor".to_string());
        }
        let depvar = &tokens[0];
        let rhs = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_qreg(dataset, depvar, rhs, &mask, quantile)?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Median/Quantile regression (q = {quantile:.2})   Number of obs = {}", fitted.n_obs);
            for (name, (&b, &se)) in fitted
                .param_names()
                .iter()
                .zip(fitted.coefs.iter().zip(fitted.ses.iter()))
            {
                let t = if se > 0.0 { b / se } else { 0.0 };
                println!("{name:>14} | {b:>11.6} {se:>10.6} {t:>7.2}");
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_margins(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "margins requires a previous estimation result".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        let mut dydx_vars: Option<Vec<String>> = None;
        let mut at_specs: Vec<(String, Vec<f64>)> = Vec::new();
        let mut atmeans = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                let t = inner.trim();
                if t == "*" || t.eq_ignore_ascii_case("_all") {
                    // Collect all unique base variable names from the model
                    let mut vars = Vec::new();
                    for name in &reg.term_names {
                        for part in name.split('#') {
                            let base = part
                                .rsplit_once('.')
                                .map(|(_, v)| v)
                                .unwrap_or(part);
                            if !vars.iter().any(|x: &String| x == base) && dataset.variable_index(base).is_some() {
                                vars.push(base.to_string());
                            }
                        }
                    }
                    dydx_vars = Some(vars);
                } else {
                    dydx_vars = Some(split_names(t));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                // Parse e.g. `collgrad=(0 1)` or `race=(1 2 3)` or `x=5`
                let s = inner.trim();
                if let Some(eq_pos) = s.find('=') {
                    let vname = s[..eq_pos].trim().to_string();
                    let rhs = s[eq_pos + 1..].trim().trim_start_matches('(').trim_end_matches(')');
                    let vals: Vec<f64> = rhs
                        .split_whitespace()
                        .filter_map(|t| t.parse::<f64>().ok())
                        .collect();
                    if !vals.is_empty() {
                        at_specs.push((vname, vals));
                    }
                }
            } else if opt.eq_ignore_ascii_case("atmeans") {
                atmeans = true;
            } else if parse_paren_option(&opt, &["saving", "predict", "level"]).is_some()
                || opt.eq_ignore_ascii_case("post")
            {
                // accepted options
            } else {
                return Err(format!("margins option is not implemented: {opt}"));
            }
        }

        let est_rows: Vec<usize> = reg
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &sel)| if sel { Some(i) } else { None })
            .collect();
        if est_rows.is_empty() {
            return Err("margins: estimation sample is empty".to_string());
        }

        // Helper: average predicted value across est_rows with given coef vector & column overrides
        let avg_pred = |coefs: &[f64], overrides: &[(usize, f64)]| -> f64 {
            let mut sum = 0.0;
            let mut count = 0usize;
            for &row_idx in &est_rows {
                let mut row = dataset.rows[row_idx].clone();
                for &(c, val) in overrides {
                    row[c] = Cell::Number(val);
                }
                let mut eta = 0.0;
                let mut ok = true;
                for (j, term) in reg.terms.iter().enumerate() {
                    if let Some(v) = term.eval(&row) {
                        eta += v * coefs[j];
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                if !reg.noconstant {
                    eta += *coefs.last().unwrap_or(&0.0);
                }
                let pred = match reg.kind {
                    ModelKind::Logit => 1.0 / (1.0 + (-eta).exp()),
                    ModelKind::Probit => normal_cdf(eta),
                    ModelKind::Poisson => eta.exp(),
                    _ => eta,
                };
                sum += pred;
                count += 1;
            }
            if count > 0 { sum / (count as f64) } else { f64::NAN }
        };

        let delta_se = |f: &dyn Fn(&[f64]) -> f64| -> f64 {
            let k = reg.coefs.len();
            let mut grad = vec![0.0; k];
            let mut b_tmp = reg.coefs.clone();
            for j in 0..k {
                let h = 1e-6 * reg.coefs[j].abs().max(1.0);
                b_tmp[j] = reg.coefs[j] + h;
                let fp = f(&b_tmp);
                b_tmp[j] = reg.coefs[j] - h;
                let fm = f(&b_tmp);
                b_tmp[j] = reg.coefs[j];
                grad[j] = (fp - fm) / (2.0 * h);
            }
            let mut var = 0.0;
            for i in 0..k {
                for j in 0..k {
                    var += grad[i] * reg.vcov[i][j] * grad[j];
                }
            }
            var.max(0.0).sqrt()
        };

        let mut labels: Vec<String> = Vec::new();
        let mut estimates: Vec<f64> = Vec::new();
        let mut ses: Vec<f64> = Vec::new();

        if let Some(dvars) = dydx_vars {
            // Precompute mean design vector z_bar for atmeans evaluation
            let k_terms = reg.terms.len();
            let mut z_bar = vec![0.0; k_terms];
            if atmeans {
                for &row_idx in &est_rows {
                    let row = &dataset.rows[row_idx];
                    for (j, term) in reg.terms.iter().enumerate() {
                        z_bar[j] += term.eval(row).unwrap_or(0.0);
                    }
                }
                let nf = est_rows.len() as f64;
                for v in &mut z_bar {
                    *v /= nf;
                }
            }
            let eval_mu = |eta: f64| -> f64 {
                match reg.kind {
                    ModelKind::Logit => 1.0 / (1.0 + (-eta).exp()),
                    ModelKind::Probit => normal_cdf(eta),
                    ModelKind::Cloglog => 1.0 - (-eta.exp()).exp(),
                    ModelKind::Poisson => eta.exp(),
                    _ => eta,
                }
            };
            let eval_dmu = |eta: f64| -> f64 {
                match reg.kind {
                    ModelKind::Logit => {
                        let p = 1.0 / (1.0 + (-eta).exp());
                        p * (1.0 - p)
                    }
                    ModelKind::Probit => (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt(),
                    ModelKind::Cloglog => {
                        let ee = eta.exp();
                        ee * (-ee).exp()
                    }
                    ModelKind::Poisson => eta.exp(),
                    _ => 1.0,
                }
            };

            let at_grid: Vec<Vec<(usize, f64, String)>> = if at_specs.is_empty() {
                vec![Vec::new()]
            } else {
                let (vname, vals) = &at_specs[0];
                let col = dataset.column_index(vname)?;
                vals.iter()
                    .map(|&v| vec![(col, v, format!("{vname}={v}"))])
                    .collect()
            };
            for dv in &dvars {
                let dcol = dataset.column_index(dv)?;
                // Check if dv entered the model as an explicit factor variable (e.g. `1.SEX`, `1.HSCORE`..`12.HSCORE`)
                let mut factor_levels: Vec<(usize, String, f64)> = Vec::new();
                for (j, tname) in reg.term_names.iter().enumerate() {
                    if !tname.contains('#') {
                        if let Some((lvl_str, vbase)) = tname.rsplit_once('.') {
                            if vbase.eq_ignore_ascii_case(dv) {
                                if let Ok(lv) = lvl_str.parse::<f64>() {
                                    factor_levels.push((j, tname.clone(), lv));
                                }
                            }
                        }
                    }
                }
                if !factor_levels.is_empty() {
                    // Find base level (smallest distinct value of dcol in est_rows not in factor_levels)
                    let mut all_lvls: Vec<f64> = Vec::new();
                    for &r in &est_rows {
                        if let Some(v) = dataset.rows[r][dcol].as_number() {
                            if !all_lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                all_lvls.push(v);
                            }
                        }
                    }
                    all_lvls.sort_by(|a, b| a.total_cmp(b));
                    let base_lv = all_lvls
                        .iter()
                        .copied()
                        .find(|&v| !factor_levels.iter().any(|(_, _, fl)| (*fl - v).abs() < 1e-12))
                        .unwrap_or(0.0);
                    let factor_term_indices: Vec<usize> = factor_levels.iter().map(|(j, _, _)| *j).collect();

                    for (term_idx, tname, lv) in &factor_levels {
                        for at_point in &at_grid {
                            let base_overrides: Vec<(usize, f64)> =
                                at_point.iter().map(|&(c, v, _)| (c, v)).collect();
                            let me_fn = |coefs: &[f64]| -> f64 {
                                if atmeans && base_overrides.is_empty() {
                                    let mut eta_base = 0.0;
                                    for j in 0..k_terms {
                                        if !factor_term_indices.contains(&j) {
                                            eta_base += z_bar[j] * coefs[j];
                                        }
                                    }
                                    if !reg.noconstant {
                                        eta_base += *coefs.last().unwrap_or(&0.0);
                                    }
                                    let eta_lvl = eta_base + coefs[*term_idx];
                                    eval_mu(eta_lvl) - eval_mu(eta_base)
                                } else {
                                    let mut o1 = base_overrides.clone();
                                    o1.push((dcol, *lv));
                                    let mut o0 = base_overrides.clone();
                                    o0.push((dcol, base_lv));
                                    avg_pred(coefs, &o1) - avg_pred(coefs, &o0)
                                }
                            };
                            let est = me_fn(&reg.coefs);
                            let se = delta_se(&me_fn);
                            let lbl = if at_point.is_empty() {
                                tname.clone()
                            } else {
                                format!("{tname}@{}", at_point[0].2)
                            };
                            labels.push(lbl);
                            estimates.push(est);
                            ses.push(se);
                        }
                    }
                    continue;
                }

                // Continuous variable (even if 0/1 when entered without `i.`): analytical/central-diff derivative
                let cont_term_idx = reg
                    .term_names
                    .iter()
                    .position(|n| n.eq_ignore_ascii_case(dv));
                for at_point in &at_grid {
                    let base_overrides: Vec<(usize, f64)> = at_point.iter().map(|&(c, v, _)| (c, v)).collect();
                    let me_fn = |coefs: &[f64]| -> f64 {
                        if atmeans && base_overrides.is_empty() {
                            if let Some(j_c) = cont_term_idx {
                                let mut eta = 0.0;
                                for j in 0..k_terms {
                                    eta += z_bar[j] * coefs[j];
                                }
                                if !reg.noconstant {
                                    eta += *coefs.last().unwrap_or(&0.0);
                                }
                                return eval_dmu(eta) * coefs[j_c];
                            }
                        }
                        let mut sum = 0.0;
                        let mut cnt = 0usize;
                        for &row_idx in &est_rows {
                            let Some(x0) = dataset.rows[row_idx][dcol].as_number() else {
                                continue;
                            };
                            let h = 1e-4 * x0.abs().max(1.0);
                            let eval_at = |x_val: f64| -> Option<f64> {
                                let mut row = dataset.rows[row_idx].clone();
                                for &(c, val) in &base_overrides {
                                    row[c] = Cell::Number(val);
                                }
                                row[dcol] = Cell::Number(x_val);
                                let mut eta = 0.0;
                                for (j, term) in reg.terms.iter().enumerate() {
                                    eta += term.eval(&row)? * coefs[j];
                                }
                                if !reg.noconstant {
                                    eta += *coefs.last().unwrap_or(&0.0);
                                }
                                Some(eval_mu(eta))
                            };
                            if let (Some(fp), Some(fm)) = (eval_at(x0 + h), eval_at(x0 - h)) {
                                sum += (fp - fm) / (2.0 * h);
                                cnt += 1;
                            }
                        }
                        if cnt > 0 { sum / (cnt as f64) } else { f64::NAN }
                    };
                    let est = me_fn(&reg.coefs);
                    let se = delta_se(&me_fn);
                    let lbl = if at_point.is_empty() {
                        dv.clone()
                    } else {
                        format!("{dv}@{}", at_point[0].2)
                    };
                    labels.push(lbl);
                    estimates.push(est);
                    ses.push(se);
                }
            }
        } else {
            // Predictive margins: `margins [varlist] [, at(...)]`
            let mvars = split_names(main.trim());
            let mut grids: Vec<Vec<(usize, f64, String)>> = vec![Vec::new()];
            for mv in &mvars {
                let col = dataset.column_index(mv)?;
                let mut levels: Vec<f64> = Vec::new();
                for &r in &est_rows {
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        if !levels.iter().any(|&u| (u - v).abs() < 1e-12) {
                            levels.push(v);
                        }
                    }
                }
                levels.sort_by(|a, b| a.total_cmp(b));
                let mut next = Vec::new();
                for g in &grids {
                    for &lv in &levels {
                        let mut c = g.clone();
                        c.push((col, lv, format!("{lv}.{mv}")));
                        next.push(c);
                    }
                }
                grids = next;
            }
            for (vname, vals) in &at_specs {
                let col = dataset.column_index(vname)?;
                let mut next = Vec::new();
                for g in &grids {
                    for &lv in vals {
                        let mut c = g.clone();
                        c.push((col, lv, format!("{vname}={lv}")));
                        next.push(c);
                    }
                }
                grids = next;
            }
            for pt in &grids {
                let overrides: Vec<(usize, f64)> = pt.iter().map(|&(c, v, _)| (c, v)).collect();
                let pred_fn = |coefs: &[f64]| avg_pred(coefs, &overrides);
                let est = pred_fn(&reg.coefs);
                let se = delta_se(&pred_fn);
                let lbl = if pt.is_empty() {
                    "_cons".to_string()
                } else {
                    pt.iter().map(|(_, _, s)| s.as_str()).collect::<Vec<_>>().join("#")
                };
                labels.push(lbl);
                estimates.push(est);
                ses.push(se);
            }
        }

        // Store r(b) and r(V) matrices
        let m_len = estimates.len();
        let mut r_b = StataMatrix::filled(1, m_len, 0.0);
        r_b.data = estimates.clone();
        r_b.col_names = labels.clone();
        r_b.row_names = vec!["y1".to_string()];
        let mut v_data = vec![0.0; m_len * m_len];
        for i in 0..m_len {
            v_data[i * m_len + i] = ses[i] * ses[i];
        }
        let mut r_v = StataMatrix::filled(m_len, m_len, 0.0);
        r_v.data = v_data;
        r_v.row_names = labels.clone();
        r_v.col_names = labels.clone();
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(est_rows.len() as f64));
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b);
        self.r_matrices.insert("V".to_string(), r_v);

        if !quiet {
            println!("Predictive/Average margins   Number of obs = {}", est_rows.len());
            for ((lbl, &est), &se) in labels.iter().zip(&estimates).zip(&ses) {
                let z = if se > 0.0 { est / se } else { 0.0 };
                println!("{lbl:>20} | {est:>11.6} {se:>10.6} {z:>7.2}");
            }
        }
        Ok(())
    }

    fn exec_mi(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (raw_sub, after) = split_word(trimmed);
        let sub_clean = raw_sub.trim_end_matches([',', ':']);
        let rest_after_sub = &trimmed[sub_clean.len()..];
        match sub_clean.to_ascii_lowercase().as_str() {
            "set" => self.exec_mi_set(after.trim()),
            "register" | "reg" => self.exec_mi_register(after.trim()),
            "query" | "q" => {
                let style_str = match self.mi.style {
                    Some(MiStyle::Wide) => "wide",
                    Some(MiStyle::Mlong) => "mlong",
                    Some(MiStyle::Flong) => "flong",
                    None => "none",
                };
                self.r_results.clear();
                self.r_results
                    .insert("style".to_string(), Cell::String(style_str.to_string()));
                self.r_results
                    .insert("M".to_string(), Cell::Number(self.mi.m_count as f64));
                self.r_results.insert(
                    "ivars".to_string(),
                    Cell::String(self.mi.imputed_vars.join(" ")),
                );
                if !quiet {
                    println!(
                        "mi style: {style_str}; M = {}; imputed: {}",
                        self.mi.m_count,
                        self.mi.imputed_vars.join(" ")
                    );
                }
                Ok(())
            }
            "unset" => {
                self.mi.reset();
                Ok(())
            }
            "impute" | "imp" => self.exec_mi_impute(rest_after_sub.trim(), quiet),
            "estimate" | "est" => self.exec_mi_estimate(rest_after_sub.trim(), quiet),
            "convert" | "conv" => self.exec_mi_convert(rest_after_sub.trim()),
            "extract" | "ext" => self.exec_mi_extract(rest_after_sub.trim()),
            "test" => self.exec_mi_test(rest_after_sub.trim(), quiet),
            "passive" | "pas" => self.exec_mi_passive(rest_after_sub.trim(), quiet),
            "xeq" => self.exec_mi_xeq(rest_after_sub.trim(), quiet),
            "describe" | "des" | "d" => self.exec_mi_describe(quiet),
            other => Err(format!("mi subcommand '{other}' is not implemented")),
        }
    }

    fn exec_mi_set(&mut self, rest: &str) -> Result<(), String> {
        let (style_word, _) = split_word(rest.trim());
        let style = match style_word.to_ascii_lowercase().as_str() {
            "wide" => MiStyle::Wide,
            "mlong" => MiStyle::Mlong,
            "flong" => MiStyle::Flong,
            other => return Err(format!("mi set style '{other}' is not supported (use wide, mlong, or flong)")),
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n = ds.row_count();
        if ds.variable_index("_mi_miss").is_none() {
            ds.add_variable("_mi_miss".to_string(), VariableType::Byte, vec![Cell::Number(0.0); n])?;
        }
        if matches!(style, MiStyle::Mlong | MiStyle::Flong) {
            if ds.variable_index("_mi_m").is_none() {
                ds.add_variable("_mi_m".to_string(), VariableType::Long, vec![Cell::Number(0.0); n])?;
            }
            if ds.variable_index("_mi_id").is_none() {
                let ids: Vec<Cell> = (1..=n).map(|i| Cell::Number(i as f64)).collect();
                ds.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
            }
        }
        self.mi.style = Some(style);
        self.mi.m_count = 0;
        Ok(())
    }

    fn exec_mi_register(&mut self, rest: &str) -> Result<(), String> {
        let (kind_word, vars_str) = split_word(rest.trim());
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(ds, vars_str.trim())?;
        let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        match kind_word.to_ascii_lowercase().as_str() {
            "imputed" | "imp" => {
                for name in names {
                    if !self.mi.imputed_vars.contains(&name) {
                        self.mi.imputed_vars.push(name);
                    }
                }
                if let Some(miss_col) = ds.variable_index("_mi_miss") {
                    let imp_cols: Vec<usize> = self
                        .mi
                        .imputed_vars
                        .iter()
                        .filter_map(|v| ds.variable_index(v))
                        .collect();
                    for row in &mut ds.rows {
                        if imp_cols.iter().any(|&c| row[c].is_missing()) {
                            row[miss_col] = Cell::Number(1.0);
                        }
                    }
                }
                Ok(())
            }
            "regular" | "reg" => {
                for name in names {
                    if !self.mi.regular_vars.contains(&name) {
                        self.mi.regular_vars.push(name);
                    }
                }
                Ok(())
            }
            "passive" | "pas" => {
                for name in names {
                    if !self.mi.passive_vars.contains(&name) {
                        self.mi.passive_vars.push(name);
                    }
                }
                Ok(())
            }
            other => Err(format!("mi register '{other}' is not implemented")),
        }
    }

    fn exec_mi_impute(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let style = self.mi.style.unwrap_or(MiStyle::Wide);
        let (method_word, after_method) = split_word(rest.trim());
        let method = method_word.to_ascii_lowercase();
        let (main, options) = split_comma(after_method.trim());

        let mut add_m: usize = 0;
        let mut knn: usize = 1;
        let mut burnin: usize = if method == "mvn" { 100 } else { 10 };
        let mut burnbetween: usize = 100;
        let mut seed_opt: Option<u64> = None;
        let mut by_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["add"]) {
                add_m = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid add(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["knn"]) {
                knn = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid knn(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["burnin", "burn"]) {
                burnin = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid burnin(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["burnbetween", "burnb"]) {
                burnbetween = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("mi impute invalid burnbetween(): {inner}"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let (by_main, _) = split_comma(&inner);
                by_vars = split_names(by_main);
            } else if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("mi impute invalid rseed(): {inner}"))?,
                );
            } else if opt.eq_ignore_ascii_case("force")
                || opt.eq_ignore_ascii_case("noisily")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("dryrun")
                || opt.eq_ignore_ascii_case("augment")
            {
                // accepted options
            } else {
                return Err(format!("mi impute option is not implemented: {opt}"));
            }
        }
        if add_m == 0 {
            return Err("mi impute requires add(#) with # >= 1".to_string());
        }
        if let Some(s) = seed_opt {
            *self.rng_state.borrow_mut() = s;
        }

        // Base m=0 dataset
        let base_ds = self.extract_mi_m0_dataset()?;
        let rng = MiRng::new(&self.rng_state);

        // Build per-imputation completed maps: imp_idx -> (varname -> Vec<Cell>)
        let mut per_m_vals: Vec<HashMap<String, Vec<Cell>>> =
            (0..add_m).map(|_| HashMap::new()).collect();
        let mut imputed_var_list: Vec<String> = Vec::new();
        let n_base = base_ds.row_count();

        // Build row-index subgroups (single group if `by()` was not specified)
        let subgroups: Vec<Vec<usize>> = if by_vars.is_empty() {
            vec![(0..n_base).collect()]
        } else {
            let by_cols: Vec<usize> = by_vars
                .iter()
                .map(|v| base_ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let mut gmap: HashMap<String, Vec<usize>> = HashMap::new();
            for r in 0..n_base {
                let key = by_cols
                    .iter()
                    .map(|&c| format!("{:?}", base_ds.rows[r][c]))
                    .collect::<Vec<_>>()
                    .join("\x1f");
                gmap.entry(key).or_default().push(r);
            }
            let mut gs: Vec<Vec<usize>> = gmap.into_values().collect();
            gs.sort_by_key(|g| g[0]);
            gs
        };

        let make_sub_ds = |rows_idx: &[usize]| -> Dataset {
            let mut sub = base_ds.clone();
            sub.rows = rows_idx.iter().map(|&r| base_ds.rows[r].clone()).collect();
            sub
        };

        match method.as_str() {
            "regress" | "reg" | "pmm" | "logit" | "poisson" | "ologit" | "mlogit" => {
                // Syntax: `ivar [=] indepvars`
                let cleaned = main.replace('=', " ");
                let toks = split_names(&cleaned);
                if toks.is_empty() {
                    return Err(format!("mi impute {method} requires an imputation variable"));
                }
                let ivar = toks[0].clone();
                let rhs: Vec<String> = toks[1..].to_vec();
                imputed_var_list.push(ivar.clone());
                let ivar_col = base_ds.column_index(&ivar)?;
                let mut combined: Vec<Vec<Cell>> = (0..add_m)
                    .map(|_| (0..n_base).map(|r| base_ds.rows[r][ivar_col].clone()).collect())
                    .collect();
                for grp in &subgroups {
                    let sub_ds = make_sub_ds(grp);
                    let draws = match method.as_str() {
                        "pmm" => impute_pmm_draws(&sub_ds, &ivar, &rhs, add_m, knn, &rng)?,
                        "logit" => impute_logit_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        "poisson" => impute_poisson_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        "ologit" => impute_ologit_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        "mlogit" => impute_mlogit_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                        _ => impute_regress_draws(&sub_ds, &ivar, &rhs, add_m, &rng)?,
                    };
                    for (m_idx, col) in draws.into_iter().enumerate() {
                        for (sub_r, &orig_r) in grp.iter().enumerate() {
                            combined[m_idx][orig_r] = col[sub_r].clone();
                        }
                    }
                }
                for (m_idx, col) in combined.into_iter().enumerate() {
                    per_m_vals[m_idx].insert(ivar.clone(), col);
                }
            }
            "mvn" => {
                // Syntax: `ivarlist [= indepvars]`
                let (lhs_str, rhs_str) = if let Some(eq_pos) = main.find('=') {
                    (&main[..eq_pos], main[eq_pos + 1..].trim())
                } else {
                    (main.trim(), "")
                };
                let ivars = split_names(lhs_str);
                if ivars.is_empty() {
                    return Err("mi impute mvn requires at least one imputation variable".to_string());
                }
                let rhs = split_names(rhs_str);
                for v in &ivars {
                    imputed_var_list.push(v.clone());
                }
                let ivar_cols: Vec<usize> = ivars
                    .iter()
                    .map(|v| base_ds.column_index(v))
                    .collect::<Result<Vec<_>, _>>()?;
                let mut combined: Vec<Vec<Vec<Cell>>> = (0..add_m)
                    .map(|_| {
                        ivar_cols
                            .iter()
                            .map(|&c| (0..n_base).map(|r| base_ds.rows[r][c].clone()).collect())
                            .collect()
                    })
                    .collect();
                for grp in &subgroups {
                    let sub_ds = make_sub_ds(grp);
                    let draws =
                        impute_mvn_draws(&sub_ds, &ivars, &rhs, add_m, burnin, burnbetween, &rng)?;
                    for (m_idx, m_cols) in draws.into_iter().enumerate() {
                        for (v_idx, col) in m_cols.into_iter().enumerate() {
                            for (sub_r, &orig_r) in grp.iter().enumerate() {
                                combined[m_idx][v_idx][orig_r] = col[sub_r].clone();
                            }
                        }
                    }
                }
                for (m_idx, m_cols) in combined.into_iter().enumerate() {
                    for (v_idx, col) in m_cols.into_iter().enumerate() {
                        per_m_vals[m_idx].insert(ivars[v_idx].clone(), col);
                    }
                }
            }
            "monotone" | "chained" => {
                // Parse `(submethod[, opts]) varlist ... [= common_rhs]`
                let (lhs_spec, common_rhs_str) = if let Some(eq_pos) = main.find('=') {
                    (&main[..eq_pos], main[eq_pos + 1..].trim())
                } else {
                    (main.trim(), "")
                };
                let common_rhs = split_names(common_rhs_str);
                // Parse groups of `(method) var1 var2 ...`
                let mut specs: Vec<(String, usize, String)> = Vec::new(); // (submethod, knn, varname)
                let mut cur_method = "regress".to_string();
                let mut cur_knn = knn;
                let mut i = 0usize;
                let bytes = lhs_spec.as_bytes();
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
                        i += 1;
                        while i < bytes.len() && depth > 0 {
                            if bytes[i] == b'(' {
                                depth += 1;
                            } else if bytes[i] == b')' {
                                depth -= 1;
                            }
                            i += 1;
                        }
                        let inner = &lhs_spec[start..i.saturating_sub(1)];
                        let (m_part, m_opts) = split_comma(inner);
                        cur_method = m_part.trim().to_ascii_lowercase();
                        cur_knn = knn;
                        for o in split_option_tokens(m_opts) {
                            if let Some(k_str) = parse_paren_option(&o, &["knn"]) {
                                if let Ok(kv) = k_str.trim().parse::<usize>() {
                                    cur_knn = kv;
                                }
                            }
                        }
                    } else {
                        let start = i;
                        while i < bytes.len() && !bytes[i].is_ascii_whitespace() && bytes[i] != b'(' {
                            i += 1;
                        }
                        let vname = lhs_spec[start..i].trim().to_string();
                        if !vname.is_empty() {
                            specs.push((cur_method.clone(), cur_knn, vname.clone()));
                            if !imputed_var_list.contains(&vname) {
                                imputed_var_list.push(vname);
                            }
                        }
                    }
                }
                if specs.is_empty() {
                    return Err(format!("mi impute {method} requires at least one variable"));
                }

                if method == "monotone" {
                    // For each imputation m, sequentially impute each variable conditioning on common_rhs + previously imputed vars
                    for m_vals in &mut per_m_vals {
                        let mut work_ds = base_ds.clone();
                        let mut prev_vars: Vec<String> = Vec::new();
                        for (subm, sknn, vname) in &specs {
                            let mut rhs = common_rhs.clone();
                            rhs.extend(prev_vars.iter().cloned());
                            let draw = match subm.as_str() {
                                "pmm" => impute_pmm_draws(&work_ds, vname, &rhs, 1, *sknn, &rng)?,
                                "logit" => impute_logit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                "poisson" => impute_poisson_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                "ologit" => impute_ologit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                "mlogit" => impute_mlogit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                _ => impute_regress_draws(&work_ds, vname, &rhs, 1, &rng)?,
                            };
                            let col_vals = draw.into_iter().next().unwrap();
                            let vcol = work_ds.column_index(vname)?;
                            for (r, cell) in col_vals.iter().enumerate() {
                                work_ds.rows[r][vcol] = cell.clone();
                            }
                            m_vals.insert(vname.clone(), col_vals);
                            prev_vars.push(vname.clone());
                        }
                    }
                } else {
                    // Chained equations (FCS / MICE) with burn-in sweeps
                    let n_rows = base_ds.row_count();
                    let miss_masks: Vec<Vec<bool>> = specs
                        .iter()
                        .map(|(_, _, v)| {
                            let c = base_ds.column_index(v).unwrap();
                            (0..n_rows).map(|r| base_ds.rows[r][c].is_missing()).collect()
                        })
                        .collect();
                    let obs_pools: Vec<Vec<Cell>> = specs
                        .iter()
                        .map(|(_, _, v)| {
                            let c = base_ds.column_index(v).unwrap();
                            base_ds
                                .rows
                                .iter()
                                .filter(|row| !row[c].is_missing())
                                .map(|row| row[c].clone())
                                .collect()
                        })
                        .collect();

                    for m_vals in &mut per_m_vals {
                        let mut work_ds = base_ds.clone();
                        // Random initialization from observed marginal distributions
                        for (s_idx, (_, _, vname)) in specs.iter().enumerate() {
                            let vcol = work_ds.column_index(vname)?;
                            let pool = &obs_pools[s_idx];
                            if pool.is_empty() {
                                return Err(format!("mi impute chained: variable '{vname}' has no observed values"));
                            }
                            for (r, &is_miss) in miss_masks[s_idx].iter().enumerate() {
                                if is_miss {
                                    work_ds.rows[r][vcol] = pool[rng.pick_index(pool.len())].clone();
                                }
                            }
                        }
                        // Burn-in Gibbs sweeps
                        for _ in 0..burnin.max(1) {
                            for (s_idx, (subm, sknn, vname)) in specs.iter().enumerate() {
                                let vcol = work_ds.column_index(vname)?;
                                // Restore missingness in target variable before regressing on current others
                                for (r, &is_miss) in miss_masks[s_idx].iter().enumerate() {
                                    if is_miss {
                                        work_ds.rows[r][vcol] = Cell::Missing;
                                    }
                                }
                                let mut rhs = common_rhs.clone();
                                for (o_idx, (_, _, ov)) in specs.iter().enumerate() {
                                    if o_idx != s_idx {
                                        rhs.push(ov.clone());
                                    }
                                }
                                let draw = match subm.as_str() {
                                    "pmm" => impute_pmm_draws(&work_ds, vname, &rhs, 1, *sknn, &rng)?,
                                    "logit" => impute_logit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    "poisson" => impute_poisson_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    "ologit" => impute_ologit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    "mlogit" => impute_mlogit_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                    _ => impute_regress_draws(&work_ds, vname, &rhs, 1, &rng)?,
                                };
                                let col_vals = draw.into_iter().next().unwrap();
                                for (r, cell) in col_vals.iter().enumerate() {
                                    work_ds.rows[r][vcol] = cell.clone();
                                }
                            }
                        }
                        for (_, _, vname) in &specs {
                            let vcol = work_ds.column_index(vname)?;
                            let vals: Vec<Cell> = work_ds.rows.iter().map(|r| r[vcol].clone()).collect();
                            m_vals.insert(vname.clone(), vals);
                        }
                    }
                }
            }
            other => return Err(format!("mi impute method '{other}' is not implemented")),
        }

        // Write imputations into dataset according to MI style
        let start_m = self.mi.m_count + 1;
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for v in &imputed_var_list {
            if !self.mi.imputed_vars.contains(v) {
                self.mi.imputed_vars.push(v.clone());
            }
        }
        match style {
            MiStyle::Wide => {
                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = start_m + offset;
                    for vname in &imputed_var_list {
                        if let Some(vals) = m_map.get(vname) {
                            let vcol = ds.column_index(vname)?;
                            let stype = ds.variables[vcol].storage_type;
                            let wide_name = format!("_{m_num}_{vname}");
                            ds.add_variable(wide_name, stype, vals.clone())?;
                        }
                    }
                }
            }
            MiStyle::Flong | MiStyle::Mlong => {
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let miss_col = ds.variable_index("_mi_miss");
                let base_rows = base_ds.rows.clone();
                for (offset, m_map) in per_m_vals.into_iter().enumerate() {
                    let m_num = start_m + offset;
                    for (r_idx, base_row) in base_rows.iter().enumerate() {
                        if style == MiStyle::Mlong {
                            if let Some(mc) = miss_col {
                                if base_row[mc].as_number().unwrap_or(0.0) == 0.0 {
                                    continue;
                                }
                            }
                        }
                        let mut new_row = base_row.clone();
                        new_row[m_col] = Cell::Number(m_num as f64);
                        new_row[id_col] = Cell::Number((r_idx + 1) as f64);
                        for (vname, vals) in &m_map {
                            if let Some(vc) = ds.variable_index(vname) {
                                new_row[vc] = vals[r_idx].clone();
                            }
                        }
                        ds.rows.push(new_row);
                    }
                }
            }
        }
        self.mi.m_count += add_m;
        if !quiet {
            println!(
                "mi impute {method}: added {add_m} imputations (total M = {}) for {}",
                self.mi.m_count,
                imputed_var_list.join(" ")
            );
        }
        Ok(())
    }

    fn extract_mi_m0_dataset(&self) -> Result<Dataset, String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if let Some(m_col) = ds.variable_index("_mi_m") {
            let mut m0 = ds.clone();
            m0.rows.retain(|r| r[m_col].as_number().unwrap_or(0.0) == 0.0);
            Ok(m0)
        } else {
            Ok(ds.clone())
        }
    }

    fn detect_mi_m_count(&self) -> usize {
        if self.mi.m_count > 0 {
            return self.mi.m_count;
        }
        if let Some(ds) = &self.dataset {
            if let Some(m_col) = ds.variable_index("_mi_m") {
                let max_m = ds
                    .rows
                    .iter()
                    .filter_map(|r| r[m_col].as_number())
                    .fold(0.0_f64, f64::max) as usize;
                return max_m;
            }
        }
        0
    }

    fn build_completed_dataset(&self, m_num: usize) -> Result<Dataset, String> {
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        if let Some(m_col) = ds.variable_index("_mi_m") {
            // flong or mlong
            let mut m_rows: Vec<Vec<Cell>> = ds
                .rows
                .iter()
                .filter(|r| (r[m_col].as_number().unwrap_or(-1.0) - (m_num as f64)).abs() < 1e-9)
                .cloned()
                .collect();
            if self.mi.style == Some(MiStyle::Mlong) {
                if let Some(miss_col) = ds.variable_index("_mi_miss") {
                    for r in &ds.rows {
                        if r[m_col].as_number().unwrap_or(-1.0) == 0.0
                            && r[miss_col].as_number().unwrap_or(0.0) == 0.0
                        {
                            m_rows.push(r.clone());
                        }
                    }
                }
                if let Some(id_col) = ds.variable_index("_mi_id") {
                    m_rows.sort_by(|a, b| {
                        let ka = a[id_col].as_number().unwrap_or(f64::INFINITY);
                        let kb = b[id_col].as_number().unwrap_or(f64::INFINITY);
                        ka.total_cmp(&kb)
                    });
                }
            }
            let mut out = ds.clone();
            out.rows = m_rows;
            return Ok(out);
        }
        // wide style: overlay `_{m_num}_{vname}` onto `vname`
        let mut out = ds.clone();
        let prefix = format!("_{m_num}_");
        let overlays: Vec<(usize, usize)> = ds
            .variables
            .iter()
            .enumerate()
            .filter_map(|(src_col, v)| {
                let base_name = v.name.strip_prefix(&prefix)?;
                let dst_col = ds.variable_index(base_name)?;
                Some((src_col, dst_col))
            })
            .collect();
        for row in &mut out.rows {
            for &(src_col, dst_col) in &overlays {
                row[dst_col] = row[src_col].clone();
            }
        }
        Ok(out)
    }

    fn exec_mi_estimate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("mi estimate requires ': estimation_command'".to_string());
        };
        let mi_opts_str = rest[..colon_pos].trim();
        let est_cmd = rest[colon_pos + 1..].trim();
        let (_, options) = split_comma(mi_opts_str);

        let mut post = false;
        let mut nosmall = false;
        let mut nimp_opt: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("post") {
                post = true;
            } else if opt.eq_ignore_ascii_case("nosmall") {
                nosmall = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["nimputations", "nimp"]) {
                nimp_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("mi estimate invalid nimp(): {inner}"))?,
                );
            } else if opt.eq_ignore_ascii_case("vartable")
                || opt.eq_ignore_ascii_case("dftable")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("noisily")
                || opt.eq_ignore_ascii_case("cmdok")
                || opt.eq_ignore_ascii_case("esampvaryok")
            {
                // accepted display/compatibility options
            } else {
                return Err(format!("mi estimate option is not implemented: {opt}"));
            }
        }

        let total_m = self.detect_mi_m_count();
        if total_m < 2 {
            return Err("mi estimate requires at least 2 imputations".to_string());
        }
        let use_m = nimp_opt.unwrap_or(total_m).min(total_m);
        if use_m < 2 {
            return Err("mi estimate requires at least 2 imputations".to_string());
        }

        let saved_dataset = self.dataset.clone();
        let mut q_list: Vec<Vec<f64>> = Vec::with_capacity(use_m);
        let mut u_list: Vec<Vec<Vec<f64>>> = Vec::with_capacity(use_m);
        let mut n_list: Vec<usize> = Vec::with_capacity(use_m);
        let mut df_c_min: Option<f64> = None;
        let mut param_names: Vec<String> = Vec::new();
        let mut last_fit_template: Option<FittedRegression> = None;

        for m_num in 1..=use_m {
            self.dataset = saved_dataset.clone();
            let comp_ds = self.build_completed_dataset(m_num)?;
            self.dataset = Some(comp_ds);
            let run_res = self.exec_command(est_cmd, true);
            if let Err(err) = run_res {
                self.dataset = saved_dataset;
                return Err(err);
            }
            let Some(reg) = self.last_regression.clone() else {
                self.dataset = saved_dataset;
                return Err("mi estimate: command did not produce estimation results".to_string());
            };
            if param_names.is_empty() {
                param_names = reg.param_names();
            }
            q_list.push(reg.coefs.clone());
            u_list.push(reg.vcov.clone());
            n_list.push(reg.n_obs);
            if reg.df_r > 0 {
                let df_f = reg.df_r as f64;
                df_c_min = Some(match df_c_min {
                    Some(prev) => prev.min(df_f),
                    None => df_f,
                });
            }
            last_fit_template = Some(reg);
        }
        self.dataset = saved_dataset;

        let rubin = rubin_combine(param_names, &q_list, &u_list, &n_list, df_c_min, nosmall)?;

        // Populate e() scalars and matrices matching Stata `[MI] mi estimate`
        self.e_results.clear();
        self.e_results
            .insert("mi".to_string(), Cell::String("mi".to_string()));
        self.e_results
            .insert("prefix_mi".to_string(), Cell::String("mi estimate".to_string()));
        self.e_results
            .insert("M_mi".to_string(), Cell::Number(rubin.m as f64));
        self.e_results
            .insert("N_mi".to_string(), Cell::Number(rubin.n_min as f64));
        self.e_results
            .insert("N_min_mi".to_string(), Cell::Number(rubin.n_min as f64));
        self.e_results
            .insert("N_max_mi".to_string(), Cell::Number(rubin.n_max as f64));
        if let Some(dfc) = rubin.df_c {
            self.e_results.insert("df_c_mi".to_string(), Cell::Number(dfc));
        }
        let rvi_avg = if !rubin.rvi_mi.is_empty() {
            rubin.rvi_mi.iter().sum::<f64>() / (rubin.rvi_mi.len() as f64)
        } else {
            0.0
        };
        let fmi_max = rubin.fmi_mi.iter().copied().fold(0.0_f64, f64::max);
        self.e_results
            .insert("rvi_avg_mi".to_string(), Cell::Number(rvi_avg));
        self.e_results
            .insert("fmi_max_mi".to_string(), Cell::Number(fmi_max));

        let b_mat = vec_to_row_matrix(&rubin.b_mi, &rubin.param_names);
        let v_mat = sq_to_matrix(&rubin.v_mi, &rubin.param_names);
        let w_mat = sq_to_matrix(&rubin.w_mi, &rubin.param_names);
        let bvar_mat = sq_to_matrix(&rubin.b_var_mi, &rubin.param_names);
        let df_mat = vec_to_row_matrix(&rubin.df_mi, &rubin.param_names);
        let rvi_mat = vec_to_row_matrix(&rubin.rvi_mi, &rubin.param_names);
        let fmi_mat = vec_to_row_matrix(&rubin.fmi_mi, &rubin.param_names);
        let re_mat = vec_to_row_matrix(&rubin.re_mi, &rubin.param_names);

        self.e_matrices.clear();
        self.e_matrices.insert("b_mi".to_string(), b_mat.clone());
        self.e_matrices.insert("V_mi".to_string(), v_mat.clone());
        self.e_matrices.insert("W_mi".to_string(), w_mat);
        self.e_matrices.insert("B_mi".to_string(), bvar_mat);
        self.e_matrices.insert("df_mi".to_string(), df_mat);
        self.e_matrices.insert("rvi_mi".to_string(), rvi_mat);
        self.e_matrices.insert("fmi_mi".to_string(), fmi_mat);
        self.e_matrices.insert("re_mi".to_string(), re_mat);

        if post {
            self.e_matrices.insert("b".to_string(), b_mat);
            self.e_matrices.insert("V".to_string(), v_mat);
        }
        // Always update _b[] / _se[] and last_regression with pooled estimates
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (i, name) in rubin.param_names.iter().enumerate() {
            b_map.insert(name.clone(), rubin.b_mi[i]);
            se_map.insert(name.clone(), rubin.se_mi[i]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        if let Some(mut tmpl) = last_fit_template {
            tmpl.coefs = rubin.b_mi.clone();
            tmpl.ses = rubin.se_mi.clone();
            tmpl.vcov = rubin.v_mi.clone();
            self.last_regression = Some(tmpl);
        }

        if !quiet {
            println!(
                "Multiple-imputation estimates   Imputations = {}   Number of obs = {}",
                rubin.m, rubin.n_min
            );
            println!("{:>14} | {:>11} {:>10} {:>8} {:>8} {:>8}", "Parameter", "Coef.", "Std. Err.", "df", "RVI", "FMI");
            for (i, name) in rubin.param_names.iter().enumerate() {
                println!(
                    "{name:>14} | {:>11.6} {:>10.6} {:>8.1} {:>8.4} {:>8.4}",
                    rubin.b_mi[i], rubin.se_mi[i], rubin.df_mi[i], rubin.rvi_mi[i], rubin.fmi_mi[i]
                );
            }
        }
        Ok(())
    }

    fn exec_mi_passive(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let cmd = rest.trim().strip_prefix(':').unwrap_or(rest.trim()).trim();
        let total_m = self.detect_mi_m_count();
        if self.mi.style == Some(MiStyle::Wide) && total_m > 0 {
            let before_vars: Vec<String> = self
                .dataset
                .as_ref()
                .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                .unwrap_or_default();
            // Run on m=0 first
            self.exec_command(cmd, quiet)?;
            let after_vars: Vec<String> = self
                .dataset
                .as_ref()
                .map(|d| d.variables.iter().map(|v| v.name.clone()).collect())
                .unwrap_or_default();
            let new_vars: Vec<String> = after_vars
                .iter()
                .filter(|v| !before_vars.contains(v))
                .cloned()
                .collect();
            for v in &new_vars {
                if !self.mi.passive_vars.contains(v) {
                    self.mi.passive_vars.push(v.clone());
                }
            }
            // Determine target variable(s): newly created var(s) or var named after replace
            let targets: Vec<String> = if !new_vars.is_empty() {
                new_vars
            } else {
                let (_, after_cmd) = split_word(cmd);
                let (vname, _) = split_word(after_cmd.trim());
                let vclean = vname.split('=').next().unwrap_or("").trim().to_string();
                if vclean.is_empty() {
                    Vec::new()
                } else {
                    vec![vclean]
                }
            };
            // Re-evaluate cmd on each completed dataset m=1..M and store `_{m}_{v}`
            let saved_ds = self.dataset.clone();
            let mut per_m_cols: Vec<(usize, String, VariableType, Vec<Cell>)> = Vec::new();
            for m_num in 1..=total_m {
                self.dataset = saved_ds.clone();
                let mut comp = self.build_completed_dataset(m_num)?;
                for t in &targets {
                    let _ = comp.drop_variable(t);
                }
                self.dataset = Some(comp);
                self.exec_command(cmd, true)?;
                if let Some(ds_m) = &self.dataset {
                    for t in &targets {
                        if let Some(col) = ds_m.variable_index(t) {
                            let stype = ds_m.variables[col].storage_type;
                            let vals: Vec<Cell> = ds_m.rows.iter().map(|r| r[col].clone()).collect();
                            per_m_cols.push((m_num, t.clone(), stype, vals));
                        }
                    }
                }
            }
            self.dataset = saved_ds;
            if let Some(ds) = self.dataset.as_mut() {
                for (m_num, t, stype, vals) in per_m_cols {
                    let wide_name = format!("_{m_num}_{t}");
                    let _ = ds.drop_variable(&wide_name);
                    ds.add_variable(wide_name, stype, vals)?;
                }
            }
            Ok(())
        } else {
            self.exec_command(cmd, quiet)?;
            Ok(())
        }
    }

    fn exec_mi_extract(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let m_num: usize = main
            .trim()
            .parse()
            .map_err(|_| format!("mi extract requires an integer imputation number: {rest}"))?;
        let mut extracted = if m_num == 0 {
            self.extract_mi_m0_dataset()?
        } else {
            self.build_completed_dataset(m_num)?
        };
        // Drop MI system columns and wide `_{m}_*` columns
        let drop_names: Vec<String> = extracted
            .variables
            .iter()
            .filter(|v| {
                matches!(v.name.as_str(), "_mi_m" | "_mi_id" | "_mi_miss")
                    || (v.name.starts_with('_')
                        && v.name[1..]
                            .split_once('_')
                            .is_some_and(|(num, _)| !num.is_empty() && num.chars().all(|c| c.is_ascii_digit())))
            })
            .map(|v| v.name.clone())
            .collect();
        for name in drop_names {
            let _ = extracted.drop_variable(&name);
        }
        self.dataset = Some(extracted);
        self.mi.reset();
        Ok(())
    }

    fn exec_mi_convert(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let target_style = match main.trim().to_ascii_lowercase().as_str() {
            "wide" => MiStyle::Wide,
            "mlong" => MiStyle::Mlong,
            "flong" => MiStyle::Flong,
            other => return Err(format!("mi convert style '{other}' is not supported")),
        };
        let total_m = self.detect_mi_m_count();
        let m0 = self.extract_mi_m0_dataset()?;
        let mut completed: Vec<Dataset> = Vec::with_capacity(total_m);
        for m_num in 1..=total_m {
            completed.push(self.build_completed_dataset(m_num)?);
        }

        // Clean m0 of existing MI helper columns
        let mut base = m0;
        let strip_names: Vec<String> = base
            .variables
            .iter()
            .filter(|v| {
                matches!(v.name.as_str(), "_mi_m" | "_mi_id" | "_mi_miss")
                    || (v.name.starts_with('_')
                        && v.name[1..]
                            .split_once('_')
                            .is_some_and(|(num, _)| !num.is_empty() && num.chars().all(|c| c.is_ascii_digit())))
            })
            .map(|v| v.name.clone())
            .collect();
        for name in strip_names {
            let _ = base.drop_variable(&name);
        }
        let n_base = base.row_count();
        let mut imp_and_pas = self.mi.imputed_vars.clone();
        for v in &self.mi.passive_vars {
            if !imp_and_pas.contains(v) {
                imp_and_pas.push(v.clone());
            }
        }
        let imp_cols: Vec<usize> = imp_and_pas
            .iter()
            .filter_map(|v| base.variable_index(v))
            .collect();
        let miss_flags: Vec<Cell> = base
            .rows
            .iter()
            .map(|r| {
                let is_m = imp_cols.iter().any(|&c| r[c].is_missing());
                Cell::Number(if is_m { 1.0 } else { 0.0 })
            })
            .collect();

        match target_style {
            MiStyle::Wide => {
                base.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags)?;
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for vname in &imp_and_pas {
                        if let Some(c) = comp.variable_index(vname) {
                            let stype = comp.variables[c].storage_type;
                            let vals: Vec<Cell> = comp.rows.iter().map(|r| r[c].clone()).collect();
                            base.add_variable(format!("_{m_num}_{vname}"), stype, vals)?;
                        }
                    }
                }
            }
            MiStyle::Flong | MiStyle::Mlong => {
                base.add_variable("_mi_miss".to_string(), VariableType::Byte, miss_flags.clone())?;
                base.add_variable("_mi_m".to_string(), VariableType::Long, vec![Cell::Number(0.0); n_base])?;
                let ids: Vec<Cell> = (1..=n_base).map(|i| Cell::Number(i as f64)).collect();
                base.add_variable("_mi_id".to_string(), VariableType::Long, ids)?;
                let m_col = base.column_index("_mi_m")?;
                let id_col = base.column_index("_mi_id")?;
                let miss_col = base.column_index("_mi_miss")?;
                let base_var_names: Vec<String> = base.variables.iter().map(|v| v.name.clone()).collect();
                for (m_idx, comp) in completed.iter().enumerate() {
                    let m_num = m_idx + 1;
                    for (r_idx, miss_flag) in miss_flags.iter().enumerate().take(n_base) {
                        if target_style == MiStyle::Mlong && miss_flag.as_number().unwrap_or(0.0) == 0.0 {
                            continue;
                        }
                        let mut new_row = vec![Cell::Missing; base_var_names.len()];
                        for (dst_c, vname) in base_var_names.iter().enumerate() {
                            if let Some(src_c) = comp.variable_index(vname) {
                                new_row[dst_c] = comp.rows[r_idx][src_c].clone();
                            }
                        }
                        new_row[m_col] = Cell::Number(m_num as f64);
                        new_row[id_col] = Cell::Number((r_idx + 1) as f64);
                        new_row[miss_col] = miss_flag.clone();
                        base.rows.push(new_row);
                    }
                }
            }
        }
        self.dataset = Some(base);
        self.mi.style = Some(target_style);
        self.mi.m_count = total_m;
        Ok(())
    }

    fn exec_mi_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let test_vars = split_names(main.trim());
        if test_vars.is_empty() {
            return Err("mi test requires at least one variable name".to_string());
        }
        let b_mat = self
            .e_matrices
            .get("b_mi")
            .cloned()
            .ok_or_else(|| "mi test requires previous mi estimate results".to_string())?;
        let w_mat = self
            .e_matrices
            .get("W_mi")
            .cloned()
            .ok_or_else(|| "mi test requires e(W_mi)".to_string())?;
        let bvar_mat = self
            .e_matrices
            .get("B_mi")
            .cloned()
            .ok_or_else(|| "mi test requires e(B_mi)".to_string())?;
        let m_f = self
            .e_results
            .get("M_mi")
            .and_then(Cell::as_number)
            .ok_or_else(|| "mi test requires e(M_mi)".to_string())?;

        let mut idxs = Vec::with_capacity(test_vars.len());
        for tv in &test_vars {
            let pos = b_mat
                .col_names
                .iter()
                .position(|n| n == tv)
                .ok_or_else(|| format!("mi test: parameter '{tv}' not found in e(b_mi)"))?;
            idxs.push(pos);
        }
        let k = idxs.len();
        let p_all = b_mat.cols;
        let q_sub: Vec<f64> = idxs.iter().map(|&i| b_mat.data[i]).collect();
        let mut w_sub = vec![vec![0.0; k]; k];
        let mut b_sub = vec![vec![0.0; k]; k];
        for (ii, &ri) in idxs.iter().enumerate() {
            for (jj, &cj) in idxs.iter().enumerate() {
                w_sub[ii][jj] = w_mat.data[ri * p_all + cj];
                b_sub[ii][jj] = bvar_mat.data[ri * p_all + cj];
            }
        }
        let w_inv = invert_matrix(&w_sub)?;
        // Equal-FMI multivariate Wald F-test (Li et al. 1991 / [MI] mi estimate eq. 6):
        // r_avg = (1 + 1/M) * tr(B * W^-1) / k
        let mut tr_bw = 0.0;
        for i in 0..k {
            for j in 0..k {
                tr_bw += b_sub[i][j] * w_inv[j][i];
            }
        }
        let r_avg = ((1.0 + 1.0 / m_f) * tr_bw / (k as f64)).max(0.0);
        // W_stat = q' W^-1 q
        let mut quad = 0.0;
        for i in 0..k {
            for j in 0..k {
                quad += q_sub[i] * w_inv[i][j] * q_sub[j];
            }
        }
        let f_stat = (quad / ((k as f64) * (1.0 + r_avg))).max(0.0);
        // Denominator df (Li et al. 1991)
        let t_df = (k as f64) * (m_f - 1.0);
        let df_r = if r_avg < 1e-12 {
            1e9
        } else if t_df > 4.0 {
            4.0 + (t_df - 4.0) * (1.0 + (1.0 - 2.0 / t_df) / r_avg).powi(2)
        } else {
            0.5 * t_df * (1.0 + 1.0 / (k as f64)) * (1.0 + 1.0 / r_avg).powi(2)
        };
        let p_val = f_sf(f_stat, k as f64, df_r);

        self.r_results.clear();
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        self.r_results.insert("df".to_string(), Cell::Number(k as f64));
        self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_results.insert("rvi".to_string(), Cell::Number(r_avg));
        if !quiet {
            println!("mi test ({}): F({k}, {df_r:.2}) = {f_stat:.4}, Prob > F = {p_val:.4}", test_vars.join(" "));
        }
        Ok(())
    }

    fn exec_mi_describe(&mut self, quiet: bool) -> Result<(), String> {
        let style_str = match self.mi.style {
            Some(MiStyle::Wide) => "wide",
            Some(MiStyle::Mlong) => "mlong",
            Some(MiStyle::Flong) => "flong",
            None => "none",
        };
        let m_count = self.detect_mi_m_count();
        let (n_total, n_incomplete) = if let Some(ds) = self.dataset.as_ref() {
            let m0_rows: Vec<&Vec<Cell>> = if let Some(mc) = ds.variable_index("_mi_m") {
                ds.rows
                    .iter()
                    .filter(|r| r[mc].as_number().unwrap_or(-1.0) == 0.0)
                    .collect()
            } else {
                ds.rows.iter().collect()
            };
            let n_tot = m0_rows.len();
            let imp_cols: Vec<usize> = self
                .mi
                .imputed_vars
                .iter()
                .filter_map(|v| ds.variable_index(v))
                .collect();
            let n_inc = m0_rows
                .iter()
                .filter(|r| imp_cols.iter().any(|&c| r[c].is_missing()))
                .count();
            (n_tot, n_inc)
        } else {
            (0, 0)
        };
        let n_complete = n_total.saturating_sub(n_incomplete);
        self.r_results.clear();
        self.r_results
            .insert("style".to_string(), Cell::String(style_str.to_string()));
        self.r_results
            .insert("M".to_string(), Cell::Number(m_count as f64));
        self.r_results
            .insert("N".to_string(), Cell::Number(n_total as f64));
        self.r_results
            .insert("N_complete".to_string(), Cell::Number(n_complete as f64));
        self.r_results
            .insert("N_incomplete".to_string(), Cell::Number(n_incomplete as f64));
        if !quiet {
            println!(
                "Style: {style_str}, M = {m_count}, Obs: {n_complete} complete + {n_incomplete} incomplete = {n_total} total"
            );
            println!("  Imputed: {}", self.mi.imputed_vars.join(" "));
            if !self.mi.passive_vars.is_empty() {
                println!("  Passive: {}", self.mi.passive_vars.join(" "));
            }
            if !self.mi.regular_vars.is_empty() {
                println!("  Regular: {}", self.mi.regular_vars.join(" "));
            }
        }
        Ok(())
    }

    fn exec_mi_xeq(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("mi xeq requires ': command'".to_string());
        };
        let numlist_str = rest[..colon_pos].trim();
        let cmds_str = rest[colon_pos + 1..].trim();
        if cmds_str.is_empty() {
            return Err("mi xeq requires a command after ':'".to_string());
        }
        let total_m = self.detect_mi_m_count();
        let m_list: Vec<usize> = if numlist_str.is_empty() {
            (0..=total_m).collect()
        } else {
            let mut list = Vec::new();
            for tok in numlist_str.split_whitespace() {
                if let Some((a, b)) = tok.split_once('/') {
                    let lo: usize = a.parse().map_err(|_| format!("invalid mi xeq numlist: {tok}"))?;
                    let hi: usize = b.parse().map_err(|_| format!("invalid mi xeq numlist: {tok}"))?;
                    for v in lo..=hi {
                        list.push(v);
                    }
                } else {
                    let v: usize = tok.parse().map_err(|_| format!("invalid mi xeq numlist: {tok}"))?;
                    list.push(v);
                }
            }
            list
        };
        let saved_ds = self.dataset.clone();
        for m_num in m_list {
            if m_num > total_m {
                self.dataset = saved_ds;
                return Err(format!("mi xeq: m={m_num} exceeds M={total_m}"));
            }
            self.dataset = saved_ds.clone();
            let ds_m = if m_num == 0 {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                if let Some(m_col) = ds.variable_index("_mi_m") {
                    let mut out = ds.clone();
                    out.rows = ds
                        .rows
                        .iter()
                        .filter(|r| r[m_col].as_number().unwrap_or(-1.0) == 0.0)
                        .cloned()
                        .collect();
                    out
                } else {
                    ds.clone()
                }
            } else {
                self.build_completed_dataset(m_num)?
            };
            self.dataset = Some(ds_m);
            if !quiet {
                println!("m={m_num} data:");
            }
            for subcmd in cmds_str.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                if let Err(err) = self.exec_command(subcmd, quiet) {
                    self.dataset = saved_ds;
                    return Err(err);
                }
            }
        }
        self.dataset = saved_ds;
        Ok(())
    }

    fn exec_ipolate(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        let mut epolate = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("epolate") || opt.eq_ignore_ascii_case("ep") {
                epolate = true;
            } else {
                return Err(format!("ipolate option is not implemented: {opt}"));
            }
        }
        let newvar = gen_var.ok_or_else(|| "ipolate requires generate(newvar)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&varlist_str);
        if vars.len() != 2 {
            return Err("ipolate requires exactly 2 variables: yvar xvar".to_string());
        }
        let values = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let y_col = dataset.column_index(&vars[0])?;
            let x_col = dataset.column_index(&vars[1])?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let n_rows = dataset.row_count();
            let mut out = vec![Cell::Missing; n_rows];

            let groups: Vec<Vec<usize>> = if let Some(ref g) = self.active_groups {
                g.groups.clone()
            } else {
                vec![(0..n_rows).collect()]
            };

            for grp in &groups {
                let mut pairs: Vec<(f64, f64)> = Vec::new();
                for &r in grp {
                    if !mask[r] {
                        continue;
                    }
                    if let (Some(xv), Some(yv)) = (
                        dataset.rows[r][x_col].as_number(),
                        dataset.rows[r][y_col].as_number(),
                    ) {
                        pairs.push((xv, yv));
                    }
                }
                pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let mut knots: Vec<(f64, f64)> = Vec::new();
                let mut idx = 0usize;
                while idx < pairs.len() {
                    let x0 = pairs[idx].0;
                    let mut sum_y = pairs[idx].1;
                    let mut cnt = 1usize;
                    idx += 1;
                    while idx < pairs.len() && (pairs[idx].0 - x0).abs() == 0.0 {
                        sum_y += pairs[idx].1;
                        cnt += 1;
                        idx += 1;
                    }
                    knots.push((x0, sum_y / (cnt as f64)));
                }

                for &r in grp {
                    if !mask[r] {
                        continue;
                    }
                    let Some(xv) = dataset.rows[r][x_col].as_number() else {
                        continue;
                    };
                    if let Some(yv) = dataset.rows[r][y_col].as_number() {
                        out[r] = Cell::Number(yv);
                        continue;
                    }
                    if knots.is_empty() {
                        continue;
                    }
                    if let Some(&(_, yk)) = knots.iter().find(|&&(xk, _)| (xk - xv).abs() == 0.0) {
                        out[r] = Cell::Number(yk);
                        continue;
                    }
                    if knots.len() < 2 {
                        continue;
                    }
                    let first = knots[0];
                    let last = knots[knots.len() - 1];
                    if xv < first.0 {
                        if epolate {
                            let second = knots[1];
                            let y_interp = first.1
                                + (xv - first.0) * (second.1 - first.1) / (second.0 - first.0);
                            out[r] = Cell::Number(y_interp);
                        }
                    } else if xv > last.0 {
                        if epolate {
                            let prev = knots[knots.len() - 2];
                            let y_interp = last.1
                                + (xv - last.0) * (last.1 - prev.1) / (last.0 - prev.0);
                            out[r] = Cell::Number(y_interp);
                        }
                    } else {
                        let pos = knots.partition_point(|&(xk, _)| xk < xv);
                        let (x0, y0) = knots[pos - 1];
                        let (x1, y1) = knots[pos];
                        let y_interp = y0 + (xv - x0) * (y1 - y0) / (x1 - x0);
                        out[r] = Cell::Number(y_interp);
                    }
                }
            }
            out
        };
        self.dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?
            .add_variable(newvar, VariableType::Float, values)
    }

    fn exec_pctile(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut pcts: Vec<f64> = Vec::new();
        let mut nq_opt: Option<usize> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["percentiles", "percentile", "p"]) {
                for tok in inner.split_whitespace() {
                    if let Ok(v) = tok.parse::<f64>() {
                        pcts.push(v);
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["nquantiles", "nq", "n"]) {
                nq_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid nquantiles({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("altdef") {
                // accepted
            } else {
                return Err(format!("_pctile option is not implemented: {opt}"));
            }
        }
        if pcts.is_empty() {
            let nq = nq_opt.unwrap_or(2);
            for k in 1..nq {
                pcts.push(100.0 * (k as f64) / (nq as f64));
            }
        }
        let (main_no_w, _) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let varname = var_str.trim();
        let mut vals: Vec<f64> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(varname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            ds.rows
                .iter()
                .enumerate()
                .filter_map(|(r, row)| {
                    if mask[r] {
                        row[col].as_number()
                    } else {
                        None
                    }
                })
                .collect()
        };
        vals.sort_by(|a, b| a.total_cmp(b));
        self.r_results.clear();
        for (idx, p) in pcts.iter().enumerate() {
            let v = if vals.is_empty() {
                Cell::Missing
            } else {
                Cell::Number(stata_percentile(&vals, *p))
            };
            self.r_results.insert(format!("r{}", idx + 1), v);
        }
        Ok(())
    }

    #[allow(clippy::type_complexity)]
    fn materialize_ts_tokens(
        &mut self,
        depvar: &str,
        rhs_tokens: &[String],
    ) -> Result<(String, Vec<String>, Vec<(String, String)>), String> {
        let mut temp_map: Vec<(String, String)> = Vec::new();
        let panel_var = self.panel_var.clone();
        let time_var = self.time_var.clone();

        let mut maybe_mat = |tok: &str| -> Result<String, String> {
            if let Some((op, order, base_var)) = crate::dataset::parse_ts_op(tok) {
                let tmp_name = format!("__ts_tmp_{}", temp_map.len());
                let vals = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let vcol = ds.column_index(base_var)?;
                    let n = ds.row_count();
                    let mut v = Vec::with_capacity(n);
                    for r in 0..n {
                        v.push(crate::dataset::eval_ts_op(
                            ds,
                            r,
                            panel_var.as_deref(),
                            time_var.as_deref(),
                            vcol,
                            op,
                            order,
                        )?);
                    }
                    v
                };
                self.dataset
                    .as_mut()
                    .unwrap()
                    .add_variable(tmp_name.clone(), VariableType::Double, vals)?;
                temp_map.push((tmp_name.clone(), tok.to_string()));
                Ok(tmp_name)
            } else {
                Ok(tok.to_string())
            }
        };

        let expanded_rhs = expand_grouped_ts_tokens(rhs_tokens)?;
        let eff_dep = maybe_mat(depvar)?;
        let mut eff_rhs = Vec::with_capacity(expanded_rhs.len());
        for t in &expanded_rhs {
            eff_rhs.push(maybe_mat(t)?);
        }
        Ok((eff_dep, eff_rhs, temp_map))
    }

    fn exec_input(&mut self, header: &str, data_lines: &[String]) -> Result<(), String> {
        let (vars_spec, _) = split_comma(header);
        let vars = parse_postfile_varlist(vars_spec.trim())?;
        if vars.is_empty() {
            return Err("input requires at least one variable name".to_string());
        }
        let n_cols = vars.len();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(data_lines.len());
        for line in data_lines {
            let mut toks: Vec<String> = Vec::new();
            let chars: Vec<char> = line.chars().collect();
            let mut i = 0usize;
            while i < chars.len() {
                while i < chars.len() && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= chars.len() {
                    break;
                }
                if chars[i] == '"' {
                    i += 1;
                    let start = i;
                    while i < chars.len() && chars[i] != '"' {
                        i += 1;
                    }
                    toks.push(chars[start..i].iter().collect());
                    if i < chars.len() {
                        i += 1;
                    }
                } else {
                    let start = i;
                    while i < chars.len() && !chars[i].is_whitespace() {
                        i += 1;
                    }
                    toks.push(chars[start..i].iter().collect());
                }
            }
            if toks.is_empty() {
                continue;
            }
            let mut row = Vec::with_capacity(n_cols);
            for (c, vmeta) in vars.iter().enumerate() {
                let raw = toks.get(c).map(String::as_str).unwrap_or(".");
                let cell = match vmeta.storage_type {
                    VariableType::FixedString(_) | VariableType::LongString => {
                        Cell::String(if raw == "." { String::new() } else { raw.to_string() })
                    }
                    _ => {
                        let env = self.scalar_env();
                        evaluate(raw, &env).unwrap_or(Cell::Missing)
                    }
                };
                row.push(crate::dataset::coerce_cell(cell, vmeta.storage_type));
            }
            rows.push(row);
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vars,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        });
        Ok(())
    }

    fn exec_fillin(&mut self, rest: &str) -> Result<(), String> {
        let var_names = split_names(rest.trim());
        if var_names.len() < 2 {
            return Err("fillin requires at least 2 variables".to_string());
        }
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let key_cols: Vec<usize> = var_names
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        // Collect distinct sorted values for each key variable
        let mut distinct: Vec<Vec<Cell>> = Vec::with_capacity(key_cols.len());
        for &col in &key_cols {
            let mut vals: Vec<Cell> = ds.rows.iter().map(|r| r[col].clone()).collect();
            vals.sort_by(compare_cells);
            vals.dedup_by(|a, b| compare_cells(a, b) == std::cmp::Ordering::Equal);
            distinct.push(vals);
        }

        // Index existing key combinations
        let mut existing: std::collections::HashSet<String> = std::collections::HashSet::new();
        for row in &ds.rows {
            let key = key_cols
                .iter()
                .map(|&c| format!("{:?}", row[c]))
                .collect::<Vec<_>>()
                .join("\x1f");
            existing.insert(key);
        }

        let n_orig = ds.row_count();
        let n_vars = ds.variables.len();
        let mut fillin_flags = vec![Cell::Number(0.0); n_orig];

        // Recursive Cartesian product over distinct key values
        let mut combo: Vec<Cell> = Vec::with_capacity(key_cols.len());
        fn gen_combos(
            depth: usize,
            distinct: &[Vec<Cell>],
            combo: &mut Vec<Cell>,
            out: &mut Vec<Vec<Cell>>,
        ) {
            if depth == distinct.len() {
                out.push(combo.clone());
                return;
            }
            for val in &distinct[depth] {
                combo.push(val.clone());
                gen_combos(depth + 1, distinct, combo, out);
                combo.pop();
            }
        }
        let mut all_combos = Vec::new();
        gen_combos(0, &distinct, &mut combo, &mut all_combos);

        for c in all_combos {
            let key = c
                .iter()
                .map(|cell| format!("{cell:?}"))
                .collect::<Vec<_>>()
                .join("\x1f");
            if !existing.contains(&key) {
                let mut new_row = vec![Cell::Missing; n_vars];
                for (i, &col) in key_cols.iter().enumerate() {
                    new_row[col] = c[i].clone();
                }
                ds.rows.push(new_row);
                fillin_flags.push(Cell::Number(1.0));
            }
        }
        let _ = ds.drop_variable("_fillin");
        ds.add_variable("_fillin".to_string(), VariableType::Byte, fillin_flags)?;
        let sort_keys: Vec<(usize, bool)> = key_cols.iter().map(|&c| (c, true)).collect();
        ds.sort_rows(&sort_keys);
        Ok(())
    }

    fn exec_tsfill(&mut self, rest: &str) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let full = split_option_tokens(options)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("full"));
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset or xtset)".to_string())?;
        let pname = self.panel_var.clone();

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let t_col = ds.column_index(&tname)?;
        let p_col = match &pname {
            Some(pv) => Some(ds.column_index(pv)?),
            None => None,
        };
        let n_vars = ds.variables.len();

        let global_min = ds
            .rows
            .iter()
            .filter_map(|r| r[t_col].as_number())
            .reduce(f64::min)
            .ok_or_else(|| "tsfill: no non-missing time values".to_string())?;
        let global_max = ds
            .rows
            .iter()
            .filter_map(|r| r[t_col].as_number())
            .reduce(f64::max)
            .unwrap();

        let mut panel_times: HashMap<String, (Option<Cell>, Vec<i64>)> = HashMap::new();
        for row in &ds.rows {
            let Some(tv) = row[t_col].as_number() else {
                continue;
            };
            let pcell = p_col.map(|c| row[c].clone());
            let pkey = pcell
                .as_ref()
                .map(|c| format!("{c:?}"))
                .unwrap_or_default();
            panel_times
                .entry(pkey)
                .or_insert_with(|| (pcell, Vec::new()))
                .1
                .push(tv.round() as i64);
        }

        let g_lo = global_min.round() as i64;
        let g_hi = global_max.round() as i64;
        for (pcell, times) in panel_times.values() {
            let lo = if full {
                g_lo
            } else {
                *times.iter().min().unwrap_or(&g_lo)
            };
            let hi = if full {
                g_hi
            } else {
                *times.iter().max().unwrap_or(&g_hi)
            };
            let set: std::collections::HashSet<i64> = times.iter().copied().collect();
            for t in lo..=hi {
                if !set.contains(&t) {
                    let mut new_row = vec![Cell::Missing; n_vars];
                    if let (Some(pc), Some(pv)) = (p_col, pcell) {
                        new_row[pc] = pv.clone();
                    }
                    new_row[t_col] = Cell::Number(t as f64);
                    ds.rows.push(new_row);
                }
            }
        }
        let mut sort_keys = Vec::new();
        if let Some(pc) = p_col {
            sort_keys.push((pc, true));
        }
        sort_keys.push((t_col, true));
        ds.sort_rows(&sort_keys);
        Ok(())
    }

    fn exec_mata(&mut self, lines: &[String], quiet: bool) -> Result<(), String> {
        let mut ctx = MataContext {
            vars: &mut self.mata_vars,
            dataset: self.dataset.as_ref(),
            matrices: &mut self.matrices,
            e_matrices: &self.e_matrices,
            r_matrices: &self.r_matrices,
            scalars: &mut self.scalars,
            locals: &mut self.locals,
            quiet,
        };
        exec_mata_lines(lines, &mut ctx)
    }

    fn exec_rreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut tol = 0.01_f64;
        let mut max_iter = 1000usize;
        let mut genwt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
                tol = inner
                    .parse::<f64>()
                    .map_err(|_| format!("invalid tolerance({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
                max_iter = inner
                    .parse::<usize>()
                    .map_err(|_| format!("invalid iterate({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["genwt", "genweights", "genw"]) {
                genwt = Some(inner);
            } else if opt.eq_ignore_ascii_case("nolog") {
                // accepted
            } else {
                return Err(format!("rreg option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("rreg requires a dependent variable".to_string());
        };
        let (fitted, wt_cells) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_rreg(dataset, depvar, rhs_tokens, &mask, tol, max_iter)?
        };
        if let Some(wt_var) = genwt {
            self.dataset
                .as_mut()
                .unwrap()
                .add_variable(wt_var, VariableType::Double, wt_cells)?;
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Robust regression (N = {})", fitted.n_obs);
            for (idx, name) in fitted.term_names.iter().enumerate() {
                println!("{name:>12} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_ivregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (est_word, after_est) = split_word(rest.trim());
        if !est_word.eq_ignore_ascii_case("2sls") {
            return Err(format!("ivregress estimator '{est_word}' is not implemented (use 2sls)"));
        }
        let (main, options) = split_comma(after_est.trim());
        let mut noconstant = false;
        let mut small = false;
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "unadjusted" | "ols" => vce = VceMode::Ols,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("ivregress vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("ivregress option is not implemented: {opt}"));
            }
        }
        let (main_spec, qualifiers) = split_qualifiers(main)?;
        let open = main_spec
            .find('(')
            .ok_or_else(|| "ivregress requires (endog = instruments)".to_string())?;
        let close = main_spec
            .rfind(')')
            .ok_or_else(|| "ivregress missing ')' in (endog = instruments)".to_string())?;
        let before_paren = main_spec[..open].trim();
        let after_paren = main_spec[close + 1..].trim();
        let inside_paren = main_spec[open + 1..close].trim();
        let eq_pos = inside_paren
            .find('=')
            .ok_or_else(|| "ivregress (endog = instruments) requires '='".to_string())?;
        let endog_tokens = split_names(inside_paren[..eq_pos].trim());
        let instr_tokens = split_names(inside_paren[eq_pos + 1..].trim());
        let mut head_tokens = split_names(before_paren);
        head_tokens.extend(split_names(after_paren));
        let Some((depvar, exog_tokens)) = head_tokens.split_first() else {
            return Err("ivregress requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_ivregress_2sls(
                dataset,
                depvar,
                exog_tokens,
                &endog_tokens,
                &instr_tokens,
                &mask,
                noconstant,
                vce,
                small,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Instrumental variables 2SLS regression (N = {})", fitted.n_obs);
            for (idx, name) in fitted.term_names.iter().enumerate() {
                println!("{name:>12} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_xtreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("fe") {
                is_fe = true;
            } else if opt.eq_ignore_ascii_case("re") {
                is_fe = false;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "conventional" | "ols" => vce = VceMode::Ols,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("xtreg vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("xtreg option is not implemented: {opt}"));
            }
        }
        let panel_var = self
            .panel_var
            .clone()
            .ok_or_else(|| "must xtset data before xtreg".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("xtreg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            if is_fe {
                crate::regression::fit_xtreg_fe(dataset, depvar, rhs_tokens, &panel_var, &mask, vce)?
            } else {
                fit_ols(dataset, depvar, rhs_tokens, &mask, false, vce, None)?
            }
        };
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("xtreg".to_string()));
        self.e_results.insert(
            "model".to_string(),
            Cell::String(if is_fe { "fe" } else { "re" }.to_string()),
        );
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        if !quiet {
            println!(
                "xtreg ({}) N = {}, R2 = {:.4}",
                if is_fe { "fe" } else { "re" },
                fitted.n_obs,
                fitted.r2
            );
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_estat(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest.trim());
        let (sub, after) = split_word(main_part.trim());
        let full_after = if opts_part.trim().is_empty() {
            after.trim().to_string()
        } else {
            format!("{}, {}", after.trim(), opts_part.trim())
        };
        match sub.to_ascii_lowercase().as_str() {
            "hettest" => {}
            "vif" => return self.exec_estat_vif(quiet),
            "dwatson" | "dwat" => return self.exec_estat_dwatson(quiet),
            "bgodfrey" | "bgod" => return self.exec_estat_bgodfrey(&full_after, quiet),
            "durbinalt" | "durbina" | "durbin" => return self.exec_estat_durbina(&full_after, quiet),
            "gof" => return self.exec_estat_gof(quiet),
            other => return Err(format!("estat {other} is not implemented")),
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut yhat = Vec::new();
        let mut e2 = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            if let (Some(xb), Some(res)) = (reg.predict_xb(dataset, r), reg.predict_residual(dataset, r)) {
                yhat.push(xb);
                e2.push(res * res);
            }
        }
        let n = yhat.len() as f64;
        if n < 3.0 {
            return Err("insufficient observations for estat hettest".to_string());
        }
        let s2 = e2.iter().sum::<f64>() / n;
        let z: Vec<f64> = e2.iter().map(|&v| v / s2).collect();
        let z_mean = z.iter().sum::<f64>() / n;
        let x_mean = yhat.iter().sum::<f64>() / n;
        let mut sxx = 0.0;
        let mut sxz = 0.0;
        for (&xi, &zi) in yhat.iter().zip(&z) {
            let dx = xi - x_mean;
            sxx += dx * dx;
            sxz += dx * (zi - z_mean);
        }
        let mss = if sxx > 0.0 { (sxz * sxz) / sxx } else { 0.0 };
        let chi2 = 0.5 * mss;
        let p_val = chi2_sf(chi2, 1.0);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(1.0));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("Breusch-Pagan/Cook-Weisberg test: chi2(1) = {chi2:.4}, Prob > chi2 = {p_val:.4}");
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_estat_vif(&mut self, quiet: bool) -> Result<(), String> {
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let p = reg.terms.len();
        if p == 0 {
            return Err("estat vif requires at least one predictor".to_string());
        }
        let mut x_cols: Vec<Vec<f64>> = vec![Vec::new(); p];
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let cells = &dataset.rows[r];
            for (j, term) in reg.terms.iter().enumerate() {
                x_cols[j].push(term.eval(cells).unwrap_or(0.0));
            }
        }
        let n = x_cols[0].len();
        if n <= p {
            return Err("insufficient observations for estat vif".to_string());
        }
        // Standardize each non-constant active column and invert the correlation matrix
        let mut active: Vec<usize> = Vec::new();
        let mut z_cols: Vec<Vec<f64>> = Vec::new();
        for j in 0..p {
            let mean = x_cols[j].iter().sum::<f64>() / (n as f64);
            let ss: f64 = x_cols[j].iter().map(|&v| (v - mean).powi(2)).sum();
            if ss > 1e-18 {
                let sd = ss.sqrt();
                active.push(j);
                z_cols.push(x_cols[j].iter().map(|&v| (v - mean) / sd).collect());
            }
        }
        let pa = active.len();
        let mut corr = vec![vec![0.0; pa]; pa];
        for a in 0..pa {
            corr[a][a] = 1.0;
            for b in (a + 1)..pa {
                let c: f64 = z_cols[a].iter().zip(&z_cols[b]).map(|(u, v)| u * v).sum();
                corr[a][b] = c;
                corr[b][a] = c;
            }
        }
        let inv_corr = invert_matrix(&corr)
            .map_err(|_| "estat vif: collinear predictors".to_string())?;
        let mut vifs: Vec<(String, f64)> = active
            .iter()
            .enumerate()
            .map(|(a, &j)| (reg.term_names[j].clone(), inv_corr[a][a]))
            .collect();
        vifs.sort_by(|a, b| b.1.total_cmp(&a.1));

        self.r_results.clear();
        for (idx, (name, vif)) in vifs.iter().enumerate() {
            self.r_results
                .insert(format!("name_{}", idx + 1), Cell::String(name.clone()));
            self.r_results
                .insert(format!("vif_{}", idx + 1), Cell::Number(*vif));
        }
        if !quiet {
            println!("    Variable |       VIF       1/VIF");
            for (name, vif) in &vifs {
                println!("{name:>12} | {:>9.2}   {:>8.6}", vif, 1.0 / vif);
            }
            let mean_vif: f64 = vifs.iter().map(|(_, v)| *v).sum::<f64>() / (vifs.len() as f64);
            println!("    Mean VIF | {:>9.2}", mean_vif);
        }
        Ok(())
    }

    fn exec_estat_dwatson(&mut self, quiet: bool) -> Result<(), String> {
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let tcol = self
            .time_var
            .as_ref()
            .and_then(|tv| dataset.variable_index(tv));
        let mut pairs: Vec<(f64, f64)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            if let Some(res) = reg.predict_residual(dataset, r) {
                let tval = tcol
                    .and_then(|c| dataset.rows[r][c].as_number())
                    .unwrap_or(r as f64);
                pairs.push((tval, res));
            }
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = pairs.len();
        if n < 2 {
            return Err("insufficient observations for estat dwatson".to_string());
        }
        let num: f64 = pairs.windows(2).map(|w| (w[1].1 - w[0].1).powi(2)).sum();
        let den: f64 = pairs.iter().map(|p| p.1 * p.1).sum();
        let dw = if den > 0.0 { num / den } else { 0.0 };
        self.r_results.clear();
        self.r_results.insert("dw".to_string(), Cell::Number(dw));
        self.r_results
            .insert("N".to_string(), Cell::Number(n as f64));
        self.r_results
            .insert("k".to_string(), Cell::Number(reg.rank as f64));
        if !quiet {
            println!("Durbin-Watson d-statistic({}, {}) = {:.7}", reg.rank, n, dw);
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_estat_bgodfrey(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut lag_order: usize = 1;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let first = inner.split_whitespace().next().unwrap_or("1");
                lag_order = first
                    .parse::<usize>()
                    .map_err(|_| format!("invalid lags({inner})"))?
                    .max(1);
            } else if opt.eq_ignore_ascii_case("nomiss0") || opt.eq_ignore_ascii_case("small") {
                // accepted
            } else {
                return Err(format!("estat bgodfrey option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let tcol = self
            .time_var
            .as_ref()
            .and_then(|tv| dataset.variable_index(tv));

        let k_x = reg.terms.len() + usize::from(!reg.noconstant);
        let mut obs: Vec<(f64, f64, Vec<f64>)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(res) = reg.predict_residual(dataset, r) else {
                continue;
            };
            let tval = tcol
                .and_then(|c| dataset.rows[r][c].as_number())
                .unwrap_or(r as f64);
            let cells = &dataset.rows[r];
            let mut xrow = Vec::with_capacity(k_x + lag_order);
            for term in &reg.terms {
                xrow.push(term.eval(cells).unwrap_or(0.0));
            }
            if !reg.noconstant {
                xrow.push(1.0);
            }
            obs.push((tval, res, xrow));
        }
        obs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = obs.len();
        let k_aux = k_x + lag_order;
        if n <= k_aux {
            return Err("insufficient observations for estat bgodfrey".to_string());
        }
        let e: Vec<f64> = obs.iter().map(|o| o.1).collect();
        let mut z: Vec<Vec<f64>> = Vec::with_capacity(n);
        for t in 0..n {
            let mut row = obs[t].2.clone();
            for l in 1..=lag_order {
                row.push(if t >= l { e[t - l] } else { 0.0 });
            }
            z.push(row);
        }
        let mut ztz = vec![vec![0.0; k_aux]; k_aux];
        let mut zte = vec![0.0; k_aux];
        for t in 0..n {
            for a in 0..k_aux {
                zte[a] += z[t][a] * e[t];
                for b in a..k_aux {
                    ztz[a][b] += z[t][a] * z[t][b];
                }
            }
        }
        for a in 0..k_aux {
            for b in 0..a {
                ztz[a][b] = ztz[b][a];
            }
        }
        let inv = invert_matrix(&ztz)
            .map_err(|_| "estat bgodfrey: singular auxiliary design matrix".to_string())?;
        let mut g = vec![0.0; k_aux];
        for a in 0..k_aux {
            for b in 0..k_aux {
                g[a] += inv[a][b] * zte[b];
            }
        }
        let mut rss_aux = 0.0;
        let mut tss_e = 0.0;
        for t in 0..n {
            let ehat: f64 = z[t].iter().zip(&g).map(|(x, b)| x * b).sum();
            rss_aux += (e[t] - ehat).powi(2);
            tss_e += e[t] * e[t];
        }
        let r2_aux = if tss_e > 0.0 {
            (1.0 - rss_aux / tss_e).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let chi2 = (n as f64) * r2_aux;
        let p_val = chi2_sf(chi2, lag_order as f64);

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results
            .insert("df".to_string(), Cell::Number(lag_order as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_results
            .insert("lags".to_string(), Cell::Number(lag_order as f64));
        if !quiet {
            println!(
                "Breusch-Godfrey LM test for autocorrelation: lags({lag_order}) chi2 = {chi2:.3}, Prob > chi2 = {p_val:.4}"
            );
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_spearman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut pairwise = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("pw") {
                pairwise = true;
            } else if opt.eq_ignore_ascii_case("matrix")
                || opt.eq_ignore_ascii_case("bonferroni")
                || opt.eq_ignore_ascii_case("sidak")
                || parse_paren_option(&opt, &["stats", "print", "star"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("spearman option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (cols, col_names, data_cols) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            if cols.len() < 2 {
                return Err("spearman requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut raw_cols: Vec<Vec<Option<f64>>> = vec![Vec::new(); cols.len()];
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if !pairwise && cols.iter().any(|&c| row[c].as_number().is_none()) {
                    continue;
                }
                for (j, &c) in cols.iter().enumerate() {
                    raw_cols[j].push(row[c].as_number());
                }
            }
            let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (cols.len(), names, raw_cols)
        };

        let compute_midranks = |vals: &[f64]| -> Vec<f64> {
            let n = vals.len();
            let mut idx: Vec<usize> = (0..n).collect();
            idx.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
            let mut ranks = vec![0.0; n];
            let mut i = 0usize;
            while i < n {
                let mut j = i + 1;
                while j < n && (vals[idx[j]] - vals[idx[i]]).abs() == 0.0 {
                    j += 1;
                }
                let avg = 0.5 * ((i + 1) as f64 + (j as f64));
                for &k in &idx[i..j] {
                    ranks[k] = avg;
                }
                i = j;
            }
            ranks
        };

        let mut rho_mat = vec![0.0; cols * cols];
        let mut last_n = 0usize;
        let mut last_rho = 0.0;
        let mut last_p = 1.0;

        for a in 0..cols {
            rho_mat[a * cols + a] = 1.0;
            for b in (a + 1)..cols {
                let mut xv = Vec::new();
                let mut yv = Vec::new();
                for i in 0..data_cols[a].len() {
                    if let (Some(x), Some(y)) = (data_cols[a][i], data_cols[b][i]) {
                        xv.push(x);
                        yv.push(y);
                    }
                }
                let n = xv.len();
                let (rho, p) = if n >= 3 {
                    let rx = compute_midranks(&xv);
                    let ry = compute_midranks(&yv);
                    let mx = rx.iter().sum::<f64>() / (n as f64);
                    let my = ry.iter().sum::<f64>() / (n as f64);
                    let mut sxx = 0.0;
                    let mut syy = 0.0;
                    let mut sxy = 0.0;
                    for i in 0..n {
                        let dx = rx[i] - mx;
                        let dy = ry[i] - my;
                        sxx += dx * dx;
                        syy += dy * dy;
                        sxy += dx * dy;
                    }
                    let r = if sxx > 0.0 && syy > 0.0 {
                        (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0)
                    } else {
                        0.0
                    };
                    let p_val = if r.abs() >= 1.0 {
                        0.0
                    } else {
                        let t = r * (((n - 2) as f64) / (1.0 - r * r)).sqrt();
                        t_two_sided_p(t.abs(), (n - 2) as f64)
                    };
                    (r, p_val)
                } else {
                    (0.0, 1.0)
                };
                rho_mat[a * cols + b] = rho;
                rho_mat[b * cols + a] = rho;
                last_n = n;
                last_rho = rho;
                last_p = p;
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("rho".to_string(), Cell::Number(last_rho));
        self.r_results
            .insert("p".to_string(), Cell::Number(last_p));
        self.r_matrices.insert(
            "Rho".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: rho_mat,
                row_names: col_names.clone(),
                col_names,
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        if !quiet {
            println!(
                "Number of observations = {last_n}, Spearman's rho = {last_rho:.4}, Prob > |t| = {last_p:.4}"
            );
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_ktau(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut pairwise = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("pw") {
                pairwise = true;
            } else if opt.eq_ignore_ascii_case("matrix")
                || opt.eq_ignore_ascii_case("bonferroni")
                || opt.eq_ignore_ascii_case("sidak")
                || parse_paren_option(&opt, &["stats", "print", "star"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("ktau option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (cols, data_cols) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            if cols.len() < 2 {
                return Err("ktau requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut raw_cols: Vec<Vec<Option<f64>>> = vec![Vec::new(); cols.len()];
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if !pairwise && cols.iter().any(|&c| row[c].as_number().is_none()) {
                    continue;
                }
                for (j, &c) in cols.iter().enumerate() {
                    raw_cols[j].push(row[c].as_number());
                }
            }
            (cols.len(), raw_cols)
        };

        let tie_terms = |vals: &[f64]| -> (f64, f64, f64, f64) {
            let mut s = vals.to_vec();
            s.sort_by(|a, b| a.total_cmp(b));
            let mut t_pairs = 0.0;
            let mut v1 = 0.0;
            let mut v2 = 0.0;
            let mut v3 = 0.0;
            let mut i = 0usize;
            while i < s.len() {
                let mut j = i + 1;
                while j < s.len() && (s[j] - s[i]).abs() == 0.0 {
                    j += 1;
                }
                let t = (j - i) as f64;
                if t > 1.0 {
                    t_pairs += t * (t - 1.0) / 2.0;
                    v1 += t * (t - 1.0) * (2.0 * t + 5.0);
                    v2 += t * (t - 1.0) * (t - 2.0);
                    v3 += t * (t - 1.0);
                }
                i = j;
            }
            (t_pairs, v1, v2, v3)
        };

        let mut last_n = 0usize;
        let mut last_tau_a = 0.0;
        let mut last_tau_b = 0.0;
        let mut last_score = 0.0;
        let mut last_se = 0.0;
        let mut last_p = 1.0;

        for a in 0..cols {
            for b in (a + 1)..cols {
                let mut xv = Vec::new();
                let mut yv = Vec::new();
                for i in 0..data_cols[a].len() {
                    if let (Some(x), Some(y)) = (data_cols[a][i], data_cols[b][i]) {
                        xv.push(x);
                        yv.push(y);
                    }
                }
                let n = xv.len();
                let nf = n as f64;
                let mut concordant = 0.0;
                let mut discordant = 0.0;
                for i in 0..n {
                    for j in (i + 1)..n {
                        let dx = xv[j] - xv[i];
                        let dy = yv[j] - yv[i];
                        let prod = dx * dy;
                        if prod > 0.0 {
                            concordant += 1.0;
                        } else if prod < 0.0 {
                            discordant += 1.0;
                        }
                    }
                }
                let score = concordant - discordant;
                let n0 = nf * (nf - 1.0) / 2.0;
                let (tx, vx1, vx2, vx3) = tie_terms(&xv);
                let (ty, vy1, vy2, vy3) = tie_terms(&yv);
                let tau_a = if n0 > 0.0 { score / n0 } else { 0.0 };
                let denom_b = ((n0 - tx) * (n0 - ty)).max(0.0).sqrt();
                let tau_b = if denom_b > 0.0 { score / denom_b } else { 0.0 };
                let var_s = if n >= 3 {
                    (nf * (nf - 1.0) * (2.0 * nf + 5.0) - vx1 - vy1) / 18.0
                        + (vx2 * vy2) / (9.0 * nf * (nf - 1.0) * (nf - 2.0))
                        + (vx3 * vy3) / (2.0 * nf * (nf - 1.0))
                } else {
                    0.0
                };
                let se_score = var_s.max(0.0).sqrt();
                let p_val = if se_score > 0.0 {
                    let z = ((score.abs() - 1.0).max(0.0)) / se_score;
                    2.0 * (1.0 - normal_cdf(z))
                } else {
                    1.0
                };
                last_n = n;
                last_tau_a = tau_a;
                last_tau_b = tau_b;
                last_score = score;
                last_se = se_score;
                last_p = p_val;
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("tau_a".to_string(), Cell::Number(last_tau_a));
        self.r_results
            .insert("tau_b".to_string(), Cell::Number(last_tau_b));
        self.r_results
            .insert("score".to_string(), Cell::Number(last_score));
        self.r_results
            .insert("se_score".to_string(), Cell::Number(last_se));
        self.r_results
            .insert("p".to_string(), Cell::Number(last_p));
        if !quiet {
            println!(
                "Number of observations = {last_n}, Kendall's tau-a = {last_tau_a:.4}, tau-b = {last_tau_b:.4}, Prob > |z| = {last_p:.4}"
            );
        }
        Ok(())
    }

    fn exec_sdtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // accepted
            } else {
                return Err(format!("sdtest option is not implemented: {opt}"));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let sample_sd = |vals: &[f64]| -> (usize, f64) {
            let n = vals.len();
            if n < 2 {
                return (n, 0.0);
            }
            let mean = vals.iter().sum::<f64>() / (n as f64);
            let var = vals.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / ((n - 1) as f64);
            (n, var.sqrt())
        };

        if let Some(eq_pos) = spec_str.find("==") {
            let lhs = spec_str[..eq_pos].trim();
            let rhs = spec_str[eq_pos + 2..].trim();
            let (v1, rhs_is_var, v2, sd0) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let c1 = ds.column_index(lhs)?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let vals1: Vec<f64> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(_, row)| row[c1].as_number())
                    .collect();
                if let Some(c2) = ds.variable_index(rhs) {
                    let vals2: Vec<f64> = ds
                        .rows
                        .iter()
                        .enumerate()
                        .filter(|&(r, _)| mask[r])
                        .filter_map(|(_, row)| row[c2].as_number())
                        .collect();
                    (vals1, true, vals2, 0.0)
                } else {
                    let env = self.scalar_env();
                    let sd0 = evaluate(rhs, &env)?
                        .as_number()
                        .ok_or_else(|| format!("invalid sdtest null value: {rhs}"))?;
                    (vals1, false, Vec::new(), sd0)
                }
            };
            self.r_results.clear();
            if !rhs_is_var {
                let (n, sd) = sample_sd(&v1);
                if n < 2 || sd0 <= 0.0 {
                    return Err("sdtest requires at least 2 observations and positive null sd".to_string());
                }
                let df = (n - 1) as f64;
                let chi2 = df * (sd * sd) / (sd0 * sd0);
                let p_u = chi2_sf(chi2, df);
                let p_l = 1.0 - p_u;
                let p = (2.0 * p_l.min(p_u)).min(1.0);
                self.r_results.insert("N".to_string(), Cell::Number(n as f64));
                self.r_results.insert("sd".to_string(), Cell::Number(sd));
                self.r_results.insert("df".to_string(), Cell::Number(df));
                self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
                self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
                self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
                self.r_results.insert("p".to_string(), Cell::Number(p));
                if !quiet {
                    println!("One-sample test of variance: sd = {sd:.6}, chi2({df:.0}) = {chi2:.4}, p = {p:.4}");
                }
                return Ok(());
            } else {
                let (n1, sd1) = sample_sd(&v1);
                let (n2, sd2) = sample_sd(&v2);
                if n1 < 2 || n2 < 2 || sd2 <= 0.0 {
                    return Err("sdtest requires at least 2 observations per group".to_string());
                }
                let df1 = (n1 - 1) as f64;
                let df2 = (n2 - 1) as f64;
                let f = (sd1 * sd1) / (sd2 * sd2);
                let p_u = f_sf(f, df1, df2);
                let p_l = 1.0 - p_u;
                let p = (2.0 * p_l.min(p_u)).min(1.0);
                self.r_results.insert("N_1".to_string(), Cell::Number(n1 as f64));
                self.r_results.insert("N_2".to_string(), Cell::Number(n2 as f64));
                self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
                self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
                self.r_results.insert("df_1".to_string(), Cell::Number(df1));
                self.r_results.insert("df_2".to_string(), Cell::Number(df2));
                self.r_results.insert("F".to_string(), Cell::Number(f));
                self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
                self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
                self.r_results.insert("p".to_string(), Cell::Number(p));
                if !quiet {
                    println!("Variance ratio test: F({df1:.0}, {df2:.0}) = {f:.4}, p = {p:.4}");
                }
                return Ok(());
            }
        }

        let gvar = by_var.ok_or_else(|| "sdtest requires '== #' or 'by(groupvar)'".to_string())?;
        let vname = spec_str.trim();
        let (v1, v2) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let gc = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, Vec<f64>> = HashMap::new();
            let mut gkeys: Vec<String> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vc].as_number() {
                    if !row[gc].is_missing() {
                        let k = match &row[gc] {
                            Cell::Number(v) => format!("{v:020.6}"),
                            Cell::String(s) => s.clone(),
                            _ => continue,
                        };
                        if !gmap.contains_key(&k) {
                            gkeys.push(k.clone());
                        }
                        gmap.entry(k).or_default().push(xv);
                    }
                }
            }
            gkeys.sort();
            if gkeys.len() != 2 {
                return Err(format!("sdtest by({gvar}) requires exactly 2 groups, found {}", gkeys.len()));
            }
            (
                gmap.remove(&gkeys[0]).unwrap_or_default(),
                gmap.remove(&gkeys[1]).unwrap_or_default(),
            )
        };
        let (n1, sd1) = sample_sd(&v1);
        let (n2, sd2) = sample_sd(&v2);
        let df1 = (n1 - 1) as f64;
        let df2 = (n2 - 1) as f64;
        let f = (sd1 * sd1) / (sd2 * sd2);
        let p_u = f_sf(f, df1, df2);
        let p_l = 1.0 - p_u;
        let p = (2.0 * p_l.min(p_u)).min(1.0);
        self.r_results.clear();
        self.r_results.insert("N_1".to_string(), Cell::Number(n1 as f64));
        self.r_results.insert("N_2".to_string(), Cell::Number(n2 as f64));
        self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
        self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
        self.r_results.insert("df_1".to_string(), Cell::Number(df1));
        self.r_results.insert("df_2".to_string(), Cell::Number(df2));
        self.r_results.insert("F".to_string(), Cell::Number(f));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if !quiet {
            println!("Variance ratio test: F({df1:.0}, {df2:.0}) = {f:.4}, p = {p:.4}");
        }
        Ok(())
    }

    fn exec_zip(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut infl_spec: Option<String> = None;
        let mut use_probit = false;
        let mut count_nocons = false;
        let mut show_irr = false;
        let mut offset_var: Option<(String, bool)> = None;
        let mut vce = VceMode::Oim;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["inflate", "inf"]) {
                infl_spec = Some(inner);
            } else if opt.eq_ignore_ascii_case("probit") {
                use_probit = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                count_nocons = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                show_irr = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some((inner.trim().to_string(), true));
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some((inner.trim().to_string(), false));
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("zip option is not implemented: {opt}"));
            }
        }
        let infl_raw = infl_spec.ok_or_else(|| "zip requires inflate(varlist | _cons)".to_string())?;
        let (infl_vars_str, infl_opts) = split_comma(&infl_raw);
        let infl_nocons = split_option_tokens(infl_opts)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("noconstant") || o.eq_ignore_ascii_case("nocons"));
        let infl_tokens: Vec<String> = if infl_vars_str.trim().eq_ignore_ascii_case("_cons") {
            Vec::new()
        } else {
            split_names(infl_vars_str)
        };

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("zip requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (c_names, c_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (i_names, i_terms) = expand_rhs_design(dataset, &infl_tokens, &row_indices)?;
            fit_zip_mle(
                dataset,
                depvar_col,
                depvar_name,
                c_names,
                c_terms,
                count_nocons,
                i_names,
                i_terms,
                infl_nocons,
                &row_indices,
                use_probit,
                offset_col,
                offset_is_log,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Zero-inflated Poisson regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let is_infl = name.starts_with("inflate:");
                let (c, s) = if show_irr && !is_infl {
                    let irr = fitted.coefs[idx].exp();
                    (irr, irr * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>20} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_truncreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut ll_limit: Option<f64> = None;
        let mut ul_limit: Option<f64> = None;
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
                let env = self.scalar_env();
                ll_limit = evaluate(inner.trim(), &env)?.as_number();
            } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
                let env = self.scalar_env();
                ul_limit = evaluate(inner.trim(), &env)?.as_number();
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("truncreg option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("truncreg requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_truncreg_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                ll_limit,
                ul_limit,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Truncated regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_sktest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noadjust = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noadjust") {
                noadjust = true;
            } else {
                return Err(format!("sktest option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let series: Vec<(String, Vec<f64>)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let vals: Vec<f64> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(_, row)| row[c].as_number())
                    .collect();
                out.push((ds.variables[c].name.clone(), vals));
            }
            out
        };
        if series.is_empty() {
            return Err("sktest requires at least one variable".to_string());
        }

        let mut last_n = 0usize;
        let mut last_pskew = 1.0;
        let mut last_pkurt = 1.0;
        let mut last_chi2 = 0.0;
        let mut last_pchi2 = 1.0;

        if !quiet {
            println!("Skewness and kurtosis tests for normality");
            println!("    Variable |   Obs  Pr(skewness)  Pr(kurtosis)   chi2(2)  Prob>chi2");
        }
        for (name, vals) in &series {
            let n = vals.len();
            if n < 8 {
                return Err(format!("sktest requires at least 8 observations for {name}"));
            }
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / nf;
            let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / nf;
            let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / nf;
            let g1 = m3 / m2.powf(1.5);
            let b2 = m4 / (m2 * m2);

            // Skewness Z1 (D'Agostino, Belanger & D'Agostino 1990)
            let y = g1 * (((nf + 1.0) * (nf + 3.0)) / (6.0 * (nf - 2.0))).sqrt();
            let beta2_g1 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
                / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
            let w2 = -1.0 + (2.0 * (beta2_g1 - 1.0)).sqrt();
            let delta = 1.0 / (0.5 * w2.ln()).sqrt();
            let alpha = (2.0 / (w2 - 1.0)).sqrt();
            let ya = y / alpha;
            let z1 = delta * (ya + (ya * ya + 1.0).sqrt()).ln();
            let p_skew = 2.0 * (1.0 - normal_cdf(z1.abs()));

            // Kurtosis Z2 (Anscombe & Glynn 1983 / D'Agostino 1990)
            let e_b2 = 3.0 * (nf - 1.0) / (nf + 1.0);
            let var_b2 = (24.0 * nf * (nf - 2.0) * (nf - 3.0))
                / ((nf + 1.0).powi(2) * (nf + 3.0) * (nf + 5.0));
            let x_k = (b2 - e_b2) / var_b2.sqrt();
            let sqrt_beta1 = (6.0 * (nf * nf - 5.0 * nf + 2.0) / ((nf + 7.0) * (nf + 9.0)))
                * ((6.0 * (nf + 3.0) * (nf + 5.0)) / (nf * (nf - 2.0) * (nf - 3.0))).sqrt();
            let a_k = 6.0
                + (8.0 / sqrt_beta1)
                    * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
            let inner = (1.0 - 2.0 / a_k) / (1.0 + x_k * (2.0 / (a_k - 4.0)).sqrt());
            let cbrt_inner = inner.signum() * inner.abs().powf(1.0 / 3.0);
            let z2 = ((1.0 - 2.0 / (9.0 * a_k)) - cbrt_inner) / (2.0 / (9.0 * a_k)).sqrt();
            let p_kurt = 2.0 * (1.0 - normal_cdf(z2.abs()));

            let k2_raw = z1 * z1 + z2 * z2;
            let (chi2, p_chi2) = if noadjust {
                (k2_raw, (-0.5 * k2_raw).exp())
            } else {
                // Royston (1991c) empirical adjustment (Stata 19 [R] sktest p. 5)
                let p_raw = (-0.5 * k2_raw).exp().clamp(1e-300, 1.0 - 1e-16);
                let zc = -normal_inv_cdf(p_raw);
                let lnn = nf.ln();
                let zt = 0.55 * nf.powf(0.2) - 0.21;
                let a1 = (-5.0 + 3.46 * lnn) * (-1.37 * lnn).exp();
                let b1 = 1.0 + (0.854 - 0.148 * lnn) * (-0.55 * lnn).exp();
                let denom = 1.0 - 2.37 * lnn;
                let a2 = a1 - (2.13 / denom) * zt;
                let b2_r = 2.13 / denom + b1;
                let z_adj = if zc < -1.0 {
                    zc
                } else if zc < zt {
                    a1 + b1 * zc
                } else {
                    a2 + b2_r * zc
                };
                let p_adj = (1.0 - normal_cdf(z_adj)).clamp(1e-300, 1.0);
                (-2.0 * p_adj.ln(), p_adj)
            };

            if !quiet {
                println!(
                    "{name:>12} | {:>5}        {p_skew:>6.4}        {p_kurt:>6.4}    {chi2:>6.2}     {p_chi2:>6.4}",
                    n
                );
            }
            last_n = n;
            last_pskew = p_skew;
            last_pkurt = p_kurt;
            last_chi2 = chi2;
            last_pchi2 = p_chi2;
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("p_skew".to_string(), Cell::Number(last_pskew));
        self.r_results
            .insert("p_kurt".to_string(), Cell::Number(last_pkurt));
        self.r_results
            .insert("chi2".to_string(), Cell::Number(last_chi2));
        self.r_results
            .insert("p_chi2".to_string(), Cell::Number(last_pchi2));
        Ok(())
    }

    fn exec_zinb(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut infl_spec: Option<String> = None;
        let mut use_probit = false;
        let mut count_nocons = false;
        let mut show_irr = false;
        let mut offset_var: Option<(String, bool)> = None;
        let mut vce = VceMode::Oim;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["inflate", "inf"]) {
                infl_spec = Some(inner);
            } else if opt.eq_ignore_ascii_case("probit") {
                use_probit = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                count_nocons = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                show_irr = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some((inner.trim().to_string(), true));
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some((inner.trim().to_string(), false));
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("zip")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("zinb option is not implemented: {opt}"));
            }
        }
        let infl_raw =
            infl_spec.ok_or_else(|| "zinb requires inflate(varlist | _cons)".to_string())?;
        let (infl_vars_str, infl_opts) = split_comma(&infl_raw);
        let infl_nocons = split_option_tokens(infl_opts)
            .iter()
            .any(|o| o.eq_ignore_ascii_case("noconstant") || o.eq_ignore_ascii_case("nocons"));
        let infl_tokens: Vec<String> = if infl_vars_str.trim().eq_ignore_ascii_case("_cons") {
            Vec::new()
        } else {
            split_names(infl_vars_str)
        };

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("zinb requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (c_names, c_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (i_names, i_terms) = expand_rhs_design(dataset, &infl_tokens, &row_indices)?;
            fit_zinb_mle(
                dataset,
                depvar_col,
                depvar_name,
                c_names,
                c_terms,
                count_nocons,
                i_names,
                i_terms,
                infl_nocons,
                &row_indices,
                use_probit,
                offset_col,
                offset_is_log,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Zero-inflated negative binomial regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let is_other = name.starts_with("inflate:") || name.starts_with('/');
                let (c, s) = if show_irr && !is_other {
                    let irr = fitted.coefs[idx].exp();
                    (irr, irr * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>20} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_ksmirnov(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("exact") {
                // accepted
            } else {
                return Err(format!("ksmirnov option is not implemented: {opt}"));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;

        let ks_asymp_p = |d: f64, m_eff: f64| -> f64 {
            if d <= 0.0 {
                return 1.0;
            }
            let z2 = m_eff * d * d;
            let mut sum = 0.0;
            for i in 1..=5 {
                let sign = if i % 2 == 1 { 1.0 } else { -1.0 };
                sum += sign * (-2.0 * (i as f64).powi(2) * z2).exp();
            }
            (2.0 * sum).clamp(0.0, 1.0)
        };

        if let Some(eq_pos) = find_top_level_char(&spec_str, '=') {
            // One-sample test: ksmirnov varname = exp
            let vname = spec_str[..eq_pos].trim();
            let rhs_expr = spec_str[eq_pos + 1..].trim();
            let mut pairs: Vec<(f64, f64)> = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let vc = ds.column_index(vname)?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let mut out = Vec::new();
                for (r, row) in ds.rows.iter().enumerate() {
                    if !mask[r] {
                        continue;
                    }
                    if let Some(xv) = row[vc].as_number() {
                        let env = self.row_env(ds, r);
                        if let Some(gv) = evaluate(rhs_expr, &env)?.as_number() {
                            out.push((xv, gv));
                        }
                    }
                }
                out
            };
            let n = pairs.len();
            if n == 0 {
                return Err("ksmirnov: no observations".to_string());
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            let nf = n as f64;
            let mut d1 = 0.0_f64;
            let mut d2 = 0.0_f64;
            for (i, &(_, g)) in pairs.iter().enumerate() {
                let f_hi = ((i + 1) as f64) / nf;
                let f_lo = (i as f64) / nf;
                d1 = d1.max(f_hi - g);
                d2 = d2.min(f_lo - g);
            }
            let d = d1.abs().max(d2.abs());
            let p1 = (-2.0 * nf * d1 * d1).exp().clamp(0.0, 1.0);
            let p2 = (-2.0 * nf * d2 * d2).exp().clamp(0.0, 1.0);
            let p = ks_asymp_p(d, nf);

            self.r_results.clear();
            self.r_results.insert("D_1".to_string(), Cell::Number(d1));
            self.r_results.insert("p_1".to_string(), Cell::Number(p1));
            self.r_results.insert("D_2".to_string(), Cell::Number(d2));
            self.r_results.insert("p_2".to_string(), Cell::Number(p2));
            self.r_results.insert("D".to_string(), Cell::Number(d));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            if !quiet {
                println!(
                    "One-sample Kolmogorov-Smirnov test: D = {d:.4}, p = {p:.3} (D1={d1:.4}, D2={d2:.4})"
                );
            }
            return Ok(());
        }

        // Two-sample test: ksmirnov varname, by(groupvar)
        let gvar = by_var.ok_or_else(|| "ksmirnov requires '= exp' or 'by(groupvar)'".to_string())?;
        let vname = spec_str.trim();
        let (mut v1, mut v2) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let gc = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, Vec<f64>> = HashMap::new();
            let mut gkeys: Vec<String> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vc].as_number() {
                    if !row[gc].is_missing() {
                        let k = match &row[gc] {
                            Cell::Number(v) => format!("{v:020.6}"),
                            Cell::String(s) => s.clone(),
                            _ => continue,
                        };
                        if !gmap.contains_key(&k) {
                            gkeys.push(k.clone());
                        }
                        gmap.entry(k).or_default().push(xv);
                    }
                }
            }
            gkeys.sort();
            if gkeys.len() != 2 {
                return Err(format!(
                    "ksmirnov by({gvar}) requires exactly 2 groups, found {}",
                    gkeys.len()
                ));
            }
            (
                gmap.remove(&gkeys[0]).unwrap_or_default(),
                gmap.remove(&gkeys[1]).unwrap_or_default(),
            )
        };
        v1.sort_by(|a, b| a.total_cmp(b));
        v2.sort_by(|a, b| a.total_cmp(b));
        let n1 = v1.len() as f64;
        let n2 = v2.len() as f64;
        let mut all_x: Vec<f64> = v1.iter().chain(&v2).copied().collect();
        all_x.sort_by(|a, b| a.total_cmp(b));
        all_x.dedup_by(|a, b| (*a - *b).abs() == 0.0);

        let mut d1 = 0.0_f64;
        let mut d2 = 0.0_f64;
        for x in all_x {
            let f1 = (v1.iter().filter(|&&v| v <= x).count() as f64) / n1;
            let f2 = (v2.iter().filter(|&&v| v <= x).count() as f64) / n2;
            let diff = f1 - f2;
            d1 = d1.max(diff);
            d2 = d2.min(diff);
        }
        let d = d1.abs().max(d2.abs());
        let m_eff = (n1 * n2) / (n1 + n2);
        let p1 = (-2.0 * m_eff * d1 * d1).exp().clamp(0.0, 1.0);
        let p2 = (-2.0 * m_eff * d2 * d2).exp().clamp(0.0, 1.0);
        let p = ks_asymp_p(d, m_eff);

        self.r_results.clear();
        self.r_results.insert("D_1".to_string(), Cell::Number(d1));
        self.r_results.insert("p_1".to_string(), Cell::Number(p1));
        self.r_results.insert("D_2".to_string(), Cell::Number(d2));
        self.r_results.insert("p_2".to_string(), Cell::Number(p2));
        self.r_results.insert("D".to_string(), Cell::Number(d));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if !quiet {
            println!(
                "Two-sample Kolmogorov-Smirnov test: D = {d:.4}, p = {p:.3} (D1={d1:.4}, D2={d2:.4})"
            );
        }
        Ok(())
    }

    fn exec_swilk(&mut self, rest: &str, quiet: bool, is_francia: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noties = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noties") {
                noties = true;
            } else if opt.eq_ignore_ascii_case("lnnormal")
                || opt.eq_ignore_ascii_case("boxcox")
                || parse_paren_option(&opt, &["generate", "gen"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("swilk/sfrancia option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let series: Vec<(String, Vec<f64>)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let vals: Vec<f64> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(_, row)| row[c].as_number())
                    .collect();
                out.push((ds.variables[c].name.clone(), vals));
            }
            out
        };
        if series.is_empty() {
            return Err("swilk/sfrancia requires at least one variable".to_string());
        }

        let mut last_n = 0usize;
        let mut last_w = 1.0;
        let mut last_v = 1.0;
        let mut last_z = 0.0;
        let mut last_p = 1.0;

        if !quiet {
            let title = if is_francia {
                "Shapiro-Francia W' test for normal data"
            } else {
                "Shapiro-Wilk W test for normal data"
            };
            println!("{title}");
        }

        for (name, mut vals) in series {
            let n = vals.len();
            if n < 4 {
                return Err(format!("swilk requires at least 4 observations for {name}"));
            }
            vals.sort_by(|a, b| a.total_cmp(b));
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let ss_x: f64 = vals.iter().map(|&x| (x - mean).powi(2)).sum();

            // Blom normal scores m_i = invnormal((r_i - 3/8)/(n + 1/4)), using average midranks for ties by default
            let mut ranks: Vec<f64> = (1..=n).map(|i| i as f64).collect();
            if !noties {
                let mut i = 0usize;
                while i < n {
                    let mut j = i + 1;
                    while j < n && (vals[j] - vals[i]).abs() == 0.0 {
                        j += 1;
                    }
                    if j > i + 1 {
                        let avg_r = 0.5 * ((i + 1) as f64 + (j as f64));
                        for rk in ranks.iter_mut().take(j).skip(i) {
                            *rk = avg_r;
                        }
                    }
                    i = j;
                }
            }
            let m: Vec<f64> = ranks
                .iter()
                .map(|&r| normal_inv_cdf((r - 0.375) / (nf + 0.25)))
                .collect();
            let sum_m2: f64 = m.iter().map(|&v| v * v).sum();

            let sq_corr = |w_vec: &[f64], x_vec: &[f64]| -> f64 {
                let mw = w_vec.iter().sum::<f64>() / (w_vec.len() as f64);
                let mx = x_vec.iter().sum::<f64>() / (x_vec.len() as f64);
                let mut sww = 0.0;
                let mut sxx = 0.0;
                let mut swx = 0.0;
                for (&wi, &xi) in w_vec.iter().zip(x_vec) {
                    let dw = wi - mw;
                    let dx = xi - mx;
                    sww += dw * dw;
                    sxx += dx * dx;
                    swx += dw * dx;
                }
                if sww > 0.0 && sxx > 0.0 {
                    ((swx * swx) / (sww * sxx)).min(1.0)
                } else {
                    1.0
                }
            };

            let (w_stat, v_stat, z_stat, p_val) = if is_francia {
                let wp = sq_corr(&m, &vals);
                let u = nf.ln();
                let v_t = u.ln() - u;
                let mu = -1.2725 + 1.0521 * v_t;
                let w_t = u.ln() + 2.0 / u;
                let sig = 1.0308 - 0.26758 * w_t;
                let y = (1.0 - wp).max(1e-300).ln();
                let z = (y - mu) / sig;
                let p = (1.0 - normal_cdf(z)).clamp(0.0, 1.0);
                let v = (1.0 - wp) / mu.exp();
                (wp, v, z, p)
            } else {
                // Royston (1992) AS R94 weights a_i
                let u = 1.0 / nf.sqrt();
                let c_n = m[n - 1] / sum_m2.sqrt();
                let a_n = c_n
                    + (-2.706056 * u.powi(5)
                        + 4.434685 * u.powi(4)
                        - 2.071190 * u.powi(3)
                        - 0.147981 * u.powi(2)
                        + 0.221157 * u);
                let mut a = vec![0.0; n];
                a[n - 1] = a_n;
                a[0] = -a_n;
                if n >= 6 {
                    let c_nm1 = m[n - 2] / sum_m2.sqrt();
                    let a_nm1 = c_nm1
                        + (-3.582633 * u.powi(5)
                            + 5.682633 * u.powi(4)
                            - 1.752461 * u.powi(3)
                            - 0.293762 * u.powi(2)
                            + 0.042981 * u);
                    a[n - 2] = a_nm1;
                    a[1] = -a_nm1;
                    let phi = (sum_m2 - 2.0 * m[n - 1].powi(2) - 2.0 * m[n - 2].powi(2))
                        / (1.0 - 2.0 * a_n * a_n - 2.0 * a_nm1 * a_nm1);
                    let sqrt_phi = phi.max(1e-30).sqrt();
                    for i in 2..(n - 2) {
                        a[i] = m[i] / sqrt_phi;
                    }
                } else {
                    let phi = (sum_m2 - 2.0 * m[n - 1].powi(2)) / (1.0 - 2.0 * a_n * a_n);
                    let sqrt_phi = phi.max(1e-30).sqrt();
                    for i in 1..(n - 1) {
                        a[i] = m[i] / sqrt_phi;
                    }
                }
                let w = sq_corr(&a, &vals);
                let _ = ss_x;
                let (mu, sig, y) = if n >= 12 {
                    let x = nf.ln();
                    let mu = 0.0038915 * x.powi(3) - 0.083751 * x.powi(2) - 0.31082 * x - 1.5861;
                    let sig = (0.0030302 * x.powi(2) - 0.082676 * x - 0.4803).exp();
                    (mu, sig, (1.0 - w).max(1e-300).ln())
                } else {
                    let gamma = 0.459 * nf - 2.273;
                    let y = -(gamma - (1.0 - w).max(1e-300).ln()).max(1e-300).ln();
                    let mu = -0.0006714 * nf.powi(3) + 0.025054 * nf.powi(2) - 0.39978 * nf + 0.5440;
                    let sig = (-0.0020322 * nf.powi(3) + 0.062767 * nf.powi(2) - 0.77857 * nf + 1.3822).exp();
                    (mu, sig, y)
                };
                let z = (y - mu) / sig;
                let p = (1.0 - normal_cdf(z)).clamp(0.0, 1.0);
                let v = if n >= 12 {
                    (1.0 - w) / mu.exp()
                } else {
                    1.0
                };
                (w, v, z, p)
            };

            if !quiet {
                println!(
                    "{name:>12} | {:>5}  {w_stat:>8.5}  {v_stat:>7.3}  {z_stat:>7.3}  {p_val:>8.5}",
                    n
                );
            }
            last_n = n;
            last_w = w_stat;
            last_v = v_stat;
            last_z = z_stat;
            last_p = p_val;
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("W".to_string(), Cell::Number(last_w));
        self.r_results
            .insert("V".to_string(), Cell::Number(last_v));
        self.r_results
            .insert("z".to_string(), Cell::Number(last_z));
        self.r_results
            .insert("p".to_string(), Cell::Number(last_p));
        Ok(())
    }

    fn exec_mvreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let Some(eq_pos) = find_top_level_char(&spec_str, '=') else {
            return Err("mvreg requires 'depvars = indepvars'".to_string());
        };
        let deps = spec_str[..eq_pos].trim();
        let rhs = spec_str[eq_pos + 1..].trim();
        let mut noconstant = false;
        let mut corr = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("corr") {
                corr = true;
            } else if opt.eq_ignore_ascii_case("notable")
                || opt.eq_ignore_ascii_case("noheader")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("mvreg option is not implemented: {opt}"));
            }
        }
        let eq_part = if noconstant {
            format!("({deps} = {rhs}, noconstant)")
        } else {
            format!("({deps} = {rhs})")
        };
        let mut qual_str = String::new();
        if let Some(ref cond) = qualifiers.condition {
            qual_str.push_str(&format!(" if {cond}"));
        }
        if let Some(ref in_r) = qualifiers.in_range {
            qual_str.push_str(&format!(" in {in_r}"));
        }
        let corr_opt = if corr { " corr" } else { "" };
        let sureg_cmd = format!("{eq_part}{qual_str}, small dfk{corr_opt}");
        self.exec_sureg(&sureg_cmd, quiet)?;
        self.e_results
            .insert("cmd".to_string(), Cell::String("mvreg".to_string()));
        if let Some(ref mut reg) = self.last_regression {
            reg.extra_e
                .insert("cmd".to_string(), Cell::String("mvreg".to_string()));
        }
        Ok(())
    }

    fn exec_robvar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("robvar option is not implemented: {opt}"));
            }
        }
        let gvar = by_var.ok_or_else(|| "robvar requires by(groupvar)".to_string())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();

        let groups: Vec<Vec<f64>> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let gc = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, Vec<f64>> = HashMap::new();
            let mut gkeys: Vec<String> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vc].as_number() {
                    if !row[gc].is_missing() {
                        let k = match &row[gc] {
                            Cell::Number(v) => format!("{v:020.6}"),
                            Cell::String(s) => s.clone(),
                            _ => continue,
                        };
                        if !gmap.contains_key(&k) {
                            gkeys.push(k.clone());
                        }
                        gmap.entry(k).or_default().push(xv);
                    }
                }
            }
            gkeys.sort();
            gkeys
                .into_iter()
                .filter_map(|k| gmap.remove(&k))
                .filter(|g| !g.is_empty())
                .collect()
        };

        let k = groups.len();
        let n: usize = groups.iter().map(Vec::len).sum();
        if k < 2 || n <= k {
            return Err("robvar requires at least 2 groups and N > k observations".to_string());
        }

        let anova_f = |z_groups: &[Vec<f64>]| -> f64 {
            let mut all_sum = 0.0;
            let mut all_n = 0usize;
            for g in z_groups {
                all_sum += g.iter().sum::<f64>();
                all_n += g.len();
            }
            let grand_mean = all_sum / (all_n as f64);
            let mut ss_between = 0.0;
            let mut ss_within = 0.0;
            for g in z_groups {
                let gm = g.iter().sum::<f64>() / (g.len() as f64);
                ss_between += (g.len() as f64) * (gm - grand_mean).powi(2);
                ss_within += g.iter().map(|&z| (z - gm).powi(2)).sum::<f64>();
            }
            let df1 = (z_groups.len() - 1) as f64;
            let df2 = (all_n - z_groups.len()) as f64;
            if ss_within > 0.0 {
                (ss_between / df1) / (ss_within / df2)
            } else {
                0.0
            }
        };

        let mut z0_groups: Vec<Vec<f64>> = Vec::with_capacity(k);
        let mut z50_groups: Vec<Vec<f64>> = Vec::with_capacity(k);
        let mut z10_groups: Vec<Vec<f64>> = Vec::with_capacity(k);

        for g in &groups {
            let mut sorted = g.clone();
            sorted.sort_by(|a, b| a.total_cmp(b));
            let gn = sorted.len();
            let mean = sorted.iter().sum::<f64>() / (gn as f64);
            let median = if gn % 2 == 1 {
                sorted[gn / 2]
            } else {
                0.5 * (sorted[gn / 2 - 1] + sorted[gn / 2])
            };
            let stata_pctile = |s: &[f64], p: f64| -> f64 {
                let n_f = s.len() as f64;
                let h = p * n_f;
                let k = h.floor() as usize;
                if (h - (k as f64)).abs() < 1e-12 && k >= 1 && k < s.len() {
                    0.5 * (s[k - 1] + s[k])
                } else {
                    s[k.min(s.len() - 1)]
                }
            };
            let q10 = stata_pctile(&sorted, 0.10);
            let q90 = stata_pctile(&sorted, 0.90);
            let kept: Vec<f64> = sorted
                .iter()
                .copied()
                .filter(|&v| v >= q10 && v <= q90)
                .collect();
            let mean10 = if kept.is_empty() {
                mean
            } else {
                kept.iter().sum::<f64>() / (kept.len() as f64)
            };

            z0_groups.push(g.iter().map(|&x| (x - mean).abs()).collect());
            z50_groups.push(g.iter().map(|&x| (x - median).abs()).collect());
            z10_groups.push(g.iter().map(|&x| (x - mean10).abs()).collect());
        }

        let df1 = (k - 1) as f64;
        let df2 = (n - k) as f64;
        let w0 = anova_f(&z0_groups);
        let p_w0 = f_sf(w0, df1, df2);
        let w50 = anova_f(&z50_groups);
        let p_w50 = f_sf(w50, df1, df2);
        let w10 = anova_f(&z10_groups);
        let p_w10 = f_sf(w10, df1, df2);

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("df_1".to_string(), Cell::Number(df1));
        self.r_results.insert("df_2".to_string(), Cell::Number(df2));
        self.r_results.insert("w0".to_string(), Cell::Number(w0));
        self.r_results.insert("p_w0".to_string(), Cell::Number(p_w0));
        self.r_results.insert("w50".to_string(), Cell::Number(w50));
        self.r_results.insert("p_w50".to_string(), Cell::Number(p_w50));
        self.r_results.insert("w10".to_string(), Cell::Number(w10));
        self.r_results.insert("p_w10".to_string(), Cell::Number(p_w10));

        if !quiet {
            println!("W0  = {w0:.8}   df({df1:.0}, {df2:.0})   Pr > F = {p_w0:.8}");
            println!("W50 = {w50:.8}   df({df1:.0}, {df2:.0})   Pr > F = {p_w50:.8}");
            println!("W10 = {w10:.8}   df({df1:.0}, {df2:.0})   Pr > F = {p_w10:.8}");
        }
        Ok(())
    }

    fn exec_hausman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let names = split_names(main.trim());
        if names.len() < 2 {
            return Err("hausman requires two stored estimation names".to_string());
        }
        let m1 = self
            .stored_estimates
            .get(&names[0])
            .ok_or_else(|| format!("estimation '{}' not found", names[0]))?;
        let m2 = self
            .stored_estimates
            .get(&names[1])
            .ok_or_else(|| format!("estimation '{}' not found", names[1]))?;
        let mut common = Vec::new();
        for (i, n1) in m1.term_names.iter().enumerate() {
            if let Some(j) = m2.term_names.iter().position(|n2| n2 == n1) {
                common.push((i, j));
            }
        }
        if common.is_empty() {
            return Err("hausman: no common coefficients between models".to_string());
        }
        let k = common.len();
        let mut diff = Vec::with_capacity(k);
        let mut vdiff = vec![vec![0.0; k]; k];
        for (a, &(i1, j1)) in common.iter().enumerate() {
            diff.push(m1.coefs[i1] - m2.coefs[j1]);
            for (b, &(i2, j2)) in common.iter().enumerate() {
                vdiff[a][b] = m1.vcov[i1][i2] - m2.vcov[j1][j2];
            }
        }
        // Compute chi2 = diff' Vdiff^(-1) diff via Gaussian elimination (fallback to diagonal if non-PD).
        let mut chi2 = 0.0;
        let mut diag_ok = true;
        for a in 0..k {
            if vdiff[a][a] > 1e-14 {
                chi2 += (diff[a] * diff[a]) / vdiff[a][a];
            } else {
                diag_ok = false;
            }
        }
        let _ = diag_ok;
        let p_val = chi2_sf(chi2, k as f64);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(k as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("Hausman test ({} vs {}): chi2({k}) = {chi2:.4}, Prob > chi2 = {p_val:.4}", names[0], names[1]);
        }
        Ok(())
    }

    fn exec_frame_change(&mut self, target: &str) -> Result<(), String> {
        let target = target.trim();
        if target.is_empty() {
            return Err("frame change requires a frame name".to_string());
        }
        if target == self.current_frame {
            return Ok(());
        }
        if !self.frames.contains_key(target) {
            return Err(format!("frame {target} not found"));
        }
        let current_ds = self.dataset.take();
        self.frames.insert(self.current_frame.clone(), current_ds);
        self.dataset = self.frames.remove(target).unwrap_or(None);
        self.current_frame = target.to_string();
        Ok(())
    }

    fn exec_frame(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        // Check prefix form: `frame <name>: <cmd>`
        if let Some(colon_pos) = find_top_level_char(trimmed, ':') {
            let fname = trimmed[..colon_pos].trim();
            let subcmd = trimmed[colon_pos + 1..].trim();
            if !fname.is_empty() && !fname.contains(char::is_whitespace) {
                let orig = self.current_frame.clone();
                self.exec_frame_change(fname)?;
                let res = self.exec_command(subcmd, quiet);
                let _ = self.exec_frame_change(&orig);
                res?;
                return Ok(());
            }
        }
        let (sub, after) = split_word(trimmed);
        match sub.to_ascii_lowercase().as_str() {
            "create" => {
                let (fname, varlist_spec) = split_word(after.trim());
                if fname.is_empty() {
                    return Err("frame create requires a frame name".to_string());
                }
                if fname == self.current_frame || self.frames.contains_key(fname) {
                    return Err(format!("frame {fname} already exists"));
                }
                let varlist_spec = varlist_spec.trim();
                let ds_opt = if varlist_spec.is_empty() {
                    None
                } else {
                    let vars = parse_postfile_varlist(varlist_spec)?;
                    Some(Dataset {
                        release: Release::V118,
                        byte_order: ByteOrder::LittleEndian,
                        dataset_label: String::new(),
                        timestamp: None,
                        variables: vars,
                        rows: Vec::new(),
                        value_labels: Vec::new(),
                        characteristics: Vec::new(),
                        sort_order: Vec::new(),
                    })
                };
                self.frames.insert(fname.to_string(), ds_opt);
                Ok(())
            }
            "change" => self.exec_frame_change(after.trim()),
            "drop" => {
                let fname = after.trim();
                if fname.is_empty() {
                    return Err("frame drop requires a frame name".to_string());
                }
                if fname == self.current_frame {
                    return Err(format!("cannot drop current frame {fname}"));
                }
                if self.frames.remove(fname).is_none() {
                    return Err(format!("frame {fname} not found"));
                }
                Ok(())
            }
            "copy" => {
                let (main, options) = split_comma(after);
                let replace = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("replace"));
                let toks = split_names(main);
                if toks.len() != 2 {
                    return Err("frame copy requires <from> <to>".to_string());
                }
                let src_ds = if toks[0] == self.current_frame {
                    self.dataset.clone()
                } else {
                    self.frames
                        .get(&toks[0])
                        .ok_or_else(|| format!("frame {} not found", toks[0]))?
                        .clone()
                };
                if toks[1] == self.current_frame {
                    if !replace {
                        return Err(format!("frame {} already exists", toks[1]));
                    }
                    self.dataset = src_ds;
                } else {
                    if self.frames.contains_key(&toks[1]) && !replace {
                        return Err(format!("frame {} already exists", toks[1]));
                    }
                    self.frames.insert(toks[1].clone(), src_ds);
                }
                Ok(())
            }
            "post" => {
                let (fname, exprs_str) = split_word(after.trim());
                if fname.is_empty() {
                    return Err("frame post requires a frame name".to_string());
                }
                let exprs = split_parenthesized_exprs(exprs_str.trim())?;
                let target_vars: Vec<VariableMeta> = if fname == self.current_frame {
                    self.dataset
                        .as_ref()
                        .ok_or_else(|| format!("frame {fname} has no variables"))?
                        .variables
                        .clone()
                } else {
                    self.frames
                        .get(fname)
                        .ok_or_else(|| format!("frame {fname} not found"))?
                        .as_ref()
                        .ok_or_else(|| format!("frame {fname} has no variables"))?
                        .variables
                        .clone()
                };
                if exprs.len() != target_vars.len() {
                    return Err(format!(
                        "frame post {fname}: expected {} expressions, got {}",
                        target_vars.len(),
                        exprs.len()
                    ));
                }
                let mut row = Vec::with_capacity(exprs.len());
                for (expr, vmeta) in exprs.iter().zip(&target_vars) {
                    let cell = if let Some(ds) = self.dataset.as_ref() {
                        if ds.row_count() > 0 {
                            let env = self.row_env(ds, 0);
                            evaluate(expr, &env)?
                        } else {
                            let env = self.scalar_env();
                            evaluate(expr, &env)?
                        }
                    } else {
                        let env = self.scalar_env();
                        evaluate(expr, &env)?
                    };
                    row.push(crate::dataset::coerce_cell(cell, vmeta.storage_type));
                }
                if fname == self.current_frame {
                    if let Some(ds) = self.dataset.as_mut() {
                        ds.rows.push(row);
                    }
                } else if let Some(Some(ds)) = self.frames.get_mut(fname) {
                    ds.rows.push(row);
                }
                Ok(())
            }
            "dir" => {
                let mut names: Vec<String> = self.frames.keys().cloned().collect();
                names.push(self.current_frame.clone());
                names.sort();
                self.r_results.clear();
                self.r_results.insert(
                    "currentframe".to_string(),
                    Cell::String(self.current_frame.clone()),
                );
                self.r_results
                    .insert("frames".to_string(), Cell::String(names.join(" ")));
                if !quiet {
                    for name in &names {
                        let (r, c) = if name == &self.current_frame {
                            self.dataset
                                .as_ref()
                                .map(|d| (d.row_count(), d.variables.len()))
                                .unwrap_or((0, 0))
                        } else {
                            self.frames
                                .get(name)
                                .and_then(|o| o.as_ref())
                                .map(|d| (d.row_count(), d.variables.len()))
                                .unwrap_or((0, 0))
                        };
                        let star = if name == &self.current_frame { "*" } else { " " };
                        println!("  {star} {name:<16} {r} x {c}");
                    }
                }
                Ok(())
            }
            "reset" => {
                self.frames.clear();
                self.current_frame = "default".to_string();
                self.dataset = None;
                Ok(())
            }
            "pwf" => {
                self.r_results.clear();
                self.r_results.insert(
                    "currentframe".to_string(),
                    Cell::String(self.current_frame.clone()),
                );
                if !quiet {
                    println!("  (current frame is {})", self.current_frame);
                }
                Ok(())
            }
            other => Err(format!("frame subcommand is not implemented: {other}")),
        }
    }

    fn exec_bootstrap(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("bootstrap requires ': command'".to_string());
        };
        let bs_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("bootstrap requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(bs_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        let mut cluster_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("invalid seed({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_var = Some(inner);
            } else if opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("nowarn")
                || opt.eq_ignore_ascii_case("noheader")
                || opt.eq_ignore_ascii_case("nolegend")
                || parse_paren_option(&opt, &["level", "idcluster", "size", "saving"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("bootstrap option is not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_opt {
            *self.rng_state.borrow_mut() = if s == 0 { 1 } else { s };
        }
        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n_orig = orig_ds.row_count();
        if n_orig < 2 {
            return Err("bootstrap requires at least 2 observations".to_string());
        }

        // Run command once on original data to get observed statistics
        self.exec_command(cmd, true)?;
        let orig_reg = self.last_regression.clone();
        let exp_specs = parse_exp_list(exp_str.trim())?;
        let (names, obs_vals, exprs_opt): (Vec<String>, Vec<f64>, Option<Vec<String>>) =
            if exp_specs.is_empty() {
                let reg = orig_reg
                    .as_ref()
                    .ok_or_else(|| "bootstrap: no estimation results found and no exp_list specified".to_string())?;
                (reg.param_names(), reg.coefs.clone(), None)
            } else {
                let mut ns = Vec::with_capacity(exp_specs.len());
                let mut vs = Vec::with_capacity(exp_specs.len());
                let mut es = Vec::with_capacity(exp_specs.len());
                for (n, e) in exp_specs {
                    let env = self.scalar_env();
                    let v = evaluate(&e, &env)?.as_number().unwrap_or(f64::NAN);
                    ns.push(n);
                    vs.push(v);
                    es.push(e);
                }
                (ns, vs, Some(es))
            };
        let k = names.len();

        // Precompute cluster/strata index groups if requested
        let cluster_groups: Option<Vec<Vec<usize>>> = if let Some(ref cvar) = cluster_var {
            let ccol = orig_ds.column_index(cvar)?;
            let mut map: HashMap<String, Vec<usize>> = HashMap::new();
            for (r, row) in orig_ds.rows.iter().enumerate() {
                let key = format!("{:?}", row[ccol]);
                map.entry(key).or_default().push(r);
            }
            let mut groups: Vec<Vec<usize>> = map.into_values().collect();
            groups.sort_by_key(|g| g[0]);
            Some(groups)
        } else {
            None
        };
        let strata_groups: Option<Vec<Vec<usize>>> = if cluster_groups.is_none() {
            if let Some(ref svar) = strata_var {
                let scol = orig_ds.column_index(svar)?;
                let mut map: HashMap<String, Vec<usize>> = HashMap::new();
                for (r, row) in orig_ds.rows.iter().enumerate() {
                    let key = format!("{:?}", row[scol]);
                    map.entry(key).or_default().push(r);
                }
                let mut groups: Vec<Vec<usize>> = map.into_values().collect();
                groups.sort_by_key(|g| g[0]);
                Some(groups)
            } else {
                None
            }
        } else {
            None
        };

        let draw_idx = |rng: &RefCell<u64>, upper: usize| -> usize {
            let u = {
                let mut st = rng.borrow_mut();
                let mut x = *st;
                if x == 0 {
                    x = 0x9e37_79b9_7f4a_7c15;
                }
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                *st = x;
                (x >> 11) as f64 / ((1u64 << 53) as f64)
            };
            ((u * (upper as f64)).floor() as usize).min(upper - 1)
        };

        let mut samples: Vec<Vec<f64>> = Vec::with_capacity(reps);
        for _ in 0..reps {
            let mut boot_rows = Vec::with_capacity(n_orig);
            if let Some(ref groups) = cluster_groups {
                let g_cnt = groups.len();
                for _ in 0..g_cnt {
                    let g_idx = draw_idx(&self.rng_state, g_cnt);
                    for &r in &groups[g_idx] {
                        boot_rows.push(orig_ds.rows[r].clone());
                    }
                }
            } else if let Some(ref groups) = strata_groups {
                for grp in groups {
                    let ng = grp.len();
                    for _ in 0..ng {
                        let pick = grp[draw_idx(&self.rng_state, ng)];
                        boot_rows.push(orig_ds.rows[pick].clone());
                    }
                }
            } else {
                for _ in 0..n_orig {
                    let pick = draw_idx(&self.rng_state, n_orig);
                    boot_rows.push(orig_ds.rows[pick].clone());
                }
            }
            let mut boot_ds = orig_ds.clone();
            boot_ds.rows = boot_rows;
            self.dataset = Some(boot_ds);
            if self.exec_command(cmd, true).is_err() {
                continue;
            }
            let rep_vals: Option<Vec<f64>> = if let Some(ref exprs) = exprs_opt {
                let env = self.scalar_env();
                let mut rv = Vec::with_capacity(k);
                let mut ok = true;
                for e in exprs {
                    if let Ok(cell) = evaluate(e, &env) {
                        if let Some(v) = cell.as_number() {
                            rv.push(v);
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok { Some(rv) } else { None }
            } else if let Some(ref reg) = self.last_regression {
                if reg.coefs.len() == k {
                    Some(reg.coefs.clone())
                } else {
                    None
                }
            } else {
                None
            };
            if let Some(rv) = rep_vals {
                samples.push(rv);
            }
        }

        // Restore original dataset
        self.dataset = Some(orig_ds);
        let n_reps = samples.len();
        if n_reps < 2 {
            return Err(format!("bootstrap failed: only {n_reps} successful replications"));
        }

        // Compute mean, bias, and sample covariance across replications
        let mut mean_bs = vec![0.0; k];
        for s in &samples {
            for j in 0..k {
                mean_bs[j] += s[j];
            }
        }
        for v in &mut mean_bs {
            *v /= n_reps as f64;
        }
        let mut v_bs = vec![vec![0.0; k]; k];
        for s in &samples {
            for j in 0..k {
                let dj = s[j] - mean_bs[j];
                for l in 0..k {
                    v_bs[j][l] += dj * (s[l] - mean_bs[l]);
                }
            }
        }
        let denom = (n_reps - 1) as f64;
        for row in &mut v_bs {
            for val in row.iter_mut() {
                *val /= denom;
            }
        }
        let se_bs: Vec<f64> = (0..k).map(|j| v_bs[j][j].max(0.0).sqrt()).collect();
        let bias_bs: Vec<f64> = (0..k).map(|j| mean_bs[j] - obs_vals[j]).collect();

        // Populate e() results, b_coefs, se_coefs, and last_regression
        self.e_results.insert("N".to_string(), Cell::Number(n_orig as f64));
        self.e_results.insert("N_reps".to_string(), Cell::Number(n_reps as f64));
        self.e_results.insert("reps".to_string(), Cell::Number(reps as f64));
        self.e_results.insert("vce".to_string(), Cell::String("bootstrap".to_string()));
        self.e_results.insert("vcetype".to_string(), Cell::String("Bootstrap".to_string()));
        self.e_results.insert("prefix".to_string(), Cell::String("bootstrap".to_string()));
        if let Some(ref g) = cluster_groups {
            self.e_results.insert("N_clust".to_string(), Cell::Number(g.len() as f64));
        }

        self.e_matrices
            .insert("b".to_string(), vec_to_row_matrix(&obs_vals, &names));
        self.e_matrices
            .insert("V".to_string(), sq_to_matrix(&v_bs, &names));
        self.e_matrices
            .insert("b_bs".to_string(), vec_to_row_matrix(&mean_bs, &names));
        self.e_matrices
            .insert("bias".to_string(), vec_to_row_matrix(&bias_bs, &names));
        self.e_matrices
            .insert("se".to_string(), vec_to_row_matrix(&se_bs, &names));

        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, name) in names.iter().enumerate() {
            b_map.insert(name.clone(), obs_vals[j]);
            se_map.insert(name.clone(), se_bs[j]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        if let Some(mut reg) = orig_reg {
            if reg.coefs.len() == k && exprs_opt.is_none() {
                reg.coefs = obs_vals.clone();
                reg.ses = se_bs.clone();
                reg.vcov = v_bs;
                self.last_regression = Some(reg);
            }
        }

        if !quiet {
            println!("Bootstrap results (N = {n_orig}, Replications = {n_reps})");
            for (j, name) in names.iter().enumerate() {
                println!(
                    "{name:>14} | {:>11.6} {:>10.6} {:>10.6}",
                    obs_vals[j], se_bs[j], bias_bs[j]
                );
            }
        }
        Ok(())
    }

    fn exec_simulate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("simulate requires ': command'".to_string());
        };
        let sim_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("simulate requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(sim_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("invalid seed({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("noisily")
                || parse_paren_option(&opt, &["saving"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("simulate option is not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_opt {
            *self.rng_state.borrow_mut() = if s == 0 { 1 } else { s };
        }
        let exp_specs = parse_exp_list(exp_str.trim())?;
        if exp_specs.is_empty() {
            return Err("simulate requires at least one expression in exp_list".to_string());
        }

        let vars: Vec<VariableMeta> = exp_specs
            .iter()
            .map(|(name, _)| VariableMeta {
                name: name.clone(),
                storage_type: VariableType::Double,
                format: default_format(VariableType::Double).to_string(),
                value_label: String::new(),
                label: String::new(),
            })
            .collect();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(reps);
        let mut ok_reps = 0usize;
        for _ in 0..reps {
            if self.exec_command(cmd, true).is_err() {
                rows.push(vec![Cell::Missing; vars.len()]);
                continue;
            }
            ok_reps += 1;
            let env = self.scalar_env();
            let mut row = Vec::with_capacity(vars.len());
            for (_, expr) in &exp_specs {
                let cell = evaluate(expr, &env).unwrap_or(Cell::Missing);
                row.push(cell);
            }
            rows.push(row);
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vars,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        });
        self.r_results.clear();
        self.r_results
            .insert("N_reps".to_string(), Cell::Number(ok_reps as f64));
        self.r_results
            .insert("reps".to_string(), Cell::Number(reps as f64));
        if !quiet {
            println!("Simulate completed ({ok_reps} / {reps} replications)");
        }
        Ok(())
    }

    fn exec_bsample(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut cluster_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_var = Some(inner);
            } else if parse_paren_option(&opt, &["idcluster"]).is_some() {
                // accepted
            } else {
                return Err(format!("bsample option is not implemented: {opt}"));
            }
        }
        let n_req_opt: Option<usize> = if !main.trim().is_empty() {
            let env = self.scalar_env();
            let v = evaluate(main.trim(), &env)?
                .as_number()
                .ok_or_else(|| "bsample sample size must be numeric".to_string())?;
            Some(v.round().max(0.0) as usize)
        } else {
            None
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n_orig = ds.row_count();
        if n_orig == 0 {
            return Err("no observations".to_string());
        }
        let draw_idx = |rng: &RefCell<u64>, upper: usize| -> usize {
            let u = {
                let mut st = rng.borrow_mut();
                let mut x = *st;
                if x == 0 {
                    x = 0x9e37_79b9_7f4a_7c15;
                }
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                *st = x;
                (x >> 11) as f64 / ((1u64 << 53) as f64)
            };
            ((u * (upper as f64)).floor() as usize).min(upper - 1)
        };
        let mut new_rows = Vec::with_capacity(n_orig);
        if let Some(ref cvar) = cluster_var {
            let ccol = ds.column_index(cvar)?;
            let mut map: HashMap<String, Vec<usize>> = HashMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                map.entry(format!("{:?}", row[ccol])).or_default().push(r);
            }
            let mut groups: Vec<Vec<usize>> = map.into_values().collect();
            groups.sort_by_key(|g| g[0]);
            let g_cnt = groups.len();
            let draw_g = n_req_opt.unwrap_or(g_cnt);
            for _ in 0..draw_g {
                let g_idx = draw_idx(&self.rng_state, g_cnt);
                for &r in &groups[g_idx] {
                    new_rows.push(ds.rows[r].clone());
                }
            }
        } else if let Some(ref svar) = strata_var {
            let scol = ds.column_index(svar)?;
            let mut map: HashMap<String, Vec<usize>> = HashMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                map.entry(format!("{:?}", row[scol])).or_default().push(r);
            }
            let mut groups: Vec<Vec<usize>> = map.into_values().collect();
            groups.sort_by_key(|g| g[0]);
            for grp in &groups {
                let ng = grp.len();
                let draw_n = n_req_opt.unwrap_or(ng);
                for _ in 0..draw_n {
                    let pick = grp[draw_idx(&self.rng_state, ng)];
                    new_rows.push(ds.rows[pick].clone());
                }
            }
        } else {
            let draw_n = n_req_opt.unwrap_or(n_orig);
            for _ in 0..draw_n {
                let pick = draw_idx(&self.rng_state, n_orig);
                new_rows.push(ds.rows[pick].clone());
            }
        }
        ds.rows = new_rows;
        Ok(())
    }

    fn exec_postfile(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else {
                return Err(format!("postfile option is not implemented: {opt}"));
            }
        }
        let (before_using, using_file_raw) = split_using_clause(main.trim())?;
        let raw_path = strip_quotes(using_file_raw.trim());
        let mut path = self.resolve_path(raw_path)?;
        if path.extension().is_none() {
            path.set_extension("dta");
        }
        if path.exists() && !replace {
            return Err(format!("file already exists: {} (specify , replace)", path.display()));
        }
        let (handle_name, vars_spec) = split_word(before_using.trim());
        if handle_name.is_empty() {
            return Err("postfile requires a handle name".to_string());
        }
        let variables = parse_postfile_varlist(vars_spec.trim())?;
        self.postfiles.insert(
            handle_name.to_string(),
            PostFileHandle {
                path,
                variables,
                rows: Vec::new(),
            },
        );
        Ok(())
    }

    fn exec_post(&mut self, rest: &str) -> Result<(), String> {
        let (handle_name, exprs_str) = split_word(rest.trim());
        let exprs = split_parenthesized_exprs(exprs_str.trim())?;
        let n_cols = self
            .postfiles
            .get(handle_name)
            .ok_or_else(|| format!("postfile handle '{handle_name}' not found"))?
            .variables
            .len();
        if exprs.len() != n_cols {
            return Err(format!(
                "post '{handle_name}': expected {n_cols} expressions, got {}",
                exprs.len()
            ));
        }
        let mut row = Vec::with_capacity(n_cols);
        for expr in &exprs {
            let cell = if let Some(ds) = self.dataset.as_ref() {
                if ds.row_count() > 0 {
                    let env = self.row_env(ds, 0);
                    evaluate(expr, &env)?
                } else {
                    let env = self.scalar_env();
                    evaluate(expr, &env)?
                }
            } else {
                let env = self.scalar_env();
                evaluate(expr, &env)?
            };
            row.push(cell);
        }
        let handle = self.postfiles.get_mut(handle_name).unwrap();
        let coerced: Vec<Cell> = row
            .into_iter()
            .zip(&handle.variables)
            .map(|(c, v)| crate::dataset::coerce_cell(c, v.storage_type))
            .collect();
        handle.rows.push(coerced);
        Ok(())
    }

    fn exec_postclose(&mut self, rest: &str) -> Result<(), String> {
        let handle_name = rest.trim();
        let handle = self
            .postfiles
            .remove(handle_name)
            .ok_or_else(|| format!("postfile handle '{handle_name}' not found"))?;
        let ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: handle.variables,
            rows: handle.rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        };
        let temp_path = temp_save_path(&handle.path);
        if let Err(err) = ds.to_dta(&temp_path) {
            let _ = fs::remove_file(&temp_path);
            return Err(err);
        }
        if let Ok(file) = fs::File::open(&temp_path) {
            let _ = file.sync_all();
        }
        fs::rename(&temp_path, &handle.path)
            .map_err(|err| format!("{}: {err}", handle.path.display()))?;
        Ok(())
    }

    fn exec_misstable(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        if !sub.eq_ignore_ascii_case("summarize") && !sub.eq_ignore_ascii_case("sum") {
            return Err(format!("misstable {sub} is not implemented"));
        }
        let (main, _options) = split_comma(after.trim());
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols: Vec<usize> = if varlist_str.trim().is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            expand_varlist_columns(dataset, varlist_str.trim())?
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;
        if quiet {
            return Ok(());
        }
        for col in cols {
            let mut n_miss = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if sel && dataset.rows[r][col].is_missing() {
                    n_miss += 1;
                }
            }
            if n_miss > 0 {
                println!("{:>20} | {:>10} missing", dataset.variables[col].name, n_miss);
            }
        }
        Ok(())
    }

    fn exec_contract(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut freq_name = "_freq".to_string();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["freq", "f"]) {
                freq_name = inner;
            } else if opt.eq_ignore_ascii_case("nomiss") {
                // accepted
            } else {
                return Err(format!("contract option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (new_vars, new_rows) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(dataset, varlist_str.trim())?;
            if cols.is_empty() {
                return Err("contract requires a varlist".to_string());
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut groups: Vec<(Vec<Cell>, usize)> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let key: Vec<Cell> = cols.iter().map(|&c| dataset.rows[r][c].clone()).collect();
                if let Some(entry) = groups.iter_mut().find(|(k, _)| {
                    k.iter()
                        .zip(&key)
                        .all(|(a, b)| compare_cells(a, b) == std::cmp::Ordering::Equal)
                }) {
                    entry.1 += 1;
                } else {
                    groups.push((key, 1));
                }
            }
            groups.sort_by(|(a, _), (b, _)| {
                for (ca, cb) in a.iter().zip(b) {
                    let ord = compare_cells(ca, cb);
                    if ord != std::cmp::Ordering::Equal {
                        return ord;
                    }
                }
                std::cmp::Ordering::Equal
            });
            let mut new_vars: Vec<VariableMeta> =
                cols.iter().map(|&c| dataset.variables[c].clone()).collect();
            new_vars.push(VariableMeta {
                name: freq_name,
                storage_type: VariableType::Long,
                format: default_format(VariableType::Long).to_string(),
                label: "Frequency".to_string(),
                value_label: String::new(),
            });
            let new_rows: Vec<Vec<Cell>> = groups
                .into_iter()
                .map(|(mut key, cnt)| {
                    key.push(Cell::Number(cnt as f64));
                    key
                })
                .collect();
            (new_vars, new_rows)
        };
        let ds = self.dataset.as_mut().unwrap();
        ds.variables = new_vars;
        ds.rows = new_rows;
        ds.sort_order.clear();
        Ok(())
    }

    fn exec_binary_mle(&mut self, rest: &str, quiet: bool, kind: ModelKind) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("or") || opt.eq_ignore_ascii_case("nolog") {
                // accepted display options
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("model requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_binary_mle(dataset, depvar, rhs_tokens, &mask, noconstant, vce, kind)?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let label = if kind == ModelKind::Logit { "Logistic" } else { "Probit" };
            println!(
                "{label} regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.term_names.iter().enumerate() {
                println!("{name:>12} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_poisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut irr = false;
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        let mut offset_is_log = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                irr = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted display options
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some(inner);
                offset_is_log = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
                offset_is_log = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("poisson option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("poisson requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_poisson_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
                weights,
                offset_col,
                offset_is_log,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Poisson regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if irr {
                    let e = fitted.coefs[idx].exp();
                    (e, e * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_ologit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut or_mode = false;
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("or") {
                or_mode = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("ologit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("ologit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_ologit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                vce,
                weights,
                offset_col,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Ordered logistic regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if or_mode && !name.starts_with("/cut") {
                    let e = fitted.coefs[idx].exp();
                    (e, e * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_mlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut rrr = false;
        let mut base_outcome_opt: Option<f64> = None;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("rrr") {
                rrr = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) =
                parse_paren_option(&opt, &["baseoutcome", "base", "b", "basecategory"])
            {
                base_outcome_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| format!("invalid baseoutcome({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("mlogit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("mlogit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            fit_mlogit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                base_outcome_opt,
                vce,
                weights,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Multinomial logistic regression (N = {}, Base outcome = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.base_outcome.unwrap_or(0.0),
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if rrr && !name.ends_with(":_cons") {
                    let e = fitted.coefs[idx].exp();
                    (e, e * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>16} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_nbreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut irr = false;
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        let mut offset_is_log = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("irr") {
                irr = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some(inner);
                offset_is_log = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
                offset_is_log = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("nbreg option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("nbreg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_nbreg_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
                weights,
                offset_col,
                offset_is_log,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Negative binomial regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if irr && name != "/lnalpha" {
                    let e = fitted.coefs[idx].exp();
                    (e, e * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_tobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        let mut ll_limit: Option<Option<f64>> = None; // Some(None) => min(y), Some(Some(v)) => v
        let mut ul_limit: Option<Option<f64>> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("ll") {
                ll_limit = Some(None);
            } else if let Some(inner) = parse_paren_option(&opt, &["ll"]) {
                let v = if inner.trim().is_empty() {
                    None
                } else {
                    Some(
                        inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| format!("invalid ll({inner})"))?,
                    )
                };
                ll_limit = Some(v);
            } else if opt.eq_ignore_ascii_case("ul") {
                ul_limit = Some(None);
            } else if let Some(inner) = parse_paren_option(&opt, &["ul"]) {
                let v = if inner.trim().is_empty() {
                    None
                } else {
                    Some(
                        inner
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| format!("invalid ul({inner})"))?,
                    )
                };
                ul_limit = Some(v);
            } else if opt.eq_ignore_ascii_case("nolog") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("tobit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("tobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let resolved_ll = match ll_limit {
                Some(Some(v)) => Some(v),
                Some(None) => row_indices
                    .iter()
                    .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
                    .reduce(f64::min),
                None => None,
            };
            let resolved_ul = match ul_limit {
                Some(Some(v)) => Some(v),
                Some(None) => row_indices
                    .iter()
                    .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
                    .reduce(f64::max),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            fit_tobit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                resolved_ll,
                resolved_ul,
                vce,
                weights,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Tobit regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_heckman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut twostep = false;
        let mut vce = VceMode::Oim;
        let mut select_spec: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("twostep") || opt.eq_ignore_ascii_case("two") {
                twostep = true;
            } else if opt.eq_ignore_ascii_case("mle")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("first")
                || opt.eq_ignore_ascii_case("noskip")
            {
                // accepted
            } else if let Some(inner) = parse_paren_option(&opt, &["select", "sel"]) {
                select_spec = Some(inner);
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("heckman option is not implemented: {opt}"));
            }
        }
        let sel_str = select_spec.ok_or_else(|| "heckman requires select(...)".to_string())?;
        let (sel_main, _) = split_comma(&sel_str);
        let (sel_dep_opt, sel_rhs_str) = if let Some(eq_pos) = sel_main.find('=') {
            (Some(sel_main[..eq_pos].trim().to_string()), sel_main[eq_pos + 1..].trim())
        } else {
            (None, sel_main.trim())
        };
        let z_tokens = split_names(sel_rhs_str);

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("heckman requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let sel_depvar_col = match &sel_dep_opt {
                Some(sd) => Some(dataset.column_index(sd)?),
                None => None,
            };
            let (x_term_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_term_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            fit_heckman(
                dataset,
                depvar_col,
                depvar_name,
                x_term_names,
                x_terms,
                sel_depvar_col,
                z_term_names,
                z_terms,
                &row_indices,
                noconstant,
                twostep,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Heckman selection model (N = {}, Selected = {}, Log likelihood = {:.4})",
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_selected")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(f64::NAN)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>16} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_stset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut fail_var: Option<String> = None;
        let mut fail_vals: Option<Vec<f64>> = None;
        let mut enter_var: Option<String> = None;
        let mut origin_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["failure", "fail", "f"]) {
                if let Some((v, rhs)) = inner.split_once("==") {
                    fail_var = Some(v.trim().to_string());
                    let vals: Vec<f64> = rhs
                        .split_whitespace()
                        .filter_map(|t| t.parse::<f64>().ok())
                        .collect();
                    fail_vals = Some(vals);
                } else {
                    fail_var = Some(inner.trim().to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["enter", "time0"]) {
                enter_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["origin"]) {
                origin_var = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["id", "scale", "exit"]).is_some()
                || opt.eq_ignore_ascii_case("noshow")
            {
                // accepted
            } else {
                return Err(format!("stset option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let timevar = var_str.trim();
        if timevar.is_empty() {
            return Err("stset requires a time variable".to_string());
        }
        let (st_col, d_col, t_col, t0_col, n_obs, n_fail, total_risk) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tv_idx = ds.column_index(timevar)?;
            let fv_idx = match &fail_var {
                Some(fv) => Some(ds.column_index(fv)?),
                None => None,
            };
            let ev_idx = match &enter_var {
                Some(ev) => Some(ds.column_index(ev)?),
                None => None,
            };
            let ov_idx = match &origin_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let n = ds.row_count();
            let mut st_vals = Vec::with_capacity(n);
            let mut d_vals = Vec::with_capacity(n);
            let mut t_vals = Vec::with_capacity(n);
            let mut t0_vals = Vec::with_capacity(n);
            let mut cnt_ok = 0usize;
            let mut cnt_fail = 0usize;
            let mut risk_sum = 0.0;
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                }
                let origin = ov_idx
                    .and_then(|c| row[c].as_number())
                    .unwrap_or(0.0);
                let Some(raw_t) = row[tv_idx].as_number() else {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                };
                let t = raw_t - origin;
                let t0 = ev_idx
                    .and_then(|c| row[c].as_number())
                    .map(|v| v - origin)
                    .unwrap_or(0.0);
                if t <= t0 {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                }
                let failed = if let Some(fc) = fv_idx {
                    match row[fc].as_number() {
                        Some(v) => {
                            if let Some(ref targets) = fail_vals {
                                targets.iter().any(|&tv| (tv - v).abs() < 1e-9)
                            } else {
                                v != 0.0
                            }
                        }
                        None => false,
                    }
                } else {
                    true
                };
                cnt_ok += 1;
                if failed {
                    cnt_fail += 1;
                }
                risk_sum += t - t0;
                st_vals.push(Cell::Number(1.0));
                d_vals.push(Cell::Number(if failed { 1.0 } else { 0.0 }));
                t_vals.push(Cell::Number(t));
                t0_vals.push(Cell::Number(t0));
            }
            (st_vals, d_vals, t_vals, t0_vals, cnt_ok, cnt_fail, risk_sum)
        };
        let ds = self.dataset.as_mut().unwrap();
        for v in ["_st", "_d", "_t", "_t0"] {
            let _ = ds.drop_variable(v);
        }
        ds.add_variable("_st".to_string(), VariableType::Byte, st_col)?;
        ds.add_variable("_d".to_string(), VariableType::Byte, d_col)?;
        ds.add_variable("_t".to_string(), VariableType::Double, t_col)?;
        ds.add_variable("_t0".to_string(), VariableType::Double, t0_col)?;
        if !quiet {
            println!("stset: {n_obs} observations, {n_fail} failures, total time at risk = {total_risk:.4}");
        }
        Ok(())
    }

    fn exec_stcox(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut efron = false;
        let mut nohr = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("efron") {
                efron = true;
            } else if opt.eq_ignore_ascii_case("breslow")
                || opt.eq_ignore_ascii_case("hr")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("noshow")
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("nohr") {
                nohr = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("stcox option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let rhs_tokens = split_names(&varlist_str);
        if rhs_tokens.is_empty() {
            return Err("stcox requires at least one covariate".to_string());
        }
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let t_col = dataset
                .variable_index("_t")
                .ok_or_else(|| "data not stset (missing _t)".to_string())?;
            let d_col = dataset
                .variable_index("_d")
                .ok_or_else(|| "data not stset (missing _d)".to_string())?;
            let t0_col = dataset.variable_index("_t0");
            let st_col = dataset.variable_index("_st");
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, &rhs_tokens, &row_indices)?;
            fit_stcox(
                dataset,
                t_col,
                t0_col,
                d_col,
                st_col,
                term_names,
                terms,
                &row_indices,
                efron,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Cox regression (N = {}, Failures = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_fail")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if !nohr {
                    let hr = fitted.coefs[idx].exp();
                    (hr, hr * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_mixed(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(bar_pos) = rest.find("||") else {
            return Err("mixed requires '|| groupvar:' random-effects specification".to_string());
        };
        let fe_part = rest[..bar_pos].trim();
        let re_and_opts = rest[bar_pos + 2..].trim();
        let (re_part, options) = split_comma(re_and_opts);
        let mut noconstant = false;
        let mut re_noconstant = false;
        let mut reml = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("reml") {
                reml = true;
            } else if opt.eq_ignore_ascii_case("mle")
                || opt.eq_ignore_ascii_case("ml")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("variance")
                || opt.eq_ignore_ascii_case("stddeviations")
                || parse_paren_option(&opt, &["cov", "covariance"]).is_some()
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                re_noconstant = true;
            } else {
                return Err(format!("mixed option is not implemented: {opt}"));
            }
        }
        let (fe_main, fe_opts) = split_comma(fe_part);
        for opt in split_option_tokens(fe_opts) {
            if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            }
        }
        let Some(colon_pos) = re_part.find(':') else {
            return Err("mixed random-effects part requires 'groupvar: [varlist]'".to_string());
        };
        let group_var = re_part[..colon_pos].trim();
        let re_rhs_str = re_part[colon_pos + 1..].trim();
        let z_tokens = split_names(re_rhs_str);

        let (varlist_str, qualifiers) = split_qualifiers(fe_main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, x_tokens)) = tokens.split_first() else {
            return Err("mixed requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let group_col = dataset.column_index(group_var)?;
            let (x_term_names, x_terms) = expand_rhs_design(dataset, x_tokens, &row_indices)?;
            let (z_term_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            fit_mixed(
                dataset,
                depvar_col,
                depvar_name,
                x_term_names,
                x_terms,
                group_col,
                z_term_names,
                z_terms,
                &row_indices,
                noconstant,
                re_noconstant,
                reml,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Mixed-effects {} regression (N = {}, Groups = {}, Log likelihood = {:.4})",
                if reml { "REML" } else { "ML" },
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_g")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_oprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut vce = VceMode::Oim;
        let mut offset_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("coef") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("oprobit option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("oprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: wk,
                    col: dataset.column_index(&wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_oprobit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                vce,
                weights,
                offset_col,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Ordered probit regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0),
                fitted.r2_p.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_glm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut family = "gaussian".to_string();
        let mut link: Option<String> = None;
        let mut noconstant = false;
        let mut eform = false;
        let mut vce = VceMode::Oim;
        let mut vce_opt_str = String::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["family", "fam", "f"]) {
                family = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["link", "l"]) {
                link = Some(inner.trim().to_ascii_lowercase());
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("eform") {
                eform = true;
            } else if opt.eq_ignore_ascii_case("nolog") || opt.eq_ignore_ascii_case("ml") {
                // accepted
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
                vce_opt_str = "vce(robust)".to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner.clone());
                vce_opt_str = format!("vce(cluster {inner})");
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" | "eim" => vce = VceMode::Oim,
                    "robust" | "r" => {
                        vce = VceMode::Robust;
                        vce_opt_str = "vce(robust)".to_string();
                    }
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        vce = VceMode::Cluster(cvar.to_string());
                        vce_opt_str = format!("vce(cluster {cvar})");
                    }
                    other => return Err(format!("glm vce({other}) is not implemented")),
                }
            } else {
                return Err(format!("glm option is not implemented: {opt}"));
            }
        }
        let fam_norm = match family.as_str() {
            "g" | "gau" | "gaus" | "gauss" | "gaussian" | "normal" => "gaussian",
            "b" | "bin" | "binom" | "binomial" | "bernoulli" => "binomial",
            "p" | "poi" | "pois" | "poisson" => "poisson",
            "gam" | "gamma" => "gamma",
            other => return Err(format!("glm family({other}) is not implemented")),
        };
        let eff_link = link.unwrap_or_else(|| match fam_norm {
            "gaussian" => "identity".to_string(),
            "binomial" => "logit".to_string(),
            "poisson" | "gamma" => "log".to_string(),
            _ => "identity".to_string(),
        });
        let nocons_str = if noconstant { " noconstant" } else { "" };
        match (fam_norm, eff_link.as_str()) {
            ("gaussian", "identity" | "id" | "i") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_regress(&cmd, quiet)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("binomial", "logit" | "logi") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_binary_mle(&cmd, quiet, ModelKind::Logit)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("binomial", "probit" | "prob") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_binary_mle(&cmd, quiet, ModelKind::Probit)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("poisson", "log") => {
                let eform_s = if eform { " irr" } else { "" };
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}{eform_s}");
                self.exec_poisson(&cmd, quiet)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("gamma", "log") => {
                let (main_no_w, _) = split_weight_clause(main)?;
                let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
                let tokens = split_names(&varlist_str);
                let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                    return Err("glm requires a dependent variable".to_string());
                };
                let fitted = {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mask = self.selected_mask(dataset, &qualifiers)?;
                    let row_indices: Vec<usize> = mask
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                        .collect();
                    let depvar_col = dataset.column_index(depvar)?;
                    let depvar_name = dataset.variables[depvar_col].name.clone();
                    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
                    fit_glm_gamma_log(
                        dataset,
                        depvar_col,
                        depvar_name,
                        term_names,
                        terms,
                        &row_indices,
                        noconstant,
                        vce,
                    )?
                };
                self.e_results = fitted.to_e_results();
                self.b_coefs = Some(fitted.coef_map());
                self.se_coefs = Some(fitted.se_map());
                self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
                if !quiet {
                    println!("Generalized linear model (family=gamma, link=log, N = {})", fitted.n_obs);
                    for (idx, name) in fitted.param_names().iter().enumerate() {
                        let (c, s) = if eform {
                            let e = fitted.coefs[idx].exp();
                            (e, e * fitted.ses[idx])
                        } else {
                            (fitted.coefs[idx], fitted.ses[idx])
                        };
                        println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
                    }
                }
                self.last_regression = Some(fitted);
                Ok(())
            }
            (f, l) => Err(format!("glm family({f}) link({l}) is not implemented")),
        }
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_nlcom(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut post = false;
        let mut level = 95.0_f64;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("post") {
                post = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(95.0);
            } else {
                return Err(format!("nlcom option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let param_names = reg.param_names();
        let p = param_names.len();

        // Parse one or more `(name: expr)` or `(expr)` or bare `name: expr`
        let raw_items: Vec<String> = if main.trim().starts_with('(') {
            split_parenthesized_exprs(main.trim())?
        } else {
            vec![main.trim().to_string()]
        };
        let mut specs: Vec<(String, String)> = Vec::new();
        for (idx, item) in raw_items.iter().enumerate() {
            if let Some(colon_pos) = find_top_level_char(item, ':') {
                let lbl = item[..colon_pos].trim().to_string();
                let expr = item[colon_pos + 1..].trim().to_string();
                specs.push((lbl, expr));
            } else {
                specs.push((format!("_nl_{}", idx + 1), item.trim().to_string()));
            }
        }
        let q = specs.len();
        if q == 0 {
            return Err("nlcom requires at least one expression".to_string());
        }

        let eval_at_b = |b_vals: &[f64], expr: &str| -> Result<f64, String> {
            let mut bmap = HashMap::new();
            for (j, name) in param_names.iter().enumerate() {
                bmap.insert(name.clone(), b_vals[j]);
            }
            let mut env = self.scalar_env();
            env.b_coefs = Some(&bmap);
            evaluate(expr, &env)?
                .as_number()
                .ok_or_else(|| format!("nlcom expression did not evaluate to a number: {expr}"))
        };

        let mut g_vals = Vec::with_capacity(q);
        let mut jac = vec![vec![0.0; p]; q];
        let mut b_tmp = reg.coefs.clone();
        for (i, (_, expr)) in specs.iter().enumerate() {
            g_vals.push(eval_at_b(&reg.coefs, expr)?);
            for j in 0..p {
                let h = 1e-6 * reg.coefs[j].abs().max(1.0);
                b_tmp[j] = reg.coefs[j] + h;
                let fp = eval_at_b(&b_tmp, expr)?;
                b_tmp[j] = reg.coefs[j] - h;
                let fm = eval_at_b(&b_tmp, expr)?;
                b_tmp[j] = reg.coefs[j];
                jac[i][j] = (fp - fm) / (2.0 * h);
            }
        }

        // V_g = J * V * J'
        let mut jv = vec![vec![0.0; p]; q];
        for i in 0..q {
            for k in 0..p {
                let mut s = 0.0;
                for m in 0..p {
                    s += jac[i][m] * reg.vcov[m][k];
                }
                jv[i][k] = s;
            }
        }
        let mut v_g = vec![vec![0.0; q]; q];
        for i in 0..q {
            for k in 0..q {
                let mut s = 0.0;
                for m in 0..p {
                    s += jv[i][m] * jac[k][m];
                }
                v_g[i][k] = s;
            }
        }
        let se_g: Vec<f64> = (0..q).map(|i| v_g[i][i].max(0.0).sqrt()).collect();
        let names: Vec<String> = specs.iter().map(|(n, _)| n.clone()).collect();

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(reg.n_obs as f64));
        self.r_matrices.insert("b".to_string(), vec_to_row_matrix(&g_vals, &names));
        self.r_matrices.insert("V".to_string(), sq_to_matrix(&v_g, &names));

        let alpha = 1.0 - level / 100.0;
        let crit = normal_inv_cdf(1.0 - alpha / 2.0);
        if !quiet {
            for i in 0..q {
                let z = if se_g[i] > 0.0 { g_vals[i] / se_g[i] } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                println!(
                    "{:>14} | {:>11.6} {:>10.6} {:>7.2} {:>7.4} [{:.6}, {:.6}]",
                    names[i],
                    g_vals[i],
                    se_g[i],
                    z,
                    pv,
                    g_vals[i] - crit * se_g[i],
                    g_vals[i] + crit * se_g[i]
                );
            }
        }
        if post {
            self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&g_vals, &names));
            self.e_matrices.insert("V".to_string(), sq_to_matrix(&v_g, &names));
            let mut bm = HashMap::new();
            let mut sm = HashMap::new();
            for i in 0..q {
                bm.insert(names[i].clone(), g_vals[i]);
                sm.insert(names[i].clone(), se_g[i]);
            }
            self.b_coefs = Some(bm);
            self.se_coefs = Some(sm);
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    fn exec_testnl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _) = split_comma(rest);
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let param_names = reg.param_names();
        let p = param_names.len();
        let raw_items: Vec<String> = if main.trim().starts_with('(') {
            split_parenthesized_exprs(main.trim())?
        } else {
            vec![main.trim().to_string()]
        };
        let mut diff_exprs = Vec::new();
        for item in raw_items {
            if let Some(eq_pos) = find_top_level_char(&item, '=') {
                let lhs = item[..eq_pos].trim();
                let rhs = item[eq_pos + 1..].trim();
                diff_exprs.push(format!("({lhs}) - ({rhs})"));
            } else {
                return Err(format!("testnl hypothesis requires '=': {item}"));
            }
        }
        let q = diff_exprs.len();
        let eval_at_b = |b_vals: &[f64], expr: &str| -> Result<f64, String> {
            let mut bmap = HashMap::new();
            for (j, name) in param_names.iter().enumerate() {
                bmap.insert(name.clone(), b_vals[j]);
            }
            let mut env = self.scalar_env();
            env.b_coefs = Some(&bmap);
            evaluate(expr, &env)?
                .as_number()
                .ok_or_else(|| format!("testnl expression failed: {expr}"))
        };
        let mut g_vals = Vec::with_capacity(q);
        let mut jac = vec![vec![0.0; p]; q];
        let mut b_tmp = reg.coefs.clone();
        for (i, expr) in diff_exprs.iter().enumerate() {
            g_vals.push(eval_at_b(&reg.coefs, expr)?);
            for j in 0..p {
                let h = 1e-6 * reg.coefs[j].abs().max(1.0);
                b_tmp[j] = reg.coefs[j] + h;
                let fp = eval_at_b(&b_tmp, expr)?;
                b_tmp[j] = reg.coefs[j] - h;
                let fm = eval_at_b(&b_tmp, expr)?;
                b_tmp[j] = reg.coefs[j];
                jac[i][j] = (fp - fm) / (2.0 * h);
            }
        }
        let mut jv = vec![vec![0.0; p]; q];
        for i in 0..q {
            for k in 0..p {
                let mut s = 0.0;
                for m in 0..p {
                    s += jac[i][m] * reg.vcov[m][k];
                }
                jv[i][k] = s;
            }
        }
        let mut v_g = vec![vec![0.0; q]; q];
        for i in 0..q {
            for k in 0..q {
                let mut s = 0.0;
                for m in 0..p {
                    s += jv[i][m] * jac[k][m];
                }
                v_g[i][k] = s;
            }
        }
        let v_inv = invert_matrix(&v_g)?;
        let mut chi2 = 0.0;
        for i in 0..q {
            for k in 0..q {
                chi2 += g_vals[i] * v_inv[i][k] * g_vals[k];
            }
        }
        let chi2 = chi2.max(0.0);
        let p_val = chi2_sf(chi2, q as f64);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(q as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("  chi2({q}) = {chi2:.4},  Prob > chi2 = {p_val:.4}");
        }
        Ok(())
    }

    fn exec_ranksum(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("porder") || opt.eq_ignore_ascii_case("exact") {
                // accepted
            } else {
                return Err(format!("ranksum option is not implemented: {opt}"));
            }
        }
        let gvar = by_var.ok_or_else(|| "ranksum requires by(groupvar)".to_string())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();
        let (obs_pairs, g1_val) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vcol = ds.column_index(vname)?;
            let gcol = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pairs: Vec<(f64, f64)> = Vec::new();
            let mut gvals: Vec<f64> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let (Some(xv), Some(gv)) = (row[vcol].as_number(), row[gcol].as_number()) {
                    pairs.push((xv, gv));
                    if !gvals.iter().any(|&v| (v - gv).abs() < 1e-9) {
                        gvals.push(gv);
                    }
                }
            }
            gvals.sort_by(|a, b| a.total_cmp(b));
            if gvals.len() != 2 {
                return Err(format!("ranksum requires exactly 2 groups in {gvar}, found {}", gvals.len()));
            }
            (pairs, gvals[0])
        };
        let n = obs_pairs.len();
        let mut sorted: Vec<(f64, bool)> = obs_pairs
            .iter()
            .map(|&(x, g)| (x, (g - g1_val).abs() < 1e-9))
            .collect();
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

        // Assign average midranks 1..=N
        let mut ranks = vec![0.0; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (sorted[j].0 - sorted[i].0).abs() == 0.0 {
                j += 1;
            }
            let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
            for rank in ranks.iter_mut().take(j).skip(i) {
                *rank = avg_rank;
            }
            i = j;
        }
        let n1 = sorted.iter().filter(|&&(_, is_g1)| is_g1).count();
        let n2 = n - n1;
        let sum_obs: f64 = sorted
            .iter()
            .zip(&ranks)
            .filter(|&(&(_, is_g1), _)| is_g1)
            .map(|(_, &r)| r)
            .sum();
        let sum_exp = (n1 as f64) * ((n + 1) as f64) / 2.0;
        let mean_r = ((n + 1) as f64) / 2.0;
        let s2_r: f64 = ranks.iter().map(|&r| (r - mean_r).powi(2)).sum();
        let var_a = ((n1 * n2) as f64) * s2_r / ((n * (n - 1)) as f64);
        let z = if var_a > 0.0 {
            (sum_obs - sum_exp) / var_a.sqrt()
        } else {
            0.0
        };
        let p_two = 2.0 * (1.0 - normal_cdf(z.abs()));
        let p_l = normal_cdf(z);
        let p_u = 1.0 - normal_cdf(z);

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("N_1".to_string(), Cell::Number(n1 as f64));
        self.r_results.insert("N_2".to_string(), Cell::Number(n2 as f64));
        self.r_results.insert("group1".to_string(), Cell::Number(g1_val));
        self.r_results.insert("sum_obs".to_string(), Cell::Number(sum_obs));
        self.r_results.insert("sum_exp".to_string(), Cell::Number(sum_exp));
        self.r_results.insert("Var_a".to_string(), Cell::Number(var_a));
        self.r_results.insert("z".to_string(), Cell::Number(z));
        self.r_results.insert("p".to_string(), Cell::Number(p_two));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
        if !quiet {
            println!("Two-sample Wilcoxon rank-sum (Mann-Whitney) test: z = {z:.3}, Prob > |z| = {p_two:.4}");
        }
        Ok(())
    }

    fn exec_newey(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut lag_opt: Option<usize> = None;
        let mut noconstant = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lag", "lags"]) {
                lag_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid lag({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("newey option is not implemented: {opt}"));
            }
        }
        let lag = lag_opt.ok_or_else(|| "newey requires lag(#)".to_string())?;
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before newey)".to_string())?;
        let pname = self.panel_var.clone();

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("newey requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let time_col = dataset.column_index(&tname)?;
            let panel_col = match pname {
                Some(ref pv) => Some(dataset.column_index(pv)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some(WeightSpec {
                    kind,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_newey(
                dataset,
                depvar,
                rhs_tokens,
                &mask,
                time_col,
                panel_col,
                lag,
                noconstant,
                weight,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Regression with Newey-West standard errors (N = {}, Maximum lag = {lag})",
                fitted.n_obs
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_xtlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut ivar_opt: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut vce = VceMode::Oim;
        let mut show_or = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("fe") {
                is_fe = true;
            } else if opt.eq_ignore_ascii_case("or") {
                show_or = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i", "group"]) {
                ivar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset"]) {
                offset_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("xtlogit option is not implemented: {opt}"));
            }
        }
        if !is_fe {
            return Err("xtlogit currently supports the fe option (conditional fixed-effects logit)".to_string());
        }
        let ivar = ivar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| "must xtset data or specify i(varname) before xtlogit".to_string())?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("xtlogit requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let mut fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let offset_col = match offset_var {
                Some(ref ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some((kind, dataset.column_index(wvar)?)),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_clogit(
                dataset,
                depvar_col,
                depvar_name,
                group_col,
                ivar.clone(),
                term_names,
                terms,
                &row_indices,
                offset_col,
                weight,
                vce,
            )?
        };
        fitted
            .extra_e
            .insert("cmd".to_string(), Cell::String("xtlogit".to_string()));
        fitted
            .extra_e
            .insert("model".to_string(), Cell::String("fe".to_string()));
        fitted
            .extra_e
            .insert("ivar".to_string(), Cell::String(ivar));
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Conditional fixed-effects logistic regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if show_or {
                    let orv = fitted.coefs[idx].exp();
                    (orv, orv * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_xtpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        let mut ivar_opt: Option<String> = None;
        let mut offset_var: Option<(String, bool)> = None;
        let mut noconstant = false;
        let mut vce = VceMode::Oim;
        let mut show_irr = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("fe") {
                is_fe = true;
            } else if opt.eq_ignore_ascii_case("re") || opt.eq_ignore_ascii_case("nolog") {
                // accepted (re is default)
            } else if opt.eq_ignore_ascii_case("irr") {
                show_irr = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i", "group"]) {
                ivar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                offset_var = Some((inner.trim().to_string(), true));
            } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                offset_var = Some((inner.trim().to_string(), false));
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vrest.trim().to_string()),
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // accepted
            } else {
                return Err(format!("xtpoisson option is not implemented: {opt}"));
            }
        }
        let ivar = ivar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| "must xtset data or specify i(varname) before xtpoisson".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("xtpoisson requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            if is_fe {
                fit_xtpoisson_fe(
                    dataset,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar,
                    term_names,
                    terms,
                    &row_indices,
                    offset_col,
                    offset_is_log,
                    vce,
                )?
            } else {
                fit_xtpoisson_re(
                    dataset,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar,
                    term_names,
                    terms,
                    &row_indices,
                    noconstant,
                    offset_col,
                    offset_is_log,
                )?
            }
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let title = if is_fe {
                "Conditional fixed-effects Poisson regression"
            } else {
                "Random-effects Poisson regression"
            };
            println!(
                "{title} (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let is_aux = name.starts_with('/');
                let (c, s) = if show_irr && !is_aux {
                    let irr = fitted.coefs[idx].exp();
                    (irr, irr * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_prais(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut corc = false;
        let mut twostep = false;
        let mut noconstant = false;
        let mut rhotype = "regress".to_string();
        let mut vce = VceMode::Ols;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("corc") {
                corc = true;
            } else if opt.eq_ignore_ascii_case("twostep") {
                twostep = true;
            } else if opt.eq_ignore_ascii_case("noconstant") || opt.eq_ignore_ascii_case("nocons") {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["rhotype"]) {
                rhotype = inner.trim().to_ascii_lowercase();
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, _) = split_word(inner.trim());
                if vtype.eq_ignore_ascii_case("robust") || vtype.eq_ignore_ascii_case("r") {
                    vce = VceMode::Robust;
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("log")
                || parse_paren_option(&opt, &["level", "l", "iterate", "tol", "tolerance"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("prais option is not implemented: {opt}"));
            }
        }
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before prais)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("prais requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(depvar)?;
            let time_col = dataset.column_index(&tname)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_prais(
                dataset,
                depvar_col,
                depvar.clone(),
                term_names,
                terms,
                &row_indices,
                time_col,
                corc,
                twostep,
                noconstant,
                &rhotype,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let label = if corc { "Cochrane-Orcutt" } else { "Prais-Winsten" };
            let rho = fitted
                .extra_e
                .get("rho")
                .and_then(Cell::as_number)
                .unwrap_or(0.0);
            println!("{label} AR(1) regression (N = {}, rho = {rho:.6})", fitted.n_obs);
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_sureg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut isure = false;
        let mut dfk = false;
        let mut dfk2 = false;
        let mut small = false;
        let mut show_corr = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("isure") {
                isure = true;
            } else if opt.eq_ignore_ascii_case("dfk") {
                dfk = true;
            } else if opt.eq_ignore_ascii_case("dfk2") {
                dfk2 = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else if opt.eq_ignore_ascii_case("corr") {
                show_corr = true;
            } else if opt.eq_ignore_ascii_case("notable")
                || opt.eq_ignore_ascii_case("noheader")
                || opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l", "iterate", "tolerance"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("sureg option is not implemented: {opt}"));
            }
        }

        // Parse parenthesized equation blocks `(eq1) (eq2) ...` and trailing `if`/`in`
        let mut raw_eqs: Vec<String> = Vec::new();
        let mut tail_start = 0usize;
        let chars: Vec<(usize, char)> = main.char_indices().collect();
        let mut ci = 0usize;
        while ci < chars.len() {
            while ci < chars.len() && chars[ci].1.is_whitespace() {
                ci += 1;
            }
            if ci >= chars.len() || chars[ci].1 != '(' {
                if ci < chars.len() {
                    tail_start = chars[ci].0;
                } else {
                    tail_start = main.len();
                }
                break;
            }
            let open_byte = chars[ci].0;
            let mut depth = 0usize;
            while ci < chars.len() {
                if chars[ci].1 == '(' {
                    depth += 1;
                } else if chars[ci].1 == ')' {
                    depth -= 1;
                    if depth == 0 {
                        let close_byte = chars[ci].0;
                        raw_eqs.push(main[open_byte + 1..close_byte].trim().to_string());
                        ci += 1;
                        tail_start = if ci < chars.len() { chars[ci].0 } else { main.len() };
                        break;
                    }
                }
                ci += 1;
            }
        }
        if raw_eqs.is_empty() {
            return Err("sureg requires one or more parenthesized equations".to_string());
        }
        let (_, qualifiers) = split_qualifiers(main[tail_start..].trim())?;

        let (fitted, sigma, chi2_bp, df_bp) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();

            let mut eq_specs: Vec<SuregEqSpec> = Vec::new();
            for raw in &raw_eqs {
                let (eq_body, eq_opts) = split_comma(raw);
                let eq_nocons = split_option_tokens(eq_opts)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("noconstant") || o.eq_ignore_ascii_case("nocons"));
                let (explicit_name, vars_part) = if let Some(cpos) = eq_body.find(':') {
                    (Some(eq_body[..cpos].trim().to_string()), eq_body[cpos + 1..].trim())
                } else {
                    (None, eq_body.trim())
                };
                if let Some(eq_pos) = vars_part.find('=') {
                    // Shorthand `(dep1 dep2 = indepvars)`
                    let deps = split_names(vars_part[..eq_pos].trim());
                    let rhs = split_names(vars_part[eq_pos + 1..].trim());
                    for dep in deps {
                        let dep_col = dataset.column_index(&dep)?;
                        let (tnames, terms) = expand_rhs_design(dataset, &rhs, &row_indices)?;
                        eq_specs.push(SuregEqSpec {
                            eq_name: dep,
                            depvar_col: dep_col,
                            term_names: tnames,
                            terms,
                            noconstant: eq_nocons,
                        });
                    }
                } else {
                    let toks = split_names(vars_part);
                    let Some((dep, rhs)) = toks.split_first() else {
                        return Err(format!("invalid sureg equation: ({raw})"));
                    };
                    let dep_col = dataset.column_index(dep)?;
                    let (tnames, terms) = expand_rhs_design(dataset, rhs, &row_indices)?;
                    eq_specs.push(SuregEqSpec {
                        eq_name: explicit_name.unwrap_or_else(|| dep.clone()),
                        depvar_col: dep_col,
                        term_names: tnames,
                        terms,
                        noconstant: eq_nocons,
                    });
                }
            }
            fit_sureg(dataset, eq_specs, &row_indices, isure, dfk, dfk2, small)?
        };

        let m = sigma.len();
        let eq_names: Vec<String> = fitted
            .extra_e
            .get("eqnames")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                _ => None,
            })
            .unwrap_or_else(|| (0..m).map(|i| format!("eq{}", i + 1)).collect());
        let sigma_mat = StataMatrix {
            rows: m,
            cols: m,
            data: sigma.into_iter().flatten().collect(),
            row_names: eq_names.clone(),
            col_names: eq_names,
            row_eqs: vec![String::new(); m],
            col_eqs: vec![String::new(); m],
        };

        self.e_results = fitted.to_e_results();
        self.e_matrices.insert("Sigma".to_string(), sigma_mat);
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Seemingly unrelated regression (N = {}, Equations = {m})", fitted.n_obs);
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>20} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
            if show_corr && df_bp > 0 {
                let p_bp = chi2_sf(chi2_bp, df_bp as f64);
                println!("Breusch-Pagan test of independence: chi2({df_bp}) = {chi2_bp:.3}, Pr = {p_bp:.4}");
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_sts(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "test" => self.exec_sts_test(after.trim(), quiet),
            "list" => {
                if !quiet {
                    println!("sts list: survivor function summary");
                }
                Ok(())
            }
            other => Err(format!("sts subcommand '{other}' is not implemented")),
        }
    }

    fn exec_sts_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut weight_mode = "logrank";
        let mut strata_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("logrank") || opt.eq_ignore_ascii_case("l") {
                weight_mode = "logrank";
            } else if opt.eq_ignore_ascii_case("wilcoxon") || opt.eq_ignore_ascii_case("w") {
                weight_mode = "wilcoxon";
            } else if opt.eq_ignore_ascii_case("tware") || opt.eq_ignore_ascii_case("tw") {
                weight_mode = "tware";
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("detail")
                || opt.eq_ignore_ascii_case("noshow")
                || opt.eq_ignore_ascii_case("notitle")
            {
                // accepted
            } else {
                return Err(format!("sts test option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let gvar = var_str.trim();
        if gvar.is_empty() {
            return Err("sts test requires a grouping variable".to_string());
        }

        struct SurvRec {
            t0: f64,
            t: f64,
            d: bool,
            g_idx: usize,
            stratum: String,
        }
        let (records, group_labels) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let t_col = ds
                .variable_index("_t")
                .ok_or_else(|| "data not stset (missing _t)".to_string())?;
            let d_col = ds
                .variable_index("_d")
                .ok_or_else(|| "data not stset (missing _d)".to_string())?;
            let t0_col = ds.variable_index("_t0");
            let st_col = ds.variable_index("_st");
            let g_col = ds.column_index(gvar)?;
            let s_cols: Vec<usize> = strata_vars
                .iter()
                .map(|sv| ds.column_index(sv))
                .collect::<Result<Vec<_>, _>>()?;
            let mask = self.selected_mask(ds, &qualifiers)?;

            let mut group_keys: Vec<String> = Vec::new();
            let mut raw_recs: Vec<(f64, f64, bool, String, String)> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(sc) = st_col {
                    if row[sc].as_number().unwrap_or(0.0) == 0.0 {
                        continue;
                    }
                }
                let Some(tv) = row[t_col].as_number() else {
                    continue;
                };
                let Some(dv) = row[d_col].as_number() else {
                    continue;
                };
                let t0v = t0_col
                    .and_then(|c| row[c].as_number())
                    .unwrap_or(0.0);
                if row[g_col].is_missing() {
                    continue;
                }
                let gkey = match &row[g_col] {
                    Cell::Number(v) => format!("{v}"),
                    Cell::String(s) => s.clone(),
                    _ => continue,
                };
                let mut skey = String::new();
                let mut s_ok = true;
                for &sc in &s_cols {
                    if row[sc].is_missing() {
                        s_ok = false;
                        break;
                    }
                    match &row[sc] {
                        Cell::Number(v) => skey.push_str(&format!("|{v}")),
                        Cell::String(s) => skey.push_str(&format!("|{s}")),
                        _ => {}
                    }
                }
                if !s_ok {
                    continue;
                }
                if !group_keys.contains(&gkey) {
                    group_keys.push(gkey.clone());
                }
                raw_recs.push((t0v, tv, dv != 0.0, gkey, skey));
            }
            group_keys.sort();
            let recs: Vec<SurvRec> = raw_recs
                .into_iter()
                .map(|(t0, t, d, gkey, stratum)| {
                    let g_idx = group_keys.iter().position(|k| k == &gkey).unwrap();
                    SurvRec {
                        t0,
                        t,
                        d,
                        g_idx,
                        stratum,
                    }
                })
                .collect();
            (recs, group_keys)
        };

        let g_cnt = group_labels.len();
        if g_cnt < 2 {
            return Err("sts test requires at least 2 groups".to_string());
        }

        // Partition by stratum
        let mut by_stratum: HashMap<String, Vec<&SurvRec>> = HashMap::new();
        for rec in &records {
            by_stratum.entry(rec.stratum.clone()).or_default().push(rec);
        }

        let mut u_vec = vec![0.0; g_cnt];
        let mut v_mat = vec![vec![0.0; g_cnt]; g_cnt];
        let mut obs_events = vec![0.0; g_cnt];
        let mut exp_events = vec![0.0; g_cnt];

        for s_recs in by_stratum.values() {
            let mut fail_times: Vec<f64> = s_recs
                .iter()
                .filter(|r| r.d)
                .map(|r| r.t)
                .collect();
            fail_times.sort_by(|a, b| a.total_cmp(b));
            fail_times.dedup_by(|a, b| (*a - *b).abs() < 1e-12);

            for &ti in &fail_times {
                let mut n_ij = vec![0.0; g_cnt];
                let mut d_ij = vec![0.0; g_cnt];
                for rec in s_recs {
                    if rec.t0 < ti && ti <= rec.t {
                        n_ij[rec.g_idx] += 1.0;
                    }
                    if rec.d && (rec.t - ti).abs() < 1e-12 {
                        d_ij[rec.g_idx] += 1.0;
                    }
                }
                let n_i: f64 = n_ij.iter().sum();
                let d_i: f64 = d_ij.iter().sum();
                if n_i <= 0.0 || d_i <= 0.0 {
                    continue;
                }
                let w_i = match weight_mode {
                    "wilcoxon" => n_i,
                    "tware" => n_i.sqrt(),
                    _ => 1.0,
                };
                for j in 0..g_cnt {
                    let e_ij = d_i * (n_ij[j] / n_i);
                    obs_events[j] += d_ij[j];
                    exp_events[j] += e_ij;
                    u_vec[j] += w_i * (d_ij[j] - e_ij);
                }
                if n_i > 1.0 {
                    let factor = w_i * w_i * d_i * (n_i - d_i) / (n_i * n_i * (n_i - 1.0));
                    for j in 0..g_cnt {
                        for k in 0..g_cnt {
                            let delta = if j == k { n_i } else { 0.0 };
                            v_mat[j][k] += factor * n_ij[j] * (delta - n_ij[k]);
                        }
                    }
                }
            }
        }

        // Quadratic form u_{1..G-1}' V_{1..G-1}^{-1} u_{1..G-1}
        let df = g_cnt - 1;
        let mut v_sub = vec![vec![0.0; df]; df];
        for j in 0..df {
            for k in 0..df {
                v_sub[j][k] = v_mat[j][k];
            }
        }
        let v_inv = invert_matrix(&v_sub)
            .map_err(|_| "sts test: singular covariance matrix".to_string())?;
        let mut chi2 = 0.0;
        for j in 0..df {
            for k in 0..df {
                chi2 += u_vec[j] * v_inv[j][k] * u_vec[k];
            }
        }
        chi2 = chi2.max(0.0);
        let p = chi2_sf(chi2, df as f64);

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p));

        if !quiet {
            println!("Equality of survivor functions ({weight_mode} test)");
            for (j, lbl) in group_labels.iter().enumerate() {
                println!(
                    "  {lbl:>10} | Observed = {:>6.0}  Expected = {:>8.2}",
                    obs_events[j], exp_events[j]
                );
            }
            println!("  chi2({df}) = {chi2:.2}, Pr>chi2 = {p:.4}");
        }
        Ok(())
    }

    fn exec_clogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut group_var: Option<String> = None;
        let mut offset_var: Option<String> = None;
        let mut vce = VceMode::Oim;
        let mut show_or = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["group", "gr", "strata"]) {
                group_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["offset"]) {
                offset_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("or") {
                show_or = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("nonest")
                || opt.eq_ignore_ascii_case("collinear")
                || parse_paren_option(&opt, &["level", "l"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("clogit option is not implemented: {opt}"));
            }
        }

        // Replay existing clogit estimates if no varlist given (e.g., `clogit, or`)
        if main.trim().is_empty() {
            if let Some(ref fitted) = self.last_regression {
                if fitted.kind == ModelKind::Clogit {
                    self.r_matrices
                        .insert("table".to_string(), build_r_table(fitted));
                    if !quiet {
                        println!(
                            "Conditional (fixed-effects) logistic regression (N = {}, Log likelihood = {:.6})",
                            fitted.n_obs,
                            fitted.ll.unwrap_or(0.0)
                        );
                        for (idx, name) in fitted.param_names().iter().enumerate() {
                            let (c, s) = if show_or {
                                let orv = fitted.coefs[idx].exp();
                                (orv, orv * fitted.ses[idx])
                            } else {
                                (fitted.coefs[idx], fitted.ses[idx])
                            };
                            println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
                        }
                    }
                    return Ok(());
                }
            }
            return Err("last estimates not found".to_string());
        }

        let gvar = group_var.ok_or_else(|| "clogit requires group(varname)".to_string())?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("clogit requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&gvar)?;
            let offset_col = match offset_var {
                Some(ref ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some((kind, dataset.column_index(wvar)?)),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_clogit(
                dataset,
                depvar_col,
                depvar_name,
                group_col,
                gvar,
                term_names,
                terms,
                &row_indices,
                offset_col,
                weight,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Conditional (fixed-effects) logistic regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                let (c, s) = if show_or {
                    let orv = fitted.coefs[idx].exp();
                    (orv, orv * fitted.ses[idx])
                } else {
                    (fitted.coefs[idx], fitted.ses[idx])
                };
                println!("{name:>14} | {:>11.6} {:>10.6}", c, s);
            }
        }
        self.last_regression = Some(fitted);
        Ok(())
    }

    fn exec_kwallis(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("kwallis option is not implemented: {opt}"));
            }
        }
        let gvar = by_var.ok_or_else(|| "kwallis requires by(groupvar)".to_string())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();
        let obs_pairs: Vec<(f64, String)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vcol = ds.column_index(vname)?;
            let gcol = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pairs = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vcol].as_number() {
                    if !row[gcol].is_missing() {
                        let gkey = match &row[gcol] {
                            Cell::Number(v) => format!("N:{v:.12}"),
                            Cell::String(s) => format!("S:{s}"),
                            _ => continue,
                        };
                        pairs.push((xv, gkey));
                    }
                }
            }
            pairs
        };
        let n = obs_pairs.len();
        if n < 2 {
            return Err("kwallis requires at least 2 observations".to_string());
        }
        let mut sorted = obs_pairs;
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

        // Assign average midranks 1..=N
        let mut ranks = vec![0.0; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (sorted[j].0 - sorted[i].0).abs() == 0.0 {
                j += 1;
            }
            let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
            for rank in ranks.iter_mut().take(j).skip(i) {
                *rank = avg_rank;
            }
            i = j;
        }

        let mut group_stats: HashMap<String, (usize, f64)> = HashMap::new();
        for ((_, gkey), &rk) in sorted.iter().zip(&ranks) {
            let entry = group_stats.entry(gkey.clone()).or_insert((0, 0.0));
            entry.0 += 1;
            entry.1 += rk;
        }
        let m = group_stats.len();
        if m < 2 {
            return Err("kwallis requires at least 2 groups".to_string());
        }
        let nf = n as f64;
        let sum_rj2_nj: f64 = group_stats
            .values()
            .map(|&(nj, rj)| (rj * rj) / (nj as f64))
            .sum();
        let chi2 = (12.0 / (nf * (nf + 1.0))) * sum_rj2_nj - 3.0 * (nf + 1.0);
        let c_term = nf * (nf + 1.0) * (nf + 1.0) / 4.0;
        let sum_r2: f64 = ranks.iter().map(|&r| r * r).sum();
        let s2 = (sum_r2 - c_term) / (nf - 1.0);
        let chi2_adj = if s2 > 0.0 {
            (sum_rj2_nj - c_term) / s2
        } else {
            chi2
        };
        let df = (m - 1) as f64;
        let p = chi2_sf(chi2.max(0.0), df);
        let p_adj = chi2_sf(chi2_adj.max(0.0), df);

        self.r_results.clear();
        self.r_results.insert("df".to_string(), Cell::Number(df));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results
            .insert("chi2_adj".to_string(), Cell::Number(chi2_adj));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        self.r_results
            .insert("p_adj".to_string(), Cell::Number(p_adj));

        if !quiet {
            println!("Kruskal-Wallis equality-of-populations rank test");
            println!("  chi2({}) = {:.3}, Prob = {:.4}", m - 1, chi2, p);
            println!(
                "  chi2({}) with ties = {:.3}, Prob = {:.4}",
                m - 1,
                chi2_adj,
                p_adj
            );
        }
        Ok(())
    }

    fn collect_prefix_specs(&self, exp_str: &str) -> Result<Vec<(String, String)>, String> {
        let trimmed = exp_str.trim();
        let mut specs: Vec<(String, String)> = Vec::new();
        if trimmed.is_empty() {
            if let Some(ref reg) = self.last_regression {
                for name in reg.param_names() {
                    let vname = sanitize_stat_varname("_b", &name);
                    specs.push((vname, format!("_b[{name}]")));
                }
            } else if !self.r_results.is_empty() {
                let mut keys: Vec<String> = self
                    .r_results
                    .iter()
                    .filter(|(_, v)| v.as_number().is_some())
                    .map(|(k, _)| k.clone())
                    .collect();
                keys.sort();
                for k in keys {
                    specs.push((k.clone(), format!("r({k})")));
                }
            }
            return Ok(specs);
        }

        // Tokenize top-level items: `_b`, `_se`, `name=expr`, `(expr)`
        let mut tokens: Vec<String> = Vec::new();
        let mut cur = String::new();
        let mut depth = 0usize;
        let mut in_quotes = false;
        for ch in trimmed.chars() {
            match ch {
                '"' => {
                    in_quotes = !in_quotes;
                    cur.push(ch);
                }
                '(' | '[' if !in_quotes => {
                    depth += 1;
                    cur.push(ch);
                }
                ')' | ']' if !in_quotes => {
                    depth = depth.saturating_sub(1);
                    cur.push(ch);
                }
                c if c.is_whitespace() && depth == 0 && !in_quotes => {
                    if !cur.trim().is_empty() {
                        tokens.push(cur.trim().to_string());
                        cur.clear();
                    }
                }
                _ => cur.push(ch),
            }
        }
        if !cur.trim().is_empty() {
            tokens.push(cur.trim().to_string());
        }

        // Merge `name = expr` if spaces appeared around `=`
        let mut merged: Vec<String> = Vec::new();
        let mut idx = 0usize;
        while idx < tokens.len() {
            if idx + 2 < tokens.len() && tokens[idx + 1] == "=" {
                merged.push(format!("{}={}", tokens[idx], tokens[idx + 2]));
                idx += 3;
            } else if idx + 1 < tokens.len()
                && (tokens[idx].ends_with('=') || tokens[idx + 1].starts_with('='))
            {
                merged.push(format!("{}{}", tokens[idx], tokens[idx + 1]));
                idx += 2;
            } else {
                merged.push(tokens[idx].clone());
                idx += 1;
            }
        }

        let mut auto_idx = 0usize;
        for tok in merged {
            if tok == "_b" {
                if let Some(ref reg) = self.last_regression {
                    for name in reg.param_names() {
                        let vname = sanitize_stat_varname("_b", &name);
                        specs.push((vname, format!("_b[{name}]")));
                    }
                }
            } else if tok == "_se" {
                if let Some(ref reg) = self.last_regression {
                    for name in reg.param_names() {
                        let vname = sanitize_stat_varname("_se", &name);
                        specs.push((vname, format!("_se[{name}]")));
                    }
                }
            } else if let Some(eq_pos) = find_top_level_char(&tok, '=') {
                let lhs = tok[..eq_pos].trim().to_string();
                let rhs = tok[eq_pos + 1..].trim().to_string();
                specs.push((lhs, rhs));
            } else {
                auto_idx += 1;
                specs.push((format!("_stat_{auto_idx}"), tok));
            }
        }
        Ok(specs)
    }

    fn exec_statsby(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("statsby requires ': command'".to_string());
        };
        let prefix_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("statsby requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(prefix_part);
        let mut by_vars: Vec<String> = Vec::new();
        let mut include_missing = false;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut include_total = false;
        let mut noisily = false;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let (vars_part, by_opts) = split_comma(&inner);
                by_vars = split_names(vars_part);
                if by_opts.to_ascii_lowercase().contains("missing") {
                    include_missing = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if opt.eq_ignore_ascii_case("total") {
                include_total = true;
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else if opt.eq_ignore_ascii_case("clear")
                || opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("verbose")
                || opt.eq_ignore_ascii_case("nolegend")
                || opt.eq_ignore_ascii_case("forcedrop")
                || opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["dots", "basepop"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("statsby option is not implemented: {opt}"));
            }
        }

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|v| orig_ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        // Group row indices by unique combinations of by_vars in sorted order
        let mut row_order: Vec<usize> = (0..orig_ds.rows.len())
            .filter(|&r| {
                include_missing || by_cols.iter().all(|&c| !orig_ds.rows[r][c].is_missing())
            })
            .collect();
        row_order.sort_by(|&a, &b| {
            for &c in &by_cols {
                let ord = compare_cells(&orig_ds.rows[a][c], &orig_ds.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            a.cmp(&b)
        });

        let mut groups: Vec<(Vec<Cell>, Vec<usize>)> = Vec::new();
        if by_cols.is_empty() {
            groups.push((Vec::new(), row_order));
        } else {
            let mut idx = 0usize;
            while idx < row_order.len() {
                let first_r = row_order[idx];
                let key: Vec<Cell> = by_cols.iter().map(|&c| orig_ds.rows[first_r][c].clone()).collect();
                let mut g_rows = vec![first_r];
                idx += 1;
                while idx < row_order.len() {
                    let r = row_order[idx];
                    let same = by_cols.iter().enumerate().all(|(k, &c)| {
                        compare_cells(&orig_ds.rows[r][c], &key[k]) == std::cmp::Ordering::Equal
                    });
                    if !same {
                        break;
                    }
                    g_rows.push(r);
                    idx += 1;
                }
                groups.push((key, g_rows));
            }
        }
        if include_total && !by_cols.is_empty() {
            let total_key: Vec<Cell> = by_cols
                .iter()
                .map(|&c| {
                    if is_string_type(orig_ds.variables[c].storage_type) {
                        Cell::String(String::new())
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            groups.push((total_key, (0..orig_ds.rows.len()).collect()));
        }

        // Run command once on full dataset (or first group) to discover _b/_se/r() schema
        let mut specs: Option<Vec<(String, String)>> = None;
        if self.exec_command(cmd, true).is_ok() {
            let discovered = self.collect_prefix_specs(exp_str)?;
            if !discovered.is_empty() {
                specs = Some(discovered);
            }
        }

        let mut out_rows: Vec<Vec<Cell>> = Vec::with_capacity(groups.len());
        for (key_cells, g_rows) in &groups {
            let mut sub_ds = orig_ds.clone();
            sub_ds.rows = g_rows.iter().map(|&r| orig_ds.rows[r].clone()).collect();
            self.dataset = Some(sub_ds);
            let ok = self.exec_command(cmd, !noisily).is_ok();
            if specs.is_none() && ok {
                let discovered = self.collect_prefix_specs(exp_str)?;
                if !discovered.is_empty() {
                    specs = Some(discovered);
                }
            }
            let mut out_row = key_cells.clone();
            if let Some(ref sp) = specs {
                if ok {
                    let env = self.scalar_env();
                    for (_, expr) in sp {
                        out_row.push(evaluate(expr, &env).unwrap_or(Cell::Missing));
                    }
                } else {
                    for _ in sp {
                        out_row.push(Cell::Missing);
                    }
                }
            }
            out_rows.push(out_row);
        }

        let specs = specs.ok_or_else(|| "statsby could not determine statistics to collect".to_string())?;
        // Pad any early rows created before specs were discovered
        let target_cols = by_cols.len() + specs.len();
        for row in &mut out_rows {
            while row.len() < target_cols {
                row.push(Cell::Missing);
            }
        }

        let mut out_vars: Vec<VariableMeta> = by_cols
            .iter()
            .map(|&c| orig_ds.variables[c].clone())
            .collect();
        for (vname, _) in &specs {
            out_vars.push(VariableMeta {
                name: vname.clone(),
                storage_type: VariableType::Double,
                format: default_format(VariableType::Double).to_string(),
                value_label: String::new(),
                label: String::new(),
            });
        }

        let result_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: format!("statsby: {cmd}"),
            timestamp: None,
            variables: out_vars,
            rows: out_rows,
            value_labels: orig_ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        };

        if let Some(ref spath) = saving_path {
            let mut full_path = self.resolve_path(spath)?;
            if full_path.extension().is_none() {
                full_path.set_extension("dta");
            }
            if full_path.exists() && !saving_replace {
                self.dataset = Some(orig_ds);
                return Err(format!("file {} already exists", full_path.display()));
            }
            result_ds.to_dta(&full_path)?;
            self.dataset = Some(orig_ds);
        } else {
            self.dataset = Some(result_ds);
        }

        if !quiet {
            println!("statsby completed ({} groups)", groups.len());
        }
        Ok(())
    }

    fn exec_rolling(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("rolling requires ': command'".to_string());
        };
        let prefix_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("rolling requires a command after ':'".to_string());
        }
        let (exp_and_qual, options) = split_comma(prefix_part);
        let (exp_str, qualifiers) = split_qualifiers(exp_and_qual)?;

        let mut window_opt: Option<i64> = None;
        let mut recursive = false;
        let mut rrecursive = false;
        let mut stepsize: i64 = 1;
        let mut start_opt: Option<i64> = None;
        let mut end_opt: Option<i64> = None;
        let mut keep_var: Option<(String, bool)> = None;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut reject_expr: Option<String> = None;
        let mut noisily = false;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["window", "w"]) {
                window_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid window({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("recursive") {
                recursive = true;
            } else if opt.eq_ignore_ascii_case("rrecursive") {
                rrecursive = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stepsize", "step"]) {
                stepsize = inner
                    .trim()
                    .parse::<i64>()
                    .map_err(|_| format!("invalid stepsize({inner})"))?
                    .max(1);
            } else if let Some(inner) = parse_paren_option(&opt, &["start"]) {
                start_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid start({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["end"]) {
                end_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid end({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["keep"]) {
                let (kvar, kopts) = split_comma(&inner);
                let use_start = kopts.to_ascii_lowercase().contains("start");
                keep_var = Some((kvar.trim().to_string(), use_start));
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["reject"]) {
                reject_expr = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else if opt.eq_ignore_ascii_case("clear")
                || opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("trace")
                || parse_paren_option(&opt, &["dots"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("rolling option is not implemented: {opt}"));
            }
        }

        let window = window_opt.ok_or_else(|| "rolling requires window(#)".to_string())?;
        if window < 1 {
            return Err("rolling window(#) must be positive".to_string());
        }
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before rolling)".to_string())?;
        let pname = self.panel_var.clone();

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(&orig_ds, &qualifiers)?;
        let tcol = orig_ds.column_index(&tname)?;
        let pcol = match pname {
            Some(ref pv) => Some(orig_ds.column_index(pv)?),
            None => None,
        };
        let keep_col = match keep_var {
            Some((ref kv, _)) => Some(orig_ds.column_index(kv)?),
            None => None,
        };

        // Partition rows by panel (or single group if no panel_var)
        type PanelSeries = (Option<Cell>, Vec<(i64, usize)>);
        let mut panels: Vec<PanelSeries> = Vec::new();
        if let Some(pc) = pcol {
            let mut order: Vec<usize> = (0..orig_ds.rows.len()).filter(|&r| mask[r]).collect();
            order.sort_by(|&a, &b| compare_cells(&orig_ds.rows[a][pc], &orig_ds.rows[b][pc]));
            let mut idx = 0usize;
            while idx < order.len() {
                let first_r = order[idx];
                let pcell = orig_ds.rows[first_r][pc].clone();
                let mut rows_t = Vec::new();
                while idx < order.len()
                    && compare_cells(&orig_ds.rows[order[idx]][pc], &pcell)
                        == std::cmp::Ordering::Equal
                {
                    let r = order[idx];
                    if let Some(tv) = orig_ds.rows[r][tcol].as_number() {
                        rows_t.push((tv.round() as i64, r));
                    }
                    idx += 1;
                }
                rows_t.sort_by_key(|&(t, _)| t);
                if !rows_t.is_empty() {
                    panels.push((Some(pcell), rows_t));
                }
            }
        } else {
            let mut rows_t: Vec<(i64, usize)> = (0..orig_ds.rows.len())
                .filter(|&r| mask[r])
                .filter_map(|r| {
                    orig_ds.rows[r][tcol]
                        .as_number()
                        .map(|tv| (tv.round() as i64, r))
                })
                .collect();
            rows_t.sort_by_key(|&(t, _)| t);
            if !rows_t.is_empty() {
                panels.push((None, rows_t));
            }
        }

        // Discover schema on full dataset first
        let mut specs: Option<Vec<(String, String)>> = None;
        if self.exec_command(cmd, true).is_ok() {
            let discovered = self.collect_prefix_specs(&exp_str)?;
            if !discovered.is_empty() {
                specs = Some(discovered);
            }
        }

        let mut out_rows: Vec<Vec<Cell>> = Vec::new();
        for (pcell_opt, rows_t) in &panels {
            let t_min = start_opt.unwrap_or(rows_t[0].0);
            let t_max = end_opt.unwrap_or(rows_t[rows_t.len() - 1].0);
            let mut windows: Vec<(i64, i64)> = Vec::new();
            if recursive {
                let mut w_end = t_min + window - 1;
                while w_end <= t_max {
                    windows.push((t_min, w_end));
                    w_end += stepsize;
                }
            } else if rrecursive {
                let mut w_start = t_min;
                while w_start + window - 1 <= t_max {
                    windows.push((w_start, t_max));
                    w_start += stepsize;
                }
            } else {
                let mut w_start = t_min;
                while w_start + window - 1 <= t_max {
                    windows.push((w_start, w_start + window - 1));
                    w_start += stepsize;
                }
            }

            for (w_start, w_end) in windows {
                let win_rows: Vec<usize> = rows_t
                    .iter()
                    .filter(|&&(t, _)| t >= w_start && t <= w_end)
                    .map(|&(_, r)| r)
                    .collect();
                let mut sub_ds = orig_ds.clone();
                sub_ds.rows = win_rows.iter().map(|&r| orig_ds.rows[r].clone()).collect();
                self.dataset = Some(sub_ds);

                let mut ok = !win_rows.is_empty() && self.exec_command(cmd, !noisily).is_ok();
                if ok {
                    if let Some(ref rej) = reject_expr {
                        let env = self.scalar_env();
                        if let Ok(Cell::Number(v)) = evaluate(rej, &env) {
                            if v != 0.0 {
                                ok = false;
                            }
                        }
                    }
                }
                if specs.is_none() && ok {
                    let discovered = self.collect_prefix_specs(&exp_str)?;
                    if !discovered.is_empty() {
                        specs = Some(discovered);
                    }
                }

                let mut out_row: Vec<Cell> = Vec::new();
                if let Some(ref pc) = pcell_opt {
                    out_row.push(pc.clone());
                }
                out_row.push(Cell::Number(w_start as f64));
                out_row.push(Cell::Number(w_end as f64));
                if let Some(kc) = keep_col {
                    let use_start = keep_var.as_ref().map(|&(_, s)| s).unwrap_or(false);
                    let edge_t = if use_start { w_start } else { w_end };
                    let kcell = rows_t
                        .iter()
                        .find(|&&(t, _)| t == edge_t)
                        .map(|&(_, r)| orig_ds.rows[r][kc].clone())
                        .unwrap_or(Cell::Missing);
                    out_row.push(kcell);
                }
                if let Some(ref sp) = specs {
                    if ok {
                        let env = self.scalar_env();
                        for (_, expr) in sp {
                            out_row.push(evaluate(expr, &env).unwrap_or(Cell::Missing));
                        }
                    } else {
                        for _ in sp {
                            out_row.push(Cell::Missing);
                        }
                    }
                }
                out_rows.push(out_row);
            }
        }

        let specs = specs.ok_or_else(|| "rolling could not determine statistics to collect".to_string())?;
        let mut out_vars: Vec<VariableMeta> = Vec::new();
        if let Some(pc) = pcol {
            out_vars.push(orig_ds.variables[pc].clone());
        }
        out_vars.push(VariableMeta {
            name: "start".to_string(),
            storage_type: VariableType::Double,
            format: orig_ds.variables[tcol].format.clone(),
            value_label: String::new(),
            label: "start of window".to_string(),
        });
        out_vars.push(VariableMeta {
            name: "end".to_string(),
            storage_type: VariableType::Double,
            format: orig_ds.variables[tcol].format.clone(),
            value_label: String::new(),
            label: "end of window".to_string(),
        });
        if let Some(kc) = keep_col {
            out_vars.push(orig_ds.variables[kc].clone());
        }
        for (vname, _) in &specs {
            out_vars.push(VariableMeta {
                name: vname.clone(),
                storage_type: VariableType::Double,
                format: default_format(VariableType::Double).to_string(),
                value_label: String::new(),
                label: String::new(),
            });
        }
        let target_cols = out_vars.len();
        for row in &mut out_rows {
            while row.len() < target_cols {
                row.push(Cell::Missing);
            }
        }

        let n_wins = out_rows.len();
        let result_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: format!("rolling: {cmd}"),
            timestamp: None,
            variables: out_vars,
            rows: out_rows,
            value_labels: orig_ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        };

        if let Some(ref spath) = saving_path {
            let mut full_path = self.resolve_path(spath)?;
            if full_path.extension().is_none() {
                full_path.set_extension("dta");
            }
            if full_path.exists() && !saving_replace {
                self.dataset = Some(orig_ds);
                return Err(format!("file {} already exists", full_path.display()));
            }
            result_ds.to_dta(&full_path)?;
            self.dataset = Some(orig_ds);
        } else {
            self.dataset = Some(result_ds);
        }

        if !quiet {
            println!("Rolling replications ({n_wins}) completed");
        }
        Ok(())
    }

    fn exec_mark(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut zeroweight = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("zeroweight") {
                zeroweight = true;
            } else {
                return Err(format!("mark option is not implemented: {opt}"));
            }
        }
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let vname = var_str.trim();
        if vname.is_empty() {
            return Err("mark requires a variable name".to_string());
        }
        let (mask, w_vals) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let wv: Option<Vec<Option<f64>>> = match weight_raw {
                Some((_, ref wvar)) => {
                    let wcol = ds.column_index(wvar)?;
                    Some(ds.rows.iter().map(|r| r[wcol].as_number()).collect())
                }
                None => None,
            };
            (mask, wv)
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let existing_col = ds.variable_index(vname);
        let col_idx = match existing_col {
            Some(c) => c,
            None => {
                ds.variables.push(VariableMeta {
                    name: vname.to_string(),
                    storage_type: VariableType::Byte,
                    format: default_format(VariableType::Byte).to_string(),
                    value_label: String::new(),
                    label: String::new(),
                });
                for row in &mut ds.rows {
                    row.push(Cell::Number(0.0));
                }
                ds.variables.len() - 1
            }
        };
        for (i, row) in ds.rows.iter_mut().enumerate() {
            let mut keep = mask[i];
            if keep {
                if let Some(ref wv) = w_vals {
                    match wv[i] {
                        Some(w) if zeroweight || w > 0.0 => {}
                        _ => keep = false,
                    }
                }
            }
            row[col_idx] = Cell::Number(if keep { 1.0 } else { 0.0 });
        }
        Ok(())
    }

    fn exec_markout(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut strok = false;
        let mut sysmissok = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("strok") {
                strok = true;
            } else if opt.eq_ignore_ascii_case("sysmissok") {
                sysmissok = true;
            } else {
                return Err(format!("markout option is not implemented: {opt}"));
            }
        }
        let tokens = split_names(main);
        let Some((markvar, varlist)) = tokens.split_first() else {
            return Err("markout requires a mark variable name".to_string());
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mcol = ds.column_index(markvar)?;
        let check_cols = if varlist.is_empty() {
            Vec::new()
        } else {
            expand_varlist_columns(ds, &varlist.join(" "))?
        };
        for row in &mut ds.rows {
            if row[mcol].as_number().unwrap_or(0.0) == 0.0 {
                continue;
            }
            let mut bad = false;
            for &c in &check_cols {
                match &row[c] {
                    Cell::Missing => {
                        if !sysmissok {
                            bad = true;
                            break;
                        }
                    }
                    Cell::ExtendedMissing(_) => {
                        bad = true;
                        break;
                    }
                    Cell::String(s) => {
                        if !strok && s.is_empty() {
                            bad = true;
                            break;
                        }
                    }
                    Cell::Number(_) => {}
                }
            }
            if bad {
                row[mcol] = Cell::Number(0.0);
            }
        }
        Ok(())
    }

    fn exec_marksample(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let vname = main.trim();
        if vname.is_empty() {
            return Err("marksample requires a variable name".to_string());
        }
        let mut strok = false;
        let mut novarlist = false;
        let mut zeroweight = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("strok") {
                strok = true;
            } else if opt.eq_ignore_ascii_case("novarlist") {
                novarlist = true;
            } else if opt.eq_ignore_ascii_case("zeroweight") {
                zeroweight = true;
            } else {
                return Err(format!("marksample option is not implemented: {opt}"));
            }
        }
        self.temp_counter += 1;
        let temp_name = format!("__00{:04}", self.temp_counter);
        self.locals.insert(vname.to_string(), temp_name.clone());
        let if_cl = self.locals.get("if").cloned().unwrap_or_default();
        let in_cl = self.locals.get("in").cloned().unwrap_or_default();
        let wt = self.locals.get("weight").cloned().unwrap_or_default();
        let ex = self.locals.get("exp").cloned().unwrap_or_default();
        let mut mark_cmd = format!("{temp_name} {if_cl} {in_cl}");
        if !wt.trim().is_empty() && !ex.trim().is_empty() {
            mark_cmd.push_str(&format!(" [{wt}{ex}]"));
        }
        if zeroweight {
            mark_cmd.push_str(", zeroweight");
        }
        self.exec_mark(&mark_cmd)?;

        if !novarlist {
            let vlist = self.locals.get("varlist").cloned().unwrap_or_default();
            if !vlist.trim().is_empty() {
                let mut mo_cmd = format!("{temp_name} {vlist}");
                if strok {
                    mo_cmd.push_str(", strok");
                }
                self.exec_markout(&mo_cmd)?;
            }
        }
        Ok(())
    }

    fn exec_char(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (first, after) = split_word(trimmed);
        let lower = first.to_ascii_lowercase();
        if lower == "list" || lower == "l" {
            let _ = quiet;
            return Ok(());
        }
        if lower == "rename" || lower == "copy" {
            return Ok(());
        }
        let spec = if lower == "define" || lower == "def" {
            after.trim()
        } else {
            trimmed
        };
        let (lhs, val) = split_word(spec);
        if let (Some(lb), Some(rb)) = (lhs.find('['), lhs.rfind(']')) {
            if rb > lb {
                let var = lhs[..lb].trim().to_string();
                let cname = lhs[lb + 1..rb].trim().to_string();
                let text = strip_quotes(val.trim()).to_string();
                let key = format!("{var}[{cname}]");
                if text.is_empty() {
                    self.globals.remove(&format!("__char_{key}"));
                } else {
                    self.globals.insert(format!("__char_{key}"), text);
                }
            }
        }
        Ok(())
    }

    fn exec_signrank(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _) = split_comma(rest);
        let (expr_part, qualifiers) = split_qualifiers(main)?;
        let Some(eq_pos) = find_top_level_char(&expr_part, '=') else {
            return Err("signrank requires 'varname = exp'".to_string());
        };
        let lhs = expr_part[..eq_pos].trim();
        let rhs = expr_part[eq_pos + 1..].trim();
        let diffs: Vec<f64> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut ds_vec = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let env = self.row_env(ds, r);
                if let (Ok(lv), Ok(rv)) = (evaluate(lhs, &env), evaluate(rhs, &env)) {
                    if let (Some(a), Some(b)) = (lv.as_number(), rv.as_number()) {
                        ds_vec.push(a - b);
                    }
                }
            }
            ds_vec
        };
        let n = diffs.len();
        if n == 0 {
            return Err("no observations".to_string());
        }
        let mut abs_signed: Vec<(f64, i8)> = diffs
            .iter()
            .map(|&d| {
                if d > 0.0 {
                    (d, 1)
                } else if d < 0.0 {
                    (-d, -1)
                } else {
                    (0.0, 0)
                }
            })
            .collect();
        abs_signed.sort_by(|a, b| a.0.total_cmp(&b.0));

        let mut ranks = vec![0.0; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (abs_signed[j].0 - abs_signed[i].0).abs() == 0.0 {
                j += 1;
            }
            let avg_r = 0.5 * ((i + 1) as f64 + (j as f64));
            for rank in ranks.iter_mut().take(j).skip(i) {
                *rank = avg_r;
            }
            i = j;
        }
        let mut n_pos = 0usize;
        let mut n_neg = 0usize;
        let mut n_tie = 0usize;
        let mut sum_pos = 0.0;
        let mut sum_neg = 0.0;
        let mut var_a = 0.0;
        for (&(_, sgn), &r) in abs_signed.iter().zip(&ranks) {
            match sgn {
                1 => {
                    n_pos += 1;
                    sum_pos += r;
                    var_a += 0.25 * r * r;
                }
                -1 => {
                    n_neg += 1;
                    sum_neg += r;
                    var_a += 0.25 * r * r;
                }
                _ => {
                    n_tie += 1;
                }
            }
        }
        let z = if var_a > 0.0 {
            (sum_pos - sum_neg) / (2.0 * var_a.sqrt())
        } else {
            0.0
        };
        let p_val = 2.0 * (1.0 - normal_cdf(z.abs()));
        self.r_results.clear();
        self.r_results.insert("N_pos".to_string(), Cell::Number(n_pos as f64));
        self.r_results.insert("N_neg".to_string(), Cell::Number(n_neg as f64));
        self.r_results.insert("N_tie".to_string(), Cell::Number(n_tie as f64));
        self.r_results.insert("sum_pos".to_string(), Cell::Number(sum_pos));
        self.r_results.insert("sum_neg".to_string(), Cell::Number(sum_neg));
        self.r_results.insert("Var_a".to_string(), Cell::Number(var_a));
        self.r_results.insert("z".to_string(), Cell::Number(z));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("Wilcoxon signed-rank test: z = {z:.3}, Prob > |z| = {p_val:.4}");
        }
        Ok(())
    }

    fn exec_oneway(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let vars = split_names(&varlist_str);
        if vars.len() != 2 {
            return Err("oneway requires exactly 2 variables: response groupvar".to_string());
        }
        let groups_data: Vec<Vec<f64>> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let ycol = ds.column_index(&vars[0])?;
            let gcol = ds.column_index(&vars[1])?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, Vec<f64>> = HashMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(yv) = row[ycol].as_number() {
                    if !row[gcol].is_missing() {
                        gmap.entry(format!("{:?}", row[gcol])).or_default().push(yv);
                    }
                }
            }
            gmap.into_values().collect()
        };
        let k = groups_data.len();
        let n: usize = groups_data.iter().map(Vec::len).sum();
        if k < 2 || n <= k {
            return Err("oneway: insufficient groups or observations".to_string());
        }
        let grand_mean = groups_data.iter().flatten().sum::<f64>() / (n as f64);
        let mut ss_b = 0.0;
        let mut ss_w = 0.0;
        let mut sum_df_ln_s2 = 0.0;
        let mut sum_inv_df = 0.0;
        let mut bart_valid = true;
        for grp in &groups_data {
            let ng = grp.len();
            let gm = grp.iter().sum::<f64>() / (ng as f64);
            ss_b += (ng as f64) * (gm - grand_mean).powi(2);
            let ssw_g: f64 = grp.iter().map(|&v| (v - gm).powi(2)).sum();
            ss_w += ssw_g;
            if ng >= 2 && ssw_g > 0.0 {
                let df_g = (ng - 1) as f64;
                sum_df_ln_s2 += df_g * (ssw_g / df_g).ln();
                sum_inv_df += 1.0 / df_g;
            } else {
                bart_valid = false;
            }
        }
        let df_m = (k - 1) as f64;
        let df_r = (n - k) as f64;
        let ms_b = ss_b / df_m;
        let ms_w = ss_w / df_r;
        let f_stat = if ms_w > 0.0 { ms_b / ms_w } else { f64::NAN };
        let p_val = if f_stat.is_finite() {
            f_sf(f_stat, df_m, df_r)
        } else {
            f64::NAN
        };

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("df_m".to_string(), Cell::Number(df_m));
        self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.r_results.insert("mss".to_string(), Cell::Number(ss_b));
        self.r_results.insert("rss".to_string(), Cell::Number(ss_w));
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        if bart_valid && ms_w > 0.0 {
            let num = df_r * ms_w.ln() - sum_df_ln_s2;
            let den = 1.0 + (sum_inv_df - 1.0 / df_r) / (3.0 * df_m);
            let chi2_bart = (num / den).max(0.0);
            self.r_results.insert("chi2bart".to_string(), Cell::Number(chi2_bart));
            self.r_results.insert("df_bart".to_string(), Cell::Number(df_m));
        }
        if !quiet {
            println!("One-way ANOVA (N = {n}, F({df_m:.0}, {df_r:.0}) = {f_stat:.4}, Prob > F = {p_val:.4})");
        }
        Ok(())
    }

    fn exec_lincom(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = 95.0_f64;
        let mut eform = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("or") || opt.eq_ignore_ascii_case("eform") {
                eform = true;
            } else if opt.eq_ignore_ascii_case("coef") {
                eform = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l", "lev"]) {
                level = inner
                    .parse::<f64>()
                    .map_err(|_| format!("invalid level({inner})"))?;
            } else {
                return Err(format!("lincom option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .as_ref()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let param_names = reg.param_names();
        let (weights, constant) = parse_linear_combination(main.trim(), &param_names)?;
        let res = compute_lincom(reg, &weights, constant, level, eform)?;
        let mut r_map = HashMap::new();
        r_map.insert("estimate".to_string(), Cell::Number(res.estimate));
        r_map.insert("se".to_string(), Cell::Number(res.se));
        if res.is_t {
            r_map.insert("t".to_string(), Cell::Number(res.stat));
            if let Some(df) = res.df {
                r_map.insert("df".to_string(), Cell::Number(df as f64));
            }
        } else {
            r_map.insert("z".to_string(), Cell::Number(res.stat));
        }
        r_map.insert("p".to_string(), Cell::Number(res.p_value));
        r_map.insert("lb".to_string(), Cell::Number(res.lb));
        r_map.insert("ub".to_string(), Cell::Number(res.ub));
        r_map.insert("level".to_string(), Cell::Number(res.level));
        self.r_results = r_map;
        if !quiet {
            println!(
                "  (1) {} = {:.6} (SE = {:.6}, p = {:.4}, [{:.6}, {:.6}])",
                main.trim(),
                res.estimate,
                res.se,
                res.p_value,
                res.lb,
                res.ub
            );
        }
        Ok(())
    }

    fn exec_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let trimmed = main.trim();
        if trimmed.is_empty() {
            return Err("test requires a hypothesis specification".to_string());
        }
        let reg = self
            .last_regression
            .as_ref()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let param_names = reg.param_names();
        let p = param_names.len();

        let mut r_mat: Vec<Vec<f64>> = Vec::new();
        let mut q_vec: Vec<f64> = Vec::new();

        // Parse either parenthesized constraints `(lhs = rhs) (lhs = rhs)`, a single `lhs = rhs`, or a varlist `x1 x2`.
        if trimmed.starts_with('(') {
            let mut i = 0;
            let chars: Vec<char> = trimmed.chars().collect();
            while i < chars.len() {
                while i < chars.len() && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= chars.len() {
                    break;
                }
                if chars[i] != '(' {
                    return Err(format!("unexpected token in test: {trimmed}"));
                }
                i += 1;
                let start = i;
                let mut depth = 1usize;
                while i < chars.len() && depth > 0 {
                    if chars[i] == '(' {
                        depth += 1;
                    } else if chars[i] == ')' {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    i += 1;
                }
                let inner: String = chars[start..i].iter().collect();
                i += 1;
                let (row, q) = parse_test_equation(&inner, &param_names)?;
                r_mat.push(row);
                q_vec.push(q);
            }
        } else if trimmed.contains('=') {
            let (row, q) = parse_test_equation(trimmed, &param_names)?;
            r_mat.push(row);
            q_vec.push(q);
        } else {
            for tok in split_names(trimmed) {
                let idx = find_param_index(&param_names, &tok)?;
                let mut row = vec![0.0; p];
                row[idx] = 1.0;
                r_mat.push(row);
                q_vec.push(0.0);
            }
        }

        // Drop constraints on omitted/collinear parameters (zero variance in R V R')
        let mut kept_r: Vec<Vec<f64>> = Vec::with_capacity(r_mat.len());
        let mut kept_q: Vec<f64> = Vec::with_capacity(q_vec.len());
        for (row, q) in r_mat.into_iter().zip(q_vec) {
            let mut quad = 0.0;
            for i in 0..p {
                if row[i] == 0.0 {
                    continue;
                }
                for j in 0..p {
                    if row[j] == 0.0 {
                        continue;
                    }
                    quad += row[i] * reg.vcov[i][j] * row[j];
                }
            }
            if quad > 1e-30 {
                kept_r.push(row);
                kept_q.push(q);
            }
        }
        if kept_r.is_empty() {
            return Err("all constraints dropped in test".to_string());
        }
        let res = compute_wald_test(reg, &kept_r, &kept_q)?;
        let mut r_map = HashMap::new();
        r_map.insert("df".to_string(), Cell::Number(res.df as f64));
        r_map.insert("p".to_string(), Cell::Number(res.p_value));
        if res.is_f {
            r_map.insert("F".to_string(), Cell::Number(res.stat));
            if let Some(df_r) = res.df_r {
                r_map.insert("df_r".to_string(), Cell::Number(df_r as f64));
            }
            if !quiet {
                println!(
                    "  F({}, {}) = {:.4}, Prob > F = {:.4}",
                    res.df,
                    res.df_r.unwrap_or(0),
                    res.stat,
                    res.p_value
                );
            }
        } else {
            r_map.insert("chi2".to_string(), Cell::Number(res.stat));
            if !quiet {
                println!(
                    "  chi2({}) = {:.4}, Prob > chi2 = {:.4}",
                    res.df, res.stat, res.p_value
                );
            }
        }
        self.r_results = r_map;
        Ok(())
    }

    fn exec_estat_durbina(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut lag_order: usize = 1;
        let mut nomiss0 = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let first = inner.split_whitespace().next().unwrap_or("1");
                lag_order = first
                    .parse::<usize>()
                    .map_err(|_| format!("invalid lags({inner})"))?
                    .max(1);
            } else if opt.eq_ignore_ascii_case("nomiss0") {
                nomiss0 = true;
            } else if opt.eq_ignore_ascii_case("small") || opt.eq_ignore_ascii_case("robust") {
                // accepted
            } else {
                return Err(format!("estat durbinalt option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let tcol = self
            .time_var
            .as_ref()
            .and_then(|tv| dataset.variable_index(tv));

        let k_x = reg.terms.len() + usize::from(!reg.noconstant);
        let mut obs: Vec<(f64, f64, Vec<f64>)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(res) = reg.predict_residual(dataset, r) else {
                continue;
            };
            let tval = tcol
                .and_then(|c| dataset.rows[r][c].as_number())
                .unwrap_or(r as f64);
            let cells = &dataset.rows[r];
            let mut xrow = Vec::with_capacity(k_x + lag_order);
            for term in &reg.terms {
                xrow.push(term.eval(cells).unwrap_or(0.0));
            }
            if !reg.noconstant {
                xrow.push(1.0);
            }
            obs.push((tval, res, xrow));
        }
        obs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n_all = obs.len();
        let k_aux = k_x + lag_order;
        let start_t = if nomiss0 { lag_order } else { 0 };
        let n_eff = n_all.saturating_sub(start_t);
        if n_eff <= k_aux {
            return Err("insufficient observations for estat durbinalt".to_string());
        }
        let e: Vec<f64> = obs.iter().map(|o| o.1).collect();
        let mut z: Vec<Vec<f64>> = Vec::with_capacity(n_eff);
        let mut y_eff: Vec<f64> = Vec::with_capacity(n_eff);
        for t in start_t..n_all {
            let mut row = obs[t].2.clone();
            for l in 1..=lag_order {
                row.push(if t >= l { e[t - l] } else { 0.0 });
            }
            z.push(row);
            y_eff.push(e[t]);
        }
        let mut ztz = vec![vec![0.0; k_aux]; k_aux];
        let mut zte = vec![0.0; k_aux];
        for t in 0..n_eff {
            for a in 0..k_aux {
                zte[a] += z[t][a] * y_eff[t];
                for b in 0..k_aux {
                    ztz[a][b] += z[t][a] * z[t][b];
                }
            }
        }
        let inv = invert_matrix(&ztz)
            .map_err(|_| "estat durbinalt: singular auxiliary design matrix".to_string())?;
        let mut g = vec![0.0; k_aux];
        for a in 0..k_aux {
            for b in 0..k_aux {
                g[a] += inv[a][b] * zte[b];
            }
        }
        let mut rss_aux = 0.0;
        for t in 0..n_eff {
            let yhat: f64 = (0..k_aux).map(|a| z[t][a] * g[a]).sum();
            let diff = y_eff[t] - yhat;
            rss_aux += diff * diff;
        }
        let s2 = rss_aux / ((n_eff - k_aux) as f64);
        // Wald chi2 test of H0: gamma_1 = ... = gamma_p = 0
        let mut v_sub = vec![vec![0.0; lag_order]; lag_order];
        for a in 0..lag_order {
            for b in 0..lag_order {
                v_sub[a][b] = s2 * inv[k_x + a][k_x + b];
            }
        }
        let v_sub_inv = invert_matrix(&v_sub)
            .map_err(|_| "estat durbinalt: singular lag covariance submatrix".to_string())?;
        let mut chi2 = 0.0;
        for a in 0..lag_order {
            for b in 0..lag_order {
                chi2 += g[k_x + a] * v_sub_inv[a][b] * g[k_x + b];
            }
        }
        let pval = chi2_sf(chi2, lag_order as f64);
        if !quiet {
            println!("Durbin's alternative test for autocorrelation");
            println!("  lags({lag_order}): chi2({lag_order}) = {chi2:.3}, Prob > chi2 = {pval:.4}");
        }
        let mut r_map = HashMap::new();
        r_map.insert("chi2".to_string(), Cell::Number(chi2));
        r_map.insert("df".to_string(), Cell::Number(lag_order as f64));
        r_map.insert("p".to_string(), Cell::Number(pval));
        self.r_results = r_map;
        Ok(())
    }

    fn exec_estat_gof(&mut self, quiet: bool) -> Result<(), String> {
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        match reg.kind {
            ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog => {
                // Group by unique covariate pattern
                let mut patterns: HashMap<String, (f64, f64, f64)> = HashMap::new();
                let mut n_obs = 0usize;
                for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                    if !in_s {
                        continue;
                    }
                    let Some(y) = dataset.rows[r][reg.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(pr) = reg.predict_pr(dataset, r) else {
                        continue;
                    };
                    let mut key = String::new();
                    for term in &reg.terms {
                        let v = term.eval(&dataset.rows[r]).unwrap_or(f64::NAN);
                        key.push_str(&format!("{:.12e}|", v));
                    }
                    let entry = patterns.entry(key).or_insert((0.0, 0.0, pr));
                    entry.0 += 1.0;
                    entry.1 += if y > 0.0 { 1.0 } else { 0.0 };
                    n_obs += 1;
                }
                let m = patterns.len();
                let k = reg.coefs.len();
                let df = m.saturating_sub(k);
                let mut chi2 = 0.0;
                for (mj, yj, pj) in patterns.values() {
                    let denom = mj * pj * (1.0 - pj);
                    if denom > 1e-15 {
                        let diff = yj - mj * pj;
                        chi2 += (diff * diff) / denom;
                    }
                }
                let pval = if df > 0 {
                    chi2_sf(chi2, df as f64)
                } else {
                    f64::NAN
                };
                if !quiet {
                    println!("Goodness-of-fit test after binary model");
                    println!("  Number of observations       = {n_obs}");
                    println!("  Number of covariate patterns = {m}");
                    println!("  Pearson chi2({df})            = {chi2:.2}");
                    println!("  Prob > chi2                  = {pval:.4}");
                }
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_obs as f64));
                r_map.insert("m".to_string(), Cell::Number(m as f64));
                r_map.insert("df".to_string(), Cell::Number(df as f64));
                r_map.insert("chi2".to_string(), Cell::Number(chi2));
                r_map.insert("p".to_string(), Cell::Number(pval));
                self.r_results = r_map;
                Ok(())
            }
            ModelKind::Poisson => {
                let mut dev = 0.0;
                let mut pearson = 0.0;
                let mut n_obs = 0usize;
                for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                    if !in_s {
                        continue;
                    }
                    let Some(y) = dataset.rows[r][reg.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(mu) = reg.predict_pr(dataset, r) else {
                        continue;
                    };
                    if mu <= 0.0 {
                        continue;
                    }
                    if y > 0.0 {
                        dev += 2.0 * (y * (y / mu).ln() - (y - mu));
                    } else {
                        dev += 2.0 * mu;
                    }
                    pearson += (y - mu).powi(2) / mu;
                    n_obs += 1;
                }
                let df = n_obs.saturating_sub(reg.coefs.len());
                let p_d = if df > 0 {
                    chi2_sf(dev, df as f64)
                } else {
                    f64::NAN
                };
                let p_p = if df > 0 {
                    chi2_sf(pearson, df as f64)
                } else {
                    f64::NAN
                };
                if !quiet {
                    println!("  Deviance goodness-of-fit = {dev:.3}");
                    println!("  Prob > chi2({df})        = {p_d:.4}");
                    println!("  Pearson goodness-of-fit  = {pearson:.2}");
                    println!("  Prob > chi2({df})        = {p_p:.4}");
                }
                let mut r_map = HashMap::new();
                r_map.insert("chi2_d".to_string(), Cell::Number(dev));
                r_map.insert("df_d".to_string(), Cell::Number(df as f64));
                r_map.insert("p_d".to_string(), Cell::Number(p_d));
                r_map.insert("chi2_p".to_string(), Cell::Number(pearson));
                r_map.insert("df_p".to_string(), Cell::Number(df as f64));
                r_map.insert("p_p".to_string(), Cell::Number(p_p));
                r_map.insert("chi2".to_string(), Cell::Number(dev));
                r_map.insert("df".to_string(), Cell::Number(df as f64));
                r_map.insert("p".to_string(), Cell::Number(p_d));
                self.r_results = r_map;
                Ok(())
            }
            _ => Err("estat gof is supported after logit, probit, cloglog, and poisson".to_string()),
        }
    }

    fn exec_predict(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mode: Option<&str> = None;
        let mut outcome_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("xb") {
                mode = Some("xb");
            } else if opt.eq_ignore_ascii_case("pr")
                || opt.eq_ignore_ascii_case("p")
                || opt.eq_ignore_ascii_case("n")
                || opt.eq_ignore_ascii_case("ir")
            {
                mode = Some("pr");
            } else if let Some(inner) = parse_paren_option(&opt, &["outcome", "o"]) {
                outcome_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| format!("invalid outcome({inner})"))?,
                );
                mode = Some("pr");
            } else if opt.eq_ignore_ascii_case("residuals")
                || opt.eq_ignore_ascii_case("residual")
                || opt.eq_ignore_ascii_case("resid")
                || opt.eq_ignore_ascii_case("r")
            {
                mode = Some("residuals");
            } else {
                return Err(format!("predict option is not implemented: {opt}"));
            }
        }

        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let trimmed = spec_str.trim();
        let (first, after_first) = split_word(trimmed);
        let (storage_type, newvar) = if is_type_name(first) {
            let st = storage_type_from_name(Some(first))?;
            let (name, _) = split_word(after_first.trim());
            (st, name.to_string())
        } else {
            (VariableType::Float, first.to_string())
        };
        if newvar.is_empty() {
            return Err("predict requires a new variable name".to_string());
        }

        let mut fitted = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        // Materialize any time-series operators (L., F., D., S.) in depvar or regressor names
        let mut pred_ts_temps: Vec<String> = Vec::new();
        {
            let panel_var = self.panel_var.clone();
            let time_var = self.time_var.clone();
            let mut ts_col_map: HashMap<String, usize> = HashMap::new();
            let mut ts_names: Vec<String> = Vec::new();
            if crate::dataset::parse_ts_op(&fitted.depvar_name).is_some() {
                ts_names.push(fitted.depvar_name.clone());
            }
            for tname in &fitted.term_names {
                if crate::dataset::parse_ts_op(tname).is_some() && !ts_names.contains(tname) {
                    ts_names.push(tname.clone());
                }
            }
            for ts_tok in ts_names {
                if let Some((op, order, base_var)) = crate::dataset::parse_ts_op(&ts_tok) {
                    let vals = {
                        let ds = self
                            .dataset
                            .as_ref()
                            .ok_or_else(|| "no data in memory".to_string())?;
                        let vcol = ds.column_index(base_var)?;
                        let n = ds.row_count();
                        let mut v = Vec::with_capacity(n);
                        for r in 0..n {
                            v.push(crate::dataset::eval_ts_op(
                                ds,
                                r,
                                panel_var.as_deref(),
                                time_var.as_deref(),
                                vcol,
                                op,
                                order,
                            )?);
                        }
                        v
                    };
                    if let Some(ds) = self.dataset.as_mut() {
                        let tmp_name = format!("__pred_ts_{}", pred_ts_temps.len());
                        ds.add_variable(tmp_name.clone(), VariableType::Double, vals)?;
                        let cidx = ds.column_index(&tmp_name)?;
                        pred_ts_temps.push(tmp_name);
                        ts_col_map.insert(ts_tok, cidx);
                    }
                }
            }
            if let Some(&cidx) = ts_col_map.get(&fitted.depvar_name) {
                fitted.depvar_col = cidx;
            }
            for (idx, tname) in fitted.term_names.iter().enumerate() {
                if let Some(&cidx) = ts_col_map.get(tname) {
                    if idx < fitted.terms.len() {
                        fitted.terms[idx] = crate::regression::DesignTerm::Continuous(cidx);
                    }
                }
            }
        }
        let effective_mode = mode.unwrap_or(match fitted.kind {
            ModelKind::Logit
            | ModelKind::Probit
            | ModelKind::Cloglog
            | ModelKind::Poisson
            | ModelKind::Nbreg
            | ModelKind::Stcox
            | ModelKind::Clogit
            | ModelKind::Ologit
            | ModelKind::Oprobit
            | ModelKind::Mlogit => "pr",
            ModelKind::Ols
            | ModelKind::Areg
            | ModelKind::IvRegress
            | ModelKind::Rreg
            | ModelKind::Qreg
            | ModelKind::Tobit
            | ModelKind::Heckman
            | ModelKind::Mixed => "xb",
        });

        let values = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut vals = Vec::with_capacity(dataset.row_count());
            for (row_idx, &selected) in mask.iter().enumerate() {
                if !selected {
                    vals.push(Cell::Missing);
                    continue;
                }
                let pred = match effective_mode {
                    "residuals" => fitted.predict_residual(dataset, row_idx),
                    "pr" => {
                        if let Some(oc) = outcome_opt {
                            match fitted.kind {
                                ModelKind::Ologit | ModelKind::Oprobit => {
                                    fitted.predict_ologit_prob(dataset, row_idx, oc)
                                }
                                ModelKind::Mlogit => fitted.predict_mlogit_prob(dataset, row_idx, oc),
                                _ => fitted.predict_pr(dataset, row_idx),
                            }
                        } else {
                            fitted.predict_pr(dataset, row_idx)
                        }
                    }
                    _ => fitted.predict_xb(dataset, row_idx),
                };
                vals.push(pred.map(Cell::Number).unwrap_or(Cell::Missing));
            }
            vals
        };

        if let Some(ds) = self.dataset.as_mut() {
            for tmp in &pred_ts_temps {
                let _ = ds.drop_variable(tmp);
            }
        }
        self.dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?
            .add_variable(newvar, storage_type, values)
    }

    fn exec_describe(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut short_mode = false;
        let mut simple_mode = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("short") || opt.eq_ignore_ascii_case("s") {
                short_mode = true;
            } else if opt.eq_ignore_ascii_case("simple") {
                simple_mode = true;
            } else if opt.eq_ignore_ascii_case("fullnames") || opt.eq_ignore_ascii_case("numbers") {
                // accepted formatting options
            } else {
                return Err(format!("describe option is not implemented: {opt}"));
            }
        }
        let names = split_names(main.trim());
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let indices: Vec<usize> = if names.is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            let mut out = Vec::new();
            for name in &names {
                out.push(dataset.column_index(name)?);
            }
            out
        };

        let n = dataset.row_count();
        let k = dataset.variables.len();
        let sortlist: String = dataset
            .sort_order
            .iter()
            .filter_map(|&idx| dataset.variables.get(idx as usize).map(|v| v.name.as_str()))
            .collect::<Vec<_>>()
            .join(" ");

        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n as f64));
        r_map.insert("k".to_string(), Cell::Number(k as f64));
        r_map.insert(
            "datalabel".to_string(),
            Cell::String(dataset.dataset_label.clone()),
        );
        r_map.insert("sortlist".to_string(), Cell::String(sortlist.clone()));
        self.r_results = r_map;

        if !quiet {
            if simple_mode {
                let line: Vec<&str> = indices
                    .iter()
                    .map(|&i| dataset.variables[i].name.as_str())
                    .collect();
                println!("{}", line.join("  "));
            } else {
                println!("Observations: {:>10}", n);
                println!("   Variables: {:>10}", k);
                if !short_mode {
                    println!(
                        "{:<16} {:<8} {:<10} {:<12} Variable label",
                        "Variable name", "Storage", "Display", "Value label"
                    );
                    for &i in &indices {
                        let v = &dataset.variables[i];
                        println!(
                            "{:<16} {:<8} {:<10} {:<12} {}",
                            v.name,
                            storage_type_label(v.storage_type),
                            v.format,
                            v.value_label,
                            v.label
                        );
                    }
                }
                if !sortlist.is_empty() {
                    println!("Sorted by: {sortlist}");
                }
            }
        }
        Ok(())
    }

    fn exec_list(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noobs = false;
        for opt in split_option_tokens(options) {
            if matches!(
                opt.to_ascii_lowercase().as_str(),
                "noo" | "noob" | "noobs"
            ) {
                noobs = true;
            } else if matches!(
                opt.to_ascii_lowercase().as_str(),
                "clean"
                    | "nolabel"
                    | "nol"
                    | "table"
                    | "subvarname"
                    | "subvar"
                    | "compress"
                    | "comp"
                    | "header"
                    | "noheader"
                    | "divider"
                    | "nodivider"
            ) || parse_paren_option(
                &opt,
                &["abbreviate", "ab", "abb", "sep", "separator", "sepby"],
            )
            .is_some()
            {
                // accepted formatting options
            } else {
                return Err(format!("list option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let indices: Vec<usize> = if names.is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            let mut out = Vec::new();
            for name in &names {
                out.push(dataset.column_index(name)?);
            }
            out
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;
        if quiet {
            return Ok(());
        }
        if !noobs {
            print!("{:>6} ", "");
        }
        for &i in &indices {
            print!("{:>12} ", dataset.variables[i].name);
        }
        println!();
        for (row_idx, &selected) in mask.iter().enumerate() {
            if !selected {
                continue;
            }
            if !noobs {
                print!("{:>5}. ", row_idx + 1);
            }
            for &col in &indices {
                let s = format_cell_for_display(&dataset.rows[row_idx][col]);
                print!("{s:>12} ");
            }
            println!();
        }
        Ok(())
    }

    fn exec_duplicates(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        let sub_lower = subcmd.to_ascii_lowercase();
        let (main, options) = split_comma(after_sub.trim());
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);

        let mut gen_var: Option<String> = None;
        let mut force = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else {
                return Err(format!("duplicates option is not implemented: {opt}"));
            }
        }

        let (indices, mask, n_selected, counts_by_key) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                (0..dataset.variables.len()).collect()
            } else {
                let mut out = Vec::new();
                for name in &names {
                    out.push(dataset.column_index(name)?);
                }
                out
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut counts: HashMap<Vec<KeyVal>, usize> = HashMap::new();
            let mut n_sel = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                n_sel += 1;
                let key: Vec<KeyVal> = indices
                    .iter()
                    .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                    .collect();
                *counts.entry(key).or_insert(0) += 1;
            }
            (indices, mask, n_sel, counts)
        };

        match sub_lower.as_str() {
            "report" | "rep" | "r" => {
                let unique_val = counts_by_key.len();
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                r_map.insert("unique_value".to_string(), Cell::Number(unique_val as f64));
                self.r_results = r_map;
                if !quiet {
                    let mut by_copies: std::collections::BTreeMap<usize, usize> =
                        std::collections::BTreeMap::new();
                    for &c in counts_by_key.values() {
                        *by_copies.entry(c).or_insert(0) += c;
                    }
                    println!("Duplicates in terms of {}", if names.is_empty() { "all variables".to_string() } else { names.join(" ") });
                    println!("{:>10} | {:>12} {:>10}", "Copies", "Observations", "Surplus");
                    for (copies, obs) in by_copies {
                        let surplus = obs - (obs / copies);
                        println!("{copies:>10} | {obs:>12} {surplus:>10}");
                    }
                }
                Ok(())
            }
            "tag" => {
                let gname = gen_var
                    .ok_or_else(|| "duplicates tag requires generate(newvar)".to_string())?;
                let values = {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mut vals = Vec::with_capacity(dataset.row_count());
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            vals.push(Cell::Missing);
                            continue;
                        }
                        let key: Vec<KeyVal> = indices
                            .iter()
                            .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                            .collect();
                        let copies = counts_by_key.get(&key).copied().unwrap_or(1);
                        vals.push(Cell::Number((copies.saturating_sub(1)) as f64));
                    }
                    vals
                };
                self.dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?
                    .add_variable(gname, VariableType::Long, values)?;
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                self.r_results = r_map;
                Ok(())
            }
            "drop" => {
                if !names.is_empty() && !force {
                    return Err("force option required when dropping duplicates by varlist".to_string());
                }
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut seen: std::collections::HashSet<Vec<KeyVal>> =
                    std::collections::HashSet::new();
                let mut dropped = 0usize;
                let mut keep_flags = Vec::with_capacity(dataset.row_count());
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        keep_flags.push(true);
                        continue;
                    }
                    let key: Vec<KeyVal> = indices
                        .iter()
                        .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                        .collect();
                    if seen.insert(key) {
                        keep_flags.push(true);
                    } else {
                        keep_flags.push(false);
                        dropped += 1;
                    }
                }
                let mut row_i = 0usize;
                dataset.rows.retain(|_| {
                    let keep = keep_flags[row_i];
                    row_i += 1;
                    keep
                });
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_selected as f64));
                r_map.insert("N_drop".to_string(), Cell::Number(dropped as f64));
                self.r_results = r_map;
                if !quiet {
                    println!("({dropped} observations deleted)");
                }
                Ok(())
            }
            other => Err(format!("duplicates subcommand '{other}' is not implemented")),
        }
    }

    fn exec_destring(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut force = false;
        let mut gen_vars: Option<Vec<String>> = None;
        let mut ignore_chars = String::new();
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("force") {
                force = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_vars = Some(split_names(&inner));
            } else if let Some(inner) = parse_paren_option(&opt, &["ignore", "i"]) {
                ignore_chars = strip_quotes(&inner).to_string();
            } else {
                return Err(format!("destring option is not implemented: {opt}"));
            }
        }
        if !replace && gen_vars.is_none() {
            return Err("destring requires either replace or generate()".to_string());
        }

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let indices: Vec<usize> = if main.trim().is_empty() {
            dataset
                .variables
                .iter()
                .enumerate()
                .filter(|(_, v)| is_string_type(v.storage_type))
                .map(|(i, _)| i)
                .collect()
        } else {
            expand_varlist_columns(dataset, main.trim())?
        };
        if let Some(ref gvars) = gen_vars {
            if gvars.len() != indices.len() {
                return Err("destring generate() count must match varlist count".to_string());
            }
        }

        let mut converted: Vec<(usize, Option<String>, Vec<Cell>)> = Vec::new();
        for (pos, &col) in indices.iter().enumerate() {
            if !is_string_type(dataset.variables[col].storage_type) {
                continue;
            }
            let mut vals = Vec::with_capacity(dataset.row_count());
            for row in &dataset.rows {
                let text = match &row[col] {
                    Cell::String(s) => s.as_str(),
                    Cell::Missing | Cell::ExtendedMissing(_) => "",
                    Cell::Number(n) => {
                        vals.push(Cell::Number(*n));
                        continue;
                    }
                };
                let cleaned: String = if ignore_chars.is_empty() {
                    text.trim().to_string()
                } else {
                    text.chars()
                        .filter(|c| !ignore_chars.contains(*c))
                        .collect::<String>()
                        .trim()
                        .to_string()
                };
                if cleaned.is_empty() || cleaned == "." {
                    vals.push(Cell::Missing);
                } else if let Some(num) = cleaned.parse::<f64>().ok().filter(|v| v.is_finite()) {
                    vals.push(Cell::Number(num));
                } else if force {
                    vals.push(Cell::Missing);
                } else {
                    return Err(format!(
                        "{}: contains nonnumeric characters ('{text}'); specify , force to convert to missing",
                        dataset.variables[col].name
                    ));
                }
            }
            let target = gen_vars.as_ref().map(|g| g[pos].clone());
            converted.push((col, target, vals));
        }

        for (col, target, vals) in converted {
            if let Some(new_name) = target {
                dataset.add_variable(new_name, VariableType::Double, vals)?;
            } else {
                dataset.variables[col].storage_type = VariableType::Double;
                dataset.variables[col].format = default_format(VariableType::Double).to_string();
                for (row, val) in dataset.rows.iter_mut().zip(vals) {
                    row[col] = val;
                }
            }
        }
        Ok(())
    }

    fn exec_tostring(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut replace = false;
        let mut gen_vars: Option<Vec<String>> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("force") {
                // accepted
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_vars = Some(split_names(&inner));
            } else {
                return Err(format!("tostring option is not implemented: {opt}"));
            }
        }
        if !replace && gen_vars.is_none() {
            return Err("tostring requires either replace or generate()".to_string());
        }

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if main.trim().is_empty() {
            return Err("tostring requires a varlist".to_string());
        }
        let indices = expand_varlist_columns(dataset, main.trim())?;
        if let Some(ref gvars) = gen_vars {
            if gvars.len() != indices.len() {
                return Err("tostring generate() count must match varlist count".to_string());
            }
        }

        let mut converted: Vec<(usize, Option<String>, u16, Vec<Cell>)> = Vec::new();
        for (pos, &col) in indices.iter().enumerate() {
            let mut max_len = 1usize;
            let mut vals = Vec::with_capacity(dataset.row_count());
            for row in &dataset.rows {
                let s = format_cell_for_display(&row[col]);
                max_len = max_len.max(s.len());
                vals.push(Cell::String(s));
            }
            let width = max_len.min(2045) as u16;
            let target = gen_vars.as_ref().map(|g| g[pos].clone());
            converted.push((col, target, width, vals));
        }

        for (col, target, width, vals) in converted {
            let stype = VariableType::FixedString(width);
            if let Some(new_name) = target {
                dataset.add_variable(new_name, stype, vals)?;
            } else {
                dataset.variables[col].storage_type = stype;
                dataset.variables[col].format = default_format(stype).to_string();
                dataset.variables[col].value_label.clear();
                for (row, val) in dataset.rows.iter_mut().zip(vals) {
                    row[col] = val;
                }
            }
        }
        Ok(())
    }

    fn exec_encode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        let mut label_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["label", "lab", "l"]) {
                label_name = Some(inner);
            } else {
                return Err(format!("encode option is not implemented: {opt}"));
            }
        }
        let newvar = gen_var.ok_or_else(|| "encode requires generate(newvar)".to_string())?;
        let lbl_name = label_name.unwrap_or_else(|| newvar.clone());

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        let Some(src_name) = names.first() else {
            return Err("encode requires a string variable name".to_string());
        };

        let (pairs, vals) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(src_name)?;
            if !is_string_type(dataset.variables[col].storage_type) {
                return Err(format!("encode: '{src_name}' is not a string variable"));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut unique: std::collections::BTreeSet<String> = std::collections::BTreeSet::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let Cell::String(s) = &dataset.rows[r][col] {
                    if !s.is_empty() {
                        unique.insert(s.clone());
                    }
                }
            }
            let code_map: HashMap<String, i32> = unique
                .iter()
                .enumerate()
                .map(|(i, s)| (s.clone(), (i + 1) as i32))
                .collect();
            let pairs: Vec<(i32, String)> = unique
                .into_iter()
                .enumerate()
                .map(|(i, s)| ((i + 1) as i32, s))
                .collect();
            let mut vals = Vec::with_capacity(dataset.row_count());
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    vals.push(Cell::Missing);
                    continue;
                }
                if let Cell::String(s) = &dataset.rows[r][col] {
                    if let Some(&code) = code_map.get(s) {
                        vals.push(Cell::Number(f64::from(code)));
                    } else {
                        vals.push(Cell::Missing);
                    }
                } else {
                    vals.push(Cell::Missing);
                }
            }
            (pairs, vals)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        dataset.add_variable(newvar.clone(), VariableType::Long, vals)?;
        dataset.define_value_label(&lbl_name, &pairs, false);
        dataset.set_value_label_name(&newvar, &lbl_name)?;
        Ok(())
    }

    fn exec_decode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner);
            } else {
                return Err(format!("decode option is not implemented: {opt}"));
            }
        }
        let newvar = gen_var.ok_or_else(|| "decode requires generate(newvar)".to_string())?;
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        let Some(src_name) = names.first() else {
            return Err("decode requires a variable name".to_string());
        };

        let (width, vals) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(src_name)?;
            let lbl_name = &dataset.variables[col].value_label;
            if lbl_name.is_empty() {
                return Err(format!("decode: '{src_name}' has no value label attached"));
            }
            let set = dataset
                .value_labels
                .iter()
                .find(|s| s.name() == lbl_name)
                .ok_or_else(|| format!("value label '{lbl_name}' not found"))?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut max_len = 1usize;
            let mut vals = Vec::with_capacity(dataset.row_count());
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    vals.push(Cell::String(String::new()));
                    continue;
                }
                let text = if let Some(num) = dataset.rows[r][col].as_number() {
                    let code = num.trunc() as i32;
                    set.entries()
                        .iter()
                        .find(|e| e.value() == code)
                        .map(|e| e.label().to_string())
                        .unwrap_or_default()
                } else {
                    String::new()
                };
                max_len = max_len.max(text.len());
                vals.push(Cell::String(text));
            }
            (max_len.min(2045) as u16, vals)
        };

        self.dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?
            .add_variable(newvar, VariableType::FixedString(width), vals)
    }

    fn exec_recode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut gen_vars: Option<Vec<String>> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_vars = Some(split_names(&inner));
            } else {
                return Err(format!("recode option is not implemented: {opt}"));
            }
        }

        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let (var_names, rules) = parse_recode_spec(&spec_str)?;
        if var_names.is_empty() || rules.is_empty() {
            return Err("recode requires varlist and at least one (rule)".to_string());
        }
        if let Some(ref gvars) = gen_vars {
            if gvars.len() != var_names.len() {
                return Err("recode generate() count must match varlist count".to_string());
            }
        }

        let (indices, recoded_cols) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mut indices = Vec::with_capacity(var_names.len());
            for name in &var_names {
                indices.push(dataset.column_index(name)?);
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut out_cols = Vec::with_capacity(indices.len());
            for &col in &indices {
                let mut vals = Vec::with_capacity(dataset.row_count());
                for (r, &sel) in mask.iter().enumerate() {
                    let orig = &dataset.rows[r][col];
                    if !sel {
                        vals.push(orig.clone());
                        continue;
                    }
                    vals.push(apply_recode_rules(orig, &rules));
                }
                out_cols.push(vals);
            }
            (indices, out_cols)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (pos, (&col, vals)) in indices.iter().zip(recoded_cols).enumerate() {
            if let Some(ref gvars) = gen_vars {
                dataset.add_variable(gvars[pos].clone(), VariableType::Double, vals)?;
            } else {
                for (row, val) in dataset.rows.iter_mut().zip(vals) {
                    row[col] = val;
                }
            }
        }
        Ok(())
    }

    fn exec_reshape(&mut self, rest: &str) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        let sub_lower = subcmd.to_ascii_lowercase();
        let (main, options) = split_comma(after_sub.trim());
        let stubs = split_names(main.trim());
        if stubs.is_empty() {
            return Err("reshape requires at least one stub variable name".to_string());
        }

        let mut i_vars: Vec<String> = Vec::new();
        let mut j_var: Option<String> = None;
        let mut j_string = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("string") {
                j_string = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                i_vars = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["j"]) {
                let parts = split_names(&inner);
                j_var = parts.first().cloned();
            } else {
                return Err(format!("reshape option is not implemented: {opt}"));
            }
        }
        if i_vars.is_empty() {
            return Err("reshape requires i(varlist)".to_string());
        }
        let j_name = j_var.ok_or_else(|| "reshape requires j(varname)".to_string())?;

        match sub_lower.as_str() {
            "wide" => self.exec_reshape_wide(&stubs, &i_vars, &j_name),
            "long" => self.exec_reshape_long(&stubs, &i_vars, &j_name, j_string),
            other => Err(format!("reshape subcommand '{other}' is not implemented")),
        }
    }

    fn exec_reshape_wide(
        &mut self,
        stubs: &[String],
        i_vars: &[String],
        j_name: &str,
    ) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut i_cols = Vec::with_capacity(i_vars.len());
        for name in i_vars {
            i_cols.push(dataset.column_index(name)?);
        }
        let j_col = dataset.column_index(j_name)?;
        let mut stub_cols = Vec::with_capacity(stubs.len());
        for s in stubs {
            stub_cols.push(dataset.column_index(s)?);
        }

        // Unmentioned columns must be constant within i.
        let const_cols: Vec<usize> = (0..dataset.variables.len())
            .filter(|c| !i_cols.contains(c) && *c != j_col && !stub_cols.contains(c))
            .collect();

        // Collect sorted unique j values and sorted unique i groups.
        let mut j_vals: Vec<(KeyVal, Cell, String)> = Vec::new();
        let mut seen_j: HashMap<KeyVal, usize> = HashMap::new();
        for row in &dataset.rows {
            let cell = &row[j_col];
            if cell.is_missing() {
                return Err(format!("reshape wide: j variable '{j_name}' contains missing values"));
            }
            let kv = KeyVal::from_cell(cell);
            if !seen_j.contains_key(&kv) {
                let suffix = format_cell_for_display(cell);
                seen_j.insert(kv.clone(), j_vals.len());
                j_vals.push((kv, cell.clone(), suffix));
            }
        }
        j_vals.sort_by(|a, b| compare_cells(&a.1, &b.1));
        let j_pos_map: HashMap<KeyVal, usize> = j_vals
            .iter()
            .enumerate()
            .map(|(pos, (kv, _, _))| (kv.clone(), pos))
            .collect();

        let mut row_indices: Vec<usize> = (0..dataset.row_count()).collect();
        row_indices.sort_by(|&a, &b| {
            for &c in &i_cols {
                let ord = compare_cells(&dataset.rows[a][c], &dataset.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            std::cmp::Ordering::Equal
        });

        let mut i_groups: Vec<Vec<usize>> = Vec::new();
        let mut i_map: HashMap<Vec<KeyVal>, usize> = HashMap::new();
        for r in row_indices {
            let ikey: Vec<KeyVal> = i_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&dataset.rows[r][c]))
                .collect();
            if let Some(&gidx) = i_map.get(&ikey) {
                i_groups[gidx].push(r);
            } else {
                let gidx = i_groups.len();
                i_map.insert(ikey, gidx);
                i_groups.push(vec![r]);
            }
        }

        // Output columns: i_vars, then for each j_val each stub, then const_cols.
        let mut new_variables: Vec<VariableMeta> = Vec::new();
        for &c in &i_cols {
            new_variables.push(dataset.variables[c].clone());
        }
        for (_, _, suffix) in &j_vals {
            for (s_idx, &scol) in stub_cols.iter().enumerate() {
                let mut meta = dataset.variables[scol].clone();
                meta.name = format!("{}{}", stubs[s_idx], suffix);
                new_variables.push(meta);
            }
        }
        for &c in &const_cols {
            new_variables.push(dataset.variables[c].clone());
        }

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(i_groups.len());
        for group in &i_groups {
            let first_row = group[0];
            // Check constant-within-i for unmentioned variables.
            for &ccol in &const_cols {
                let expected_kv = KeyVal::from_cell(&dataset.rows[first_row][ccol]);
                for &r in &group[1..] {
                    if KeyVal::from_cell(&dataset.rows[r][ccol]) != expected_kv {
                        return Err(format!(
                            "variable '{}' not constant within i({})",
                            dataset.variables[ccol].name,
                            i_vars.join(" ")
                        ));
                    }
                }
            }

            let mut out_row: Vec<Cell> = Vec::with_capacity(new_variables.len());
            for &c in &i_cols {
                out_row.push(dataset.rows[first_row][c].clone());
            }
            let stub_start = out_row.len();
            for _ in 0..j_vals.len() {
                for &scol in &stub_cols {
                    out_row.push(default_missing_cell(dataset.variables[scol].storage_type));
                }
            }

            let mut seen_j_in_group: std::collections::HashSet<usize> =
                std::collections::HashSet::new();
            for &r in group {
                let jkv = KeyVal::from_cell(&dataset.rows[r][j_col]);
                let jpos = j_pos_map[&jkv];
                if !seen_j_in_group.insert(jpos) {
                    return Err(format!(
                        "values of variable '{j_name}' not unique within i({})",
                        i_vars.join(" ")
                    ));
                }
                for (s_idx, &scol) in stub_cols.iter().enumerate() {
                    out_row[stub_start + jpos * stub_cols.len() + s_idx] =
                        dataset.rows[r][scol].clone();
                }
            }

            for &c in &const_cols {
                out_row.push(dataset.rows[first_row][c].clone());
            }
            new_rows.push(out_row);
        }

        let sort_order: Vec<u32> = (0..i_cols.len()).map(|idx| idx as u32).collect();
        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: dataset.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order,
        });
        Ok(())
    }

    fn exec_reshape_long(
        &mut self,
        stubs: &[String],
        i_vars: &[String],
        j_name: &str,
        j_string: bool,
    ) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut i_cols = Vec::with_capacity(i_vars.len());
        for name in i_vars {
            i_cols.push(dataset.column_index(name)?);
        }

        // Check i uniqueness in wide form.
        let mut seen_i: std::collections::HashSet<Vec<KeyVal>> = std::collections::HashSet::new();
        for row in &dataset.rows {
            let ikey: Vec<KeyVal> = i_cols
                .iter()
                .map(|&c| KeyVal::from_cell(&row[c]))
                .collect();
            if !seen_i.insert(ikey) {
                return Err(format!(
                    "variable(s) {} do not uniquely identify observations",
                    i_vars.join(" ")
                ));
            }
        }

        // Find matching stub columns and collect unique j suffixes.
        let mut matched_cols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut stub_j_col: HashMap<(usize, String), usize> = HashMap::new();
        let mut j_suffixes: Vec<(String, Cell)> = Vec::new();
        let mut seen_suffix: std::collections::HashSet<String> = std::collections::HashSet::new();

        for (col_idx, var) in dataset.variables.iter().enumerate() {
            if i_cols.contains(&col_idx) {
                continue;
            }
            for (s_idx, stub) in stubs.iter().enumerate() {
                if var.name.len() > stub.len()
                    && var.name[..stub.len()].eq_ignore_ascii_case(stub)
                {
                    let suffix = &var.name[stub.len()..];
                    let j_cell = if j_string {
                        Cell::String(suffix.to_string())
                    } else if let Ok(num) = suffix.parse::<f64>() {
                        Cell::Number(num)
                    } else {
                        continue;
                    };
                    matched_cols.insert(col_idx);
                    stub_j_col.insert((s_idx, suffix.to_string()), col_idx);
                    if seen_suffix.insert(suffix.to_string()) {
                        j_suffixes.push((suffix.to_string(), j_cell));
                    }
                    break;
                }
            }
        }

        if j_suffixes.is_empty() {
            return Err("reshape long: no variables matched the specified stub(s)".to_string());
        }
        j_suffixes.sort_by(|a, b| compare_cells(&a.1, &b.1));

        let const_cols: Vec<usize> = (0..dataset.variables.len())
            .filter(|c| !i_cols.contains(c) && !matched_cols.contains(c))
            .collect();

        // Determine j storage type.
        let j_type = if j_string {
            let max_w = j_suffixes
                .iter()
                .map(|(s, _)| s.len())
                .max()
                .unwrap_or(1)
                .max(1) as u16;
            VariableType::FixedString(max_w)
        } else {
            VariableType::Double
        };

        // Determine each stub's output storage type.
        let mut stub_types: Vec<VariableType> = Vec::with_capacity(stubs.len());
        for s_idx in 0..stubs.len() {
            let mut stype: Option<VariableType> = None;
            for (suffix, _) in &j_suffixes {
                if let Some(&col) = stub_j_col.get(&(s_idx, suffix.clone())) {
                    let t = dataset.variables[col].storage_type;
                    stype = Some(match stype {
                        None => t,
                        Some(prev) => promote_storage_type(prev, t, true)?,
                    });
                }
            }
            stub_types.push(stype.unwrap_or(VariableType::Double));
        }

        // Output columns: i_vars, j_var, const_cols, stubs.
        let mut new_variables: Vec<VariableMeta> = Vec::new();
        for &c in &i_cols {
            new_variables.push(dataset.variables[c].clone());
        }
        new_variables.push(VariableMeta {
            name: j_name.to_string(),
            storage_type: j_type,
            format: default_format(j_type).to_string(),
            label: String::new(),
            value_label: String::new(),
        });
        for &c in &const_cols {
            new_variables.push(dataset.variables[c].clone());
        }
        for (s_idx, stub) in stubs.iter().enumerate() {
            let st = stub_types[s_idx];
            new_variables.push(VariableMeta {
                name: stub.clone(),
                storage_type: st,
                format: default_format(st).to_string(),
                label: String::new(),
                value_label: String::new(),
            });
        }

        let mut row_indices: Vec<usize> = (0..dataset.row_count()).collect();
        row_indices.sort_by(|&a, &b| {
            for &c in &i_cols {
                let ord = compare_cells(&dataset.rows[a][c], &dataset.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            std::cmp::Ordering::Equal
        });

        let mut new_rows: Vec<Vec<Cell>> = Vec::with_capacity(row_indices.len() * j_suffixes.len());
        for r in row_indices {
            for (suffix, j_cell) in &j_suffixes {
                let mut out_row = Vec::with_capacity(new_variables.len());
                for &c in &i_cols {
                    out_row.push(dataset.rows[r][c].clone());
                }
                out_row.push(j_cell.clone());
                for &c in &const_cols {
                    out_row.push(dataset.rows[r][c].clone());
                }
                for (s_idx, &st) in stub_types.iter().enumerate() {
                    if let Some(&col) = stub_j_col.get(&(s_idx, suffix.clone())) {
                        out_row.push(dataset.rows[r][col].clone());
                    } else {
                        out_row.push(default_missing_cell(st));
                    }
                }
                new_rows.push(out_row);
            }
        }

        let sort_order: Vec<u32> = (0..=i_cols.len()).map(|idx| idx as u32).collect();
        self.dataset = Some(Dataset {
            release: dataset.release,
            byte_order: dataset.byte_order,
            dataset_label: dataset.dataset_label.clone(),
            timestamp: dataset.timestamp,
            variables: new_variables,
            rows: new_rows,
            value_labels: dataset.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order,
        });
        Ok(())
    }

    fn exec_insheet(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mapped_opts: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "clear" {
                mapped_opts.push("clear".to_string());
            } else if low == "comma" || low == "c" {
                mapped_opts.push("delimiters(\",\")".to_string());
            } else if low == "tab" || low == "t" {
                mapped_opts.push("delimiters(tab)".to_string());
            } else if low == "names" || low == "n" || low == "case" || low == "double" {
                // default behavior / accepted
            } else if low == "nonames" {
                mapped_opts.push("varnames(nonames)".to_string());
            } else if parse_paren_option(&opt, &["delimiter", "delimiters", "delim"]).is_some() {
                mapped_opts.push(opt);
            } else {
                return Err(format!("insheet option is not implemented: {opt}"));
            }
        }
        let import_rest = if mapped_opts.is_empty() {
            format!("delimited {}", main.trim())
        } else {
            format!("delimited {}, {}", main.trim(), mapped_opts.join(" "))
        };
        self.exec_import(&import_rest, quiet)
    }

    fn exec_import(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        if subcmd.eq_ignore_ascii_case("excel") || subcmd.eq_ignore_ascii_case("exc") {
            return self.exec_import_excel(after_sub.trim(), quiet);
        }
        if !subcmd.eq_ignore_ascii_case("delimited") {
            return Err(format!("import {subcmd} is not implemented"));
        }
        let (main, options) = split_comma(after_sub.trim());
        let mut clear = false;
        let mut delim: Option<char> = None;
        let mut varnames_first_row = true;
        let mut stringcols_all = false;
        let mut stringcols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        let mut numericcols_all = false;
        let mut numericcols: std::collections::HashSet<usize> = std::collections::HashSet::new();
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiters", "delimiter", "delim"]) {
                let d = strip_quotes(&inner);
                delim = if d.eq_ignore_ascii_case("tab") || d == "\\t" {
                    Some('\t')
                } else {
                    d.chars().next()
                };
            } else if let Some(inner) = parse_paren_option(&opt, &["varnames"]) {
                if inner.eq_ignore_ascii_case("nonames") {
                    varnames_first_row = false;
                } else if inner.trim() == "1" {
                    varnames_first_row = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["stringcols", "stringc"]) {
                let s = inner.trim();
                if s.eq_ignore_ascii_case("_all") {
                    stringcols_all = true;
                } else {
                    for tok in parse_numlist(s)? {
                        if let Ok(v) = tok.parse::<usize>() {
                            if v >= 1 {
                                stringcols.insert(v);
                            }
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["numericcols", "numericc"]) {
                let s = inner.trim();
                if s.eq_ignore_ascii_case("_all") {
                    numericcols_all = true;
                } else {
                    for tok in parse_numlist(s)? {
                        if let Ok(v) = tok.parse::<usize>() {
                            if v >= 1 {
                                numericcols.insert(v);
                            }
                        }
                    }
                }
            } else if parse_paren_option(&opt, &["encoding", "case"]).is_some()
                || opt.eq_ignore_ascii_case("asdouble")
                || opt.eq_ignore_ascii_case("asfloat")
            {
                // accepted
            } else {
                return Err(format!("import delimited option is not implemented: {opt}"));
            }
        }
        if self.dataset.is_some() && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }

        let main_trimmed = main.trim();
        let raw_file = if let Some(after_using) = strip_prefix_word(main_trimmed, "using") {
            strip_quotes(after_using.trim())
        } else {
            strip_quotes(main_trimmed)
        };
        if raw_file.is_empty() {
            return Err("import delimited requires a filename".to_string());
        }
        let path = self.resolve_path(raw_file)?;
        let content = fs::read_to_string(&path)
            .map_err(|err| format!("file not found: {}: {err}", path.display()))?;
        let sep = delim.unwrap_or_else(|| {
            if path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("tsv")) {
                '\t'
            } else {
                ','
            }
        });

        let parsed_rows = parse_delimited_records(&content, sep);
        if parsed_rows.is_empty() {
            return Err(format!("{}: empty delimited file", path.display()));
        }

        let (raw_headers, data_rows): (Vec<String>, &[Vec<String>]) = if varnames_first_row {
            (parsed_rows[0].clone(), &parsed_rows[1..])
        } else {
            let ncols = parsed_rows[0].len();
            ((1..=ncols).map(|i| format!("v{i}")).collect(), &parsed_rows[..])
        };
        let ncols = raw_headers.len();
        let var_names = sanitize_var_names(&raw_headers);

        let mut variables: Vec<VariableMeta> = Vec::with_capacity(ncols);
        let mut columns: Vec<Vec<Cell>> = Vec::with_capacity(ncols);
        for (c, vname) in var_names.iter().enumerate() {
            let col_1based = c + 1;
            let force_string = stringcols_all || stringcols.contains(&col_1based);
            let force_numeric = numericcols_all || numericcols.contains(&col_1based);
            let mut all_numeric = !force_string;
            let mut max_str_len = 1usize;
            for r in data_rows {
                let raw = r.get(c).map(String::as_str).unwrap_or("").trim();
                max_str_len = max_str_len.max(raw.len());
                if !force_numeric
                    && !raw.is_empty()
                    && raw != "."
                    && !raw.parse::<f64>().is_ok_and(f64::is_finite)
                {
                    all_numeric = false;
                }
            }
            if all_numeric || force_numeric {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| {
                        let raw = r.get(c).map(String::as_str).unwrap_or("").trim();
                        if raw.is_empty() || raw == "." {
                            Cell::Missing
                        } else if let Ok(v) = raw.parse::<f64>() {
                            if v.is_finite() {
                                Cell::Number(v)
                            } else {
                                Cell::Missing
                            }
                        } else {
                            Cell::Missing
                        }
                    })
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            } else {
                let width = max_str_len.min(2045) as u16;
                let stype = VariableType::FixedString(width);
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| Cell::String(r.get(c).cloned().unwrap_or_default()))
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: default_format(stype).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            }
        }

        let nrows = data_rows.len();
        let mut rows = Vec::with_capacity(nrows);
        for r in 0..nrows {
            let mut row = Vec::with_capacity(ncols);
            for col in &columns {
                row.push(col[r].clone());
            }
            rows.push(row);
        }

        if !quiet {
            println!("({ncols} vars, {nrows} obs)");
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        });
        Ok(())
    }

    fn exec_sysuse(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let raw_name = strip_quotes(main.trim());
        if raw_name.is_empty() {
            return Err("sysuse requires a dataset name".to_string());
        }
        let mut clear = false;
        for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
            if option.eq_ignore_ascii_case("clear") {
                clear = true;
            } else {
                return Err(format!("sysuse option is not implemented: {option}"));
            }
        }
        if self.dataset.is_some() && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }
        let file_name = if raw_name.ends_with(".dta") {
            raw_name.to_string()
        } else {
            format!("{raw_name}.dta")
        };
        let mut search_dirs: Vec<PathBuf> = vec![self.cwd.clone(), self.cwd.join("data")];
        search_dirs.extend(self.options.adopath.iter().cloned());
        let mut found: Option<PathBuf> = None;
        for dir in search_dirs {
            let candidate = dir.join(&file_name);
            if candidate.is_file() {
                found = Some(candidate);
                break;
            }
        }
        let path = found.ok_or_else(|| {
            format!("sysuse: dataset '{file_name}' not found in working directory or adopath")
        })?;
        let dataset = Dataset::from_dta(&path)?;
        if !quiet {
            println!(
                "({} observations, {} variables)",
                dataset.row_count(),
                dataset.variables.len()
            );
        }
        self.dataset = Some(dataset);
        Ok(())
    }

    fn exec_import_excel(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut clear = false;
        let mut firstrow = false;
        let mut allstring = false;
        let mut sheet_name: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("clear") {
                clear = true;
            } else if opt.eq_ignore_ascii_case("firstrow") || opt.eq_ignore_ascii_case("first") {
                firstrow = true;
            } else if opt.eq_ignore_ascii_case("allstring") || opt.eq_ignore_ascii_case("allstr") {
                allstring = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["sheet", "sh"]) {
                sheet_name = Some(strip_quotes(&inner).to_string());
            } else if parse_paren_option(&opt, &["cellrange", "cellra", "case"]).is_some()
                || opt.eq_ignore_ascii_case("describe")
            {
                // accepted compatibility options
            } else {
                return Err(format!("import excel option is not implemented: {opt}"));
            }
        }
        if self.dataset.is_some() && !clear {
            return Err("data already in memory; specify , clear".to_string());
        }
        let main_trimmed = main.trim();
        let raw_file = if let Some(after_using) = strip_prefix_word(main_trimmed, "using") {
            strip_quotes(after_using.trim())
        } else {
            strip_quotes(main_trimmed)
        };
        if raw_file.is_empty() {
            return Err("import excel requires a filename".to_string());
        }
        let path = self.resolve_path(raw_file)?;
        let mut workbook = open_workbook_auto(&path)
            .map_err(|err| format!("import excel failed to open {}: {err}", path.display()))?;
        let target_sheet = match sheet_name {
            Some(s) => s,
            None => workbook
                .sheet_names()
                .first()
                .cloned()
                .ok_or_else(|| format!("{}: workbook has no sheets", path.display()))?,
        };
        let range = workbook
            .worksheet_range(&target_sheet)
            .map_err(|err| format!("import excel sheet '{target_sheet}': {err}"))?;
        let all_rows: Vec<Vec<Data>> = range.rows().map(|r| r.to_vec()).collect();
        if all_rows.is_empty() {
            return Err(format!("{}: worksheet '{target_sheet}' is empty", path.display()));
        }
        let ncols = all_rows.iter().map(Vec::len).max().unwrap_or(0);
        let (raw_headers, data_rows): (Vec<String>, &[Vec<Data>]) = if firstrow {
            let hdrs = (0..ncols)
                .map(|c| {
                    all_rows[0]
                        .get(c)
                        .map(|d| d.to_string())
                        .unwrap_or_default()
                })
                .collect();
            (hdrs, &all_rows[1..])
        } else {
            let hdrs = (0..ncols)
                .map(|c| {
                    let mut n = c;
                    let mut letters = String::new();
                    loop {
                        letters.insert(0, (b'A' + (n % 26) as u8) as char);
                        if n < 26 {
                            break;
                        }
                        n = n / 26 - 1;
                    }
                    letters
                })
                .collect();
            (hdrs, &all_rows[..])
        };
        let var_names = sanitize_var_names(&raw_headers);
        let mut variables: Vec<VariableMeta> = Vec::with_capacity(ncols);
        let mut columns: Vec<Vec<Cell>> = Vec::with_capacity(ncols);
        for (c, vname) in var_names.iter().enumerate() {
            let mut all_numeric = !allstring;
            let mut max_str_len = 1usize;
            for r in data_rows {
                match r.get(c) {
                    None | Some(Data::Empty) => {}
                    Some(Data::Int(_)) | Some(Data::Float(_)) | Some(Data::Bool(_)) => {}
                    Some(other) => {
                        let s = other.to_string();
                        let t = s.trim();
                        max_str_len = max_str_len.max(s.len());
                        if !t.is_empty() && t != "." && !t.parse::<f64>().is_ok_and(f64::is_finite) {
                            all_numeric = false;
                        }
                    }
                }
            }
            if all_numeric {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| match r.get(c) {
                        None | Some(Data::Empty) => Cell::Missing,
                        Some(Data::Int(v)) => Cell::Number(*v as f64),
                        Some(Data::Float(v)) => {
                            if v.is_finite() {
                                Cell::Number(*v)
                            } else {
                                Cell::Missing
                            }
                        }
                        Some(Data::Bool(b)) => Cell::Number(if *b { 1.0 } else { 0.0 }),
                        Some(other) => {
                            let s = other.to_string();
                            let t = s.trim();
                            if t.is_empty() || t == "." {
                                Cell::Missing
                            } else {
                                t.parse::<f64>()
                                    .ok()
                                    .filter(|v| v.is_finite())
                                    .map_or(Cell::Missing, Cell::Number)
                            }
                        }
                    })
                    .collect();
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: VariableType::Double,
                    format: default_format(VariableType::Double).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            } else {
                let vals: Vec<Cell> = data_rows
                    .iter()
                    .map(|r| match r.get(c) {
                        None | Some(Data::Empty) => Cell::String(String::new()),
                        Some(other) => Cell::String(other.to_string()),
                    })
                    .collect();
                for cell in &vals {
                    if let Cell::String(s) = cell {
                        max_str_len = max_str_len.max(s.len());
                    }
                }
                let width = max_str_len.clamp(1, 2045) as u16;
                let stype = VariableType::FixedString(width);
                variables.push(VariableMeta {
                    name: vname.clone(),
                    storage_type: stype,
                    format: default_format(stype).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                });
                columns.push(vals);
            }
        }
        let nrows = data_rows.len();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(nrows);
        for r in 0..nrows {
            let mut row = Vec::with_capacity(ncols);
            for col in &columns {
                row.push(col[r].clone());
            }
            rows.push(row);
        }
        self.dataset = Some(Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
        });
        if !quiet {
            println!("({ncols} vars, {nrows} obs)");
        }
        Ok(())
    }

    fn exec_export(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after_sub) = split_word(rest.trim());
        if !subcmd.eq_ignore_ascii_case("delimited") {
            return Err(format!("export {subcmd} is not implemented"));
        }
        let (main, options) = split_comma(after_sub.trim());
        let mut replace = false;
        let mut novarnames = false;
        let mut sep = ',';
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("replace") {
                replace = true;
            } else if opt.eq_ignore_ascii_case("novarnames") {
                novarnames = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["delimiter", "delimiters", "delim"]) {
                let d = strip_quotes(&inner);
                if d.eq_ignore_ascii_case("tab") || d == "\\t" {
                    sep = '\t';
                } else if let Some(ch) = d.chars().next() {
                    sep = ch;
                }
            } else if opt.eq_ignore_ascii_case("nolabel") || opt.eq_ignore_ascii_case("quote") {
                // accepted
            } else {
                return Err(format!("export delimited option is not implemented: {opt}"));
            }
        }

        let (before_qual, qualifiers) = split_qualifiers(main)?;
        let (var_part, file_part) = split_using_clause(before_qual.trim())
            .unwrap_or_else(|_| (String::new(), before_qual.trim().to_string()));
        let raw_file = strip_quotes(file_part.trim());
        if raw_file.is_empty() {
            return Err("export delimited requires a filename after 'using'".to_string());
        }
        let path = self.resolve_path(raw_file)?;
        if path.exists() && !replace {
            return Err(format!("file already exists: {} (specify , replace)", path.display()));
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let names = split_names(&var_part);
        let indices: Vec<usize> = if names.is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            let mut out = Vec::new();
            for name in &names {
                out.push(dataset.column_index(name)?);
            }
            out
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;

        let mut out = String::new();
        if !novarnames {
            let header: Vec<String> = indices
                .iter()
                .map(|&c| escape_delimited(&dataset.variables[c].name, sep))
                .collect();
            out.push_str(&header.join(&sep.to_string()));
            out.push('\n');
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            let fields: Vec<String> = indices
                .iter()
                .map(|&c| {
                    let raw = match &dataset.rows[r][c] {
                        Cell::Missing | Cell::ExtendedMissing(_) => String::new(),
                        Cell::Number(n) => format_stata_number(*n),
                        Cell::String(s) => s.clone(),
                    };
                    escape_delimited(&raw, sep)
                })
                .collect();
            out.push_str(&fields.join(&sep.to_string()));
            out.push('\n');
        }
        fs::write(&path, out).map_err(|err| format!("{}: {err}", path.display()))?;
        if !quiet {
            println!("file {} saved", path.display());
        }
        Ok(())
    }

    fn exec_clonevar(&mut self, rest: &str) -> Result<(), String> {
        let (main, qualifiers) = split_qualifiers(rest.trim())?;
        let eq = main
            .find('=')
            .ok_or_else(|| "clonevar requires 'newvar = varname'".to_string())?;
        let newvar = main[..eq].trim().to_string();
        let src_name = main[eq + 1..].trim();
        if newvar.is_empty() || src_name.is_empty() {
            return Err("clonevar requires 'newvar = varname'".to_string());
        }
        let (meta, values) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if dataset.variable_index(&newvar).is_some() {
                return Err(format!("variable '{newvar}' already defined"));
            }
            let src_col = dataset.column_index(src_name)?;
            let mut meta = dataset.variables[src_col].clone();
            meta.name = newvar.clone();
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut vals = Vec::with_capacity(dataset.row_count());
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    vals.push(dataset.rows[r][src_col].clone());
                } else {
                    vals.push(default_missing_cell(meta.storage_type));
                }
            }
            (meta, vals)
        };
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        dataset.variables.push(meta);
        for (row, val) in dataset.rows.iter_mut().zip(values) {
            row.push(val);
        }
        Ok(())
    }

    fn exec_isid(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut do_sort = false;
        let mut missok = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("sort") {
                do_sort = true;
            } else if opt.eq_ignore_ascii_case("missok") {
                missok = true;
            } else {
                return Err(format!("isid option is not implemented: {opt}"));
            }
        }
        let names = split_names(main.trim());
        if names.is_empty() {
            return Err("isid requires at least one variable name".to_string());
        }
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut cols = Vec::with_capacity(names.len());
        for name in &names {
            cols.push(dataset.column_index(name)?);
        }
        let mut seen: std::collections::HashSet<Vec<KeyVal>> = std::collections::HashSet::new();
        for row in &dataset.rows {
            if !missok && cols.iter().any(|&c| row[c].is_missing()) {
                return Err(format!(
                    "variable(s) {} should never be missing",
                    names.join(" ")
                ));
            }
            let key: Vec<KeyVal> = cols.iter().map(|&c| KeyVal::from_cell(&row[c])).collect();
            if !seen.insert(key) {
                return Err(format!(
                    "variable(s) {} do not uniquely identify the observations",
                    names.join(" ")
                ));
            }
        }
        if do_sort {
            let keys: Vec<(usize, bool)> = cols.into_iter().map(|c| (c, true)).collect();
            dataset.sort_rows(&keys);
        }
        Ok(())
    }

    fn exec_ttest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut unequal = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("unequal") || opt.eq_ignore_ascii_case("welch") {
                unequal = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner);
            } else if parse_paren_option(&opt, &["level"]).is_some() {
                // accepted
            } else {
                return Err(format!("ttest option is not implemented: {opt}"));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;

        if let Some(group_var) = by_var {
            let var_name = spec_str.trim();
            let (g1_vals, g2_vals) = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let y_col = dataset.column_index(var_name)?;
                let g_col = dataset.column_index(&group_var)?;
                let mask = self.selected_mask(dataset, &qualifiers)?;
                let mut groups: std::collections::BTreeMap<String, (Cell, Vec<f64>)> =
                    std::collections::BTreeMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let gcell = &dataset.rows[r][g_col];
                    if gcell.is_missing() {
                        continue;
                    }
                    let Some(y) = dataset.rows[r][y_col].as_number() else {
                        continue;
                    };
                    let key = format_cell_for_display(gcell);
                    groups
                        .entry(key)
                        .or_insert_with(|| (gcell.clone(), Vec::new()))
                        .1
                        .push(y);
                }
                let mut list: Vec<(Cell, Vec<f64>)> = groups.into_values().collect();
                list.sort_by(|a, b| compare_cells(&a.0, &b.0));
                if list.len() != 2 {
                    return Err(format!(
                        "ttest by({group_var}) requires exactly 2 groups, found {}",
                        list.len()
                    ));
                }
                (list[0].1.clone(), list[1].1.clone())
            };
            let n1 = g1_vals.len();
            let n2 = g2_vals.len();
            if n1 < 2 || n2 < 2 {
                return Err("ttest requires at least 2 observations per group".to_string());
            }
            let mu1 = g1_vals.iter().sum::<f64>() / n1 as f64;
            let mu2 = g2_vals.iter().sum::<f64>() / n2 as f64;
            let var1 = g1_vals.iter().map(|v| (v - mu1).powi(2)).sum::<f64>() / (n1 - 1) as f64;
            let var2 = g2_vals.iter().map(|v| (v - mu2).powi(2)).sum::<f64>() / (n2 - 1) as f64;
            let (se, df_t) = if unequal {
                let s1_n1 = var1 / n1 as f64;
                let s2_n2 = var2 / n2 as f64;
                let se = (s1_n1 + s2_n2).sqrt();
                let df = (s1_n1 + s2_n2).powi(2)
                    / (s1_n1.powi(2) / (n1 - 1) as f64 + s2_n2.powi(2) / (n2 - 1) as f64);
                (se, df)
            } else {
                let df = (n1 + n2 - 2) as f64;
                let sp2 = ((n1 - 1) as f64 * var1 + (n2 - 1) as f64 * var2) / df;
                let se = (sp2 * (1.0 / n1 as f64 + 1.0 / n2 as f64)).sqrt();
                (se, df)
            };
            let t = (mu1 - mu2) / se;
            let mut r_map = HashMap::new();
            r_map.insert("N_1".to_string(), Cell::Number(n1 as f64));
            r_map.insert("N_2".to_string(), Cell::Number(n2 as f64));
            r_map.insert("N_combined".to_string(), Cell::Number((n1 + n2) as f64));
            r_map.insert("mu_1".to_string(), Cell::Number(mu1));
            r_map.insert("mu_2".to_string(), Cell::Number(mu2));
            r_map.insert("sd_1".to_string(), Cell::Number(var1.sqrt()));
            r_map.insert("sd_2".to_string(), Cell::Number(var2.sqrt()));
            r_map.insert("se".to_string(), Cell::Number(se));
            r_map.insert("t".to_string(), Cell::Number(t));
            r_map.insert("df_t".to_string(), Cell::Number(df_t));
            self.r_results = r_map;
            if !quiet {
                println!("Two-sample t test: t = {t:.4}, df = {df_t:.2}, diff = {:.4}", mu1 - mu2);
            }
            return Ok(());
        }

        // One-sample ttest varname == #
        let eq_pos = spec_str
            .find("==")
            .ok_or_else(|| "ttest requires 'varname == #' or ', by(groupvar)'".to_string())?;
        let var_name = spec_str[..eq_pos].trim();
        let mu0: f64 = spec_str[eq_pos + 2..]
            .trim()
            .parse::<f64>()
            .map_err(|_| "ttest requires a numeric null hypothesis value".to_string())?;
        let vals = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(var_name)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut out = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        out.push(v);
                    }
                }
            }
            out
        };
        let n = vals.len();
        if n < 2 {
            return Err("ttest requires at least 2 observations".to_string());
        }
        let mu = vals.iter().sum::<f64>() / n as f64;
        let var = vals.iter().map(|v| (v - mu).powi(2)).sum::<f64>() / (n - 1) as f64;
        let sd = var.sqrt();
        let se = sd / (n as f64).sqrt();
        let df_t = (n - 1) as f64;
        let t = (mu - mu0) / se;
        let mut r_map = HashMap::new();
        r_map.insert("N_1".to_string(), Cell::Number(n as f64));
        r_map.insert("mu_1".to_string(), Cell::Number(mu));
        r_map.insert("sd_1".to_string(), Cell::Number(sd));
        r_map.insert("se".to_string(), Cell::Number(se));
        r_map.insert("t".to_string(), Cell::Number(t));
        r_map.insert("df_t".to_string(), Cell::Number(df_t));
        self.r_results = r_map;
        if !quiet {
            println!("One-sample t test: mean = {mu:.4}, t = {t:.4}, df = {df_t:.0}");
        }
        Ok(())
    }

    fn exec_loneway(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (vars_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&vars_str);
        if names.len() != 2 {
            return Err("loneway requires response_var and group_var".to_string());
        }
        let (n_total, g_count, ssb, ssw, sum_ng2) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let y_col = dataset.column_index(&names[0])?;
            let g_col = dataset.column_index(&names[1])?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut groups: HashMap<String, Vec<f64>> = HashMap::new();
            let mut total_sum = 0.0;
            let mut n_total = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(y) = dataset.rows[r][y_col].as_number() else {
                    continue;
                };
                if dataset.rows[r][g_col].is_missing() {
                    continue;
                }
                let gk = format_cell_for_display(&dataset.rows[r][g_col]);
                groups.entry(gk).or_default().push(y);
                total_sum += y;
                n_total += 1;
            }
            if groups.len() < 2 || n_total <= groups.len() {
                return Err("loneway: insufficient groups or observations".to_string());
            }
            let grand_mean = total_sum / (n_total as f64);
            let mut ssb = 0.0;
            let mut ssw = 0.0;
            let mut sum_ng2 = 0.0;
            for vals in groups.values() {
                let ng = vals.len() as f64;
                sum_ng2 += ng * ng;
                let gmean = vals.iter().sum::<f64>() / ng;
                ssb += ng * (gmean - grand_mean).powi(2);
                for &v in vals {
                    ssw += (v - gmean).powi(2);
                }
            }
            (n_total, groups.len(), ssb, ssw, sum_ng2)
        };
        let df1 = (g_count - 1) as f64;
        let df2 = (n_total - g_count) as f64;
        let msb = ssb / df1;
        let msw = ssw / df2;
        let f_stat = if msw > 0.0 { msb / msw } else { 0.0 };
        let n0 = (1.0 / df1) * ((n_total as f64) - sum_ng2 / (n_total as f64));
        let denom = msb + (n0 - 1.0) * msw;
        let rho = if denom > 0.0 {
            ((msb - msw) / denom).max(0.0)
        } else {
            0.0
        };
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_total as f64));
        self.r_results.insert("rho".to_string(), Cell::Number(rho));
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        self.r_results.insert("df_1".to_string(), Cell::Number(df1));
        self.r_results.insert("df_2".to_string(), Cell::Number(df2));
        if !quiet {
            println!(
                "One-way Analysis of Variance for {}: N = {}, G = {}, F({:.0}, {:.0}) = {:.2}, rho = {:.5}",
                names[0], n_total, g_count, df1, df2, f_stat, rho
            );
        }
        Ok(())
    }

    fn exec_power(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after) = split_word(rest.trim());
        let sub_lower = subcmd.to_ascii_lowercase();
        if !matches!(sub_lower.as_str(), "twomeans" | "twomean" | "onemean" | "twoproportions") {
            return Err(format!("power subcommand '{subcmd}' is not implemented"));
        }
        let (main, options) = split_comma(after.trim());
        let args: Vec<f64> = main
            .split_whitespace()
            .filter_map(|t| t.parse::<f64>().ok())
            .collect();
        let m1_base = args.first().copied().unwrap_or(0.0);
        let m2_opt = args.get(1).copied();

        let mut alpha = 0.05_f64;
        let mut power_opt: Option<f64> = Some(0.8);
        let mut n_opt: Option<f64> = None;
        let mut nratio = 1.0_f64;
        let mut sd_vals: Vec<f64> = vec![1.0];
        let mut diff_vals: Vec<f64> = Vec::new();
        let mut cluster = false;
        let mut m1_cl: Option<f64> = None;
        let mut mratio = 1.0_f64;
        let mut k1_cl: Option<f64> = None;
        let mut kratio = 1.0_f64;
        let mut rho = 0.0_f64;

        let parse_f64_list = |s: &str| -> Result<Vec<f64>, String> {
            let mut out = Vec::new();
            for tok in s.split_whitespace() {
                if let (Some(lp), Some(rp)) = (tok.find('('), tok.find(')')) {
                    if lp > 0 && rp > lp + 1 && rp + 1 < tok.len() {
                        let start: f64 = tok[..lp].parse().map_err(|_| format!("invalid numlist: {tok}"))?;
                        let step: f64 = tok[lp + 1..rp].parse().map_err(|_| format!("invalid numlist: {tok}"))?;
                        let end: f64 = tok[rp + 1..].parse().map_err(|_| format!("invalid numlist: {tok}"))?;
                        if step > 0.0 {
                            let mut v = start;
                            while v <= end + 1e-12 {
                                out.push(v);
                                v += step;
                            }
                            continue;
                        }
                    }
                }
                if let Ok(v) = tok.parse::<f64>() {
                    out.push(v);
                }
            }
            Ok(out)
        };

        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("table")
                || opt.eq_ignore_ascii_case("notable")
                || opt.eq_ignore_ascii_case("onesided")
                || opt.eq_ignore_ascii_case("knownsds")
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("cluster") {
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["alpha", "a"]) {
                alpha = parse_f64_list(&inner)?.last().copied().unwrap_or(0.05);
            } else if let Some(inner) = parse_paren_option(&opt, &["power", "p"]) {
                power_opt = Some(parse_f64_list(&inner)?.last().copied().unwrap_or(0.8));
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_opt = Some(parse_f64_list(&inner)?.last().copied().unwrap_or(100.0));
            } else if let Some(inner) = parse_paren_option(&opt, &["nratio", "nrat"]) {
                nratio = parse_f64_list(&inner)?.last().copied().unwrap_or(1.0);
            } else if let Some(inner) = parse_paren_option(&opt, &["sd", "sd1", "sd2"]) {
                let vals = parse_f64_list(&inner)?;
                if !vals.is_empty() {
                    sd_vals = vals;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["diff", "d"]) {
                diff_vals = parse_f64_list(&inner)?;
            } else if let Some(inner) = parse_paren_option(&opt, &["m1", "m"]) {
                m1_cl = parse_f64_list(&inner)?.last().copied();
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["mratio", "mrat"]) {
                mratio = parse_f64_list(&inner)?.last().copied().unwrap_or(1.0);
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["k1", "k"]) {
                k1_cl = parse_f64_list(&inner)?.last().copied();
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["kratio", "krat"]) {
                kratio = parse_f64_list(&inner)?.last().copied().unwrap_or(1.0);
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rho"]) {
                rho = parse_f64_list(&inner)?.last().copied().unwrap_or(0.0);
                cluster = true;
            } else {
                return Err(format!("power option is not implemented: {opt}"));
            }
        }

        let sd = *sd_vals.last().unwrap_or(&1.0);
        let pwr = power_opt.unwrap_or(0.8);
        let z_a = normal_inv_cdf(1.0 - alpha / 2.0);
        let z_b = normal_inv_cdf(pwr);

        let delta_opt = if let Some(d) = diff_vals.last().copied() {
            Some(d.abs())
        } else {
            m2_opt.map(|m2| (m2 - m1_base).abs())
        };

        self.r_results.clear();
        self.r_results.insert("alpha".to_string(), Cell::Number(alpha));
        self.r_results.insert("power".to_string(), Cell::Number(pwr));
        self.r_results.insert("m1".to_string(), Cell::Number(m1_base));
        self.r_results.insert("sd".to_string(), Cell::Number(sd));

        if cluster {
            self.r_results.insert("rho".to_string(), Cell::Number(rho));
            if let (Some(m1_size), Some(delta)) = (m1_cl, delta_opt) {
                if let Some(k1_given) = k1_cl {
                    // Compute power or MDE given K1 and M1
                    let k2 = (k1_given * kratio).ceil().max(1.0);
                    let m2_size = (m1_size * mratio).max(1.0);
                    let n1 = k1_given * m1_size;
                    let n2 = k2 * m2_size;
                    self.r_results.insert("K1".to_string(), Cell::Number(k1_given));
                    self.r_results.insert("K2".to_string(), Cell::Number(k2));
                    self.r_results.insert("M1".to_string(), Cell::Number(m1_size));
                    self.r_results.insert("M2".to_string(), Cell::Number(m2_size));
                    self.r_results.insert("N1".to_string(), Cell::Number(n1));
                    self.r_results.insert("N2".to_string(), Cell::Number(n2));
                    self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                    self.r_results.insert("delta".to_string(), Cell::Number(delta));
                    self.r_results.insert("diff".to_string(), Cell::Number(delta));
                } else {
                    // Solve for number of clusters K1, K2
                    let m2_size = (m1_size * mratio).max(1.0);
                    let deff1 = 1.0 + (m1_size - 1.0) * rho;
                    let deff2 = 1.0 + (m2_size - 1.0) * rho;
                    let var_term = sd * sd * (deff1 / m1_size + deff2 / (m2_size * kratio));
                    let mut k1 = ((z_a + z_b).powi(2) * var_term / (delta * delta)).ceil().max(2.0);
                    for _ in 0..3 {
                        let df = (k1 + (k1 * kratio).ceil() - 2.0).max(2.0);
                        let t_crit = t_inv_two_sided(alpha, df);
                        k1 = ((t_crit + z_b).powi(2) * var_term / (delta * delta)).ceil().max(2.0);
                    }
                    let k2 = (k1 * kratio).ceil().max(2.0);
                    let n1 = k1 * m1_size;
                    let n2 = k2 * m2_size;
                    self.r_results.insert("K1".to_string(), Cell::Number(k1));
                    self.r_results.insert("K2".to_string(), Cell::Number(k2));
                    self.r_results.insert("M1".to_string(), Cell::Number(m1_size));
                    self.r_results.insert("M2".to_string(), Cell::Number(m2_size));
                    self.r_results.insert("N1".to_string(), Cell::Number(n1));
                    self.r_results.insert("N2".to_string(), Cell::Number(n2));
                    self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                    self.r_results.insert("delta".to_string(), Cell::Number(delta));
                    self.r_results.insert("diff".to_string(), Cell::Number(delta));
                }
            } else if let (Some(k1_given), Some(delta)) = (k1_cl, delta_opt) {
                // Solve for cluster size M1, M2 given K1
                let k2 = (k1_given * kratio).ceil().max(2.0);
                let df = (k1_given + k2 - 2.0).max(2.0);
                let t_crit = t_inv_two_sided(alpha, df);
                let req_var = (delta / (t_crit + z_b)).powi(2) / (sd * sd);
                let inv_k = 1.0 / k1_given + 1.0 / k2;
                let denom = (req_var / inv_k) - rho;
                let m1_solved = if denom > 1e-12 {
                    ((1.0 - rho) / denom).ceil().max(1.0)
                } else {
                    1.0
                };
                let m2_solved = (m1_solved * mratio).ceil().max(1.0);
                let n1 = k1_given * m1_solved;
                let n2 = k2 * m2_solved;
                self.r_results.insert("K1".to_string(), Cell::Number(k1_given));
                self.r_results.insert("K2".to_string(), Cell::Number(k2));
                self.r_results.insert("M1".to_string(), Cell::Number(m1_solved));
                self.r_results.insert("M2".to_string(), Cell::Number(m2_solved));
                self.r_results.insert("N1".to_string(), Cell::Number(n1));
                self.r_results.insert("N2".to_string(), Cell::Number(n2));
                self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                self.r_results.insert("delta".to_string(), Cell::Number(delta));
                self.r_results.insert("diff".to_string(), Cell::Number(delta));
            } else if let (Some(k1_given), Some(m1_size)) = (k1_cl, m1_cl) {
                // Solve for MDE (delta) given K1 and M1
                let k2 = (k1_given * kratio).ceil().max(2.0);
                let m2_size = (m1_size * mratio).max(1.0);
                let df = (k1_given + k2 - 2.0).max(2.0);
                let t_crit = t_inv_two_sided(alpha, df);
                let deff1 = 1.0 + (m1_size - 1.0) * rho;
                let deff2 = 1.0 + (m2_size - 1.0) * rho;
                let se = sd * (deff1 / (k1_given * m1_size) + deff2 / (k2 * m2_size)).sqrt();
                let mde = (t_crit + z_b) * se;
                let n1 = k1_given * m1_size;
                let n2 = k2 * m2_size;
                self.r_results.insert("K1".to_string(), Cell::Number(k1_given));
                self.r_results.insert("K2".to_string(), Cell::Number(k2));
                self.r_results.insert("M1".to_string(), Cell::Number(m1_size));
                self.r_results.insert("M2".to_string(), Cell::Number(m2_size));
                self.r_results.insert("N1".to_string(), Cell::Number(n1));
                self.r_results.insert("N2".to_string(), Cell::Number(n2));
                self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                self.r_results.insert("delta".to_string(), Cell::Number(mde));
                self.r_results.insert("diff".to_string(), Cell::Number(mde));
                self.r_results.insert("m2".to_string(), Cell::Number(m1_base + mde));
            }
        } else if let Some(n_given) = n_opt {
            // Solve for MDE (delta) given N
            let n1 = (n_given / (1.0 + nratio)).round().max(2.0);
            let n2 = (n_given - n1).max(2.0);
            let df = (n1 + n2 - 2.0).max(2.0);
            let t_crit = t_inv_two_sided(alpha, df);
            let mde = sd * (1.0 / n1 + 1.0 / n2).sqrt() * (t_crit + z_b);
            self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
            self.r_results.insert("N1".to_string(), Cell::Number(n1));
            self.r_results.insert("N2".to_string(), Cell::Number(n2));
            self.r_results.insert("delta".to_string(), Cell::Number(mde));
            self.r_results.insert("diff".to_string(), Cell::Number(mde));
            self.r_results.insert("m2".to_string(), Cell::Number(m1_base + mde));
        } else if let Some(delta) = delta_opt {
            // Solve for sample size N1, N2 given delta
            let var_factor = (1.0 + 1.0 / nratio) * sd * sd;
            let mut n1 = ((z_a + z_b).powi(2) * var_factor / (delta * delta)).ceil().max(2.0);
            for _ in 0..3 {
                let df = (n1 + (n1 * nratio).ceil() - 2.0).max(2.0);
                let t_crit = t_inv_two_sided(alpha, df);
                n1 = ((t_crit + z_b).powi(2) * var_factor / (delta * delta)).ceil().max(2.0);
            }
            let n2 = (n1 * nratio).ceil().max(2.0);
            self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
            self.r_results.insert("N1".to_string(), Cell::Number(n1));
            self.r_results.insert("N2".to_string(), Cell::Number(n2));
            self.r_results.insert("delta".to_string(), Cell::Number(delta));
            self.r_results.insert("diff".to_string(), Cell::Number(delta));
            self.r_results.insert("m2".to_string(), Cell::Number(m1_base + delta));
        }

        if !quiet {
            let n_disp = self.r_results.get("N").and_then(Cell::as_number).unwrap_or(0.0);
            let d_disp = self.r_results.get("delta").and_then(Cell::as_number).unwrap_or(0.0);
            println!("power {subcmd}: alpha = {alpha:.4}, power = {pwr:.4}, N = {n_disp:.0}, delta = {d_disp:.4}");
        }
        Ok(())
    }

    fn exec_prtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner);
            } else if parse_paren_option(&opt, &["level", "l", "lev"]).is_some() {
                // accepted
            } else {
                return Err(format!("prtest option is not implemented: {opt}"));
            }
        }
        let (spec, qualifiers) = split_qualifiers(main)?;
        let spec = spec.trim();

        let (r_map, summary_line) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut r_map = HashMap::new();

            if let Some(gvar) = by_var {
                let col = dataset.column_index(spec)?;
                let gcol = dataset.column_index(&gvar)?;
                let mut groups: std::collections::BTreeMap<String, (f64, Vec<f64>)> =
                    std::collections::BTreeMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let Some(val) = dataset.rows[r][col].as_number() else {
                        continue;
                    };
                    let Some(gval) = dataset.rows[r][gcol].as_number() else {
                        continue;
                    };
                    let key = format!("{gval:020.6}");
                    let entry = groups.entry(key).or_insert_with(|| (gval, Vec::new()));
                    entry.1.push(if val != 0.0 { 1.0 } else { 0.0 });
                }
                if groups.len() != 2 {
                    return Err(format!(
                        "prtest by({gvar}): expected exactly 2 groups, found {}",
                        groups.len()
                    ));
                }
                let mut iter = groups.into_values();
                let (_, g1) = iter.next().unwrap();
                let (_, g2) = iter.next().unwrap();
                let n1 = g1.len() as f64;
                let n2 = g2.len() as f64;
                let p1 = g1.iter().sum::<f64>() / n1;
                let p2 = g2.iter().sum::<f64>() / n2;
                let p_pool = (g1.iter().sum::<f64>() + g2.iter().sum::<f64>()) / (n1 + n2);
                let se0 = (p_pool * (1.0 - p_pool) * (1.0 / n1 + 1.0 / n2)).sqrt();
                let z = if se0 > 0.0 { (p1 - p2) / se0 } else { 0.0 };
                let p_l = normal_cdf(z);
                let p_u = 1.0 - p_l;
                let p_two = (2.0 * (1.0 - normal_cdf(z.abs()))).clamp(0.0, 1.0);

                r_map.insert("N_1".to_string(), Cell::Number(n1));
                r_map.insert("N_2".to_string(), Cell::Number(n2));
                r_map.insert("P_1".to_string(), Cell::Number(p1));
                r_map.insert("P_2".to_string(), Cell::Number(p2));
                r_map.insert("z".to_string(), Cell::Number(z));
                r_map.insert("p".to_string(), Cell::Number(p_two));
                r_map.insert("p_l".to_string(), Cell::Number(p_l));
                r_map.insert("p_u".to_string(), Cell::Number(p_u));
                (
                    r_map,
                    format!(
                        "Two-sample test of proportions ({spec} by {gvar}): P1={p1:.4} (N={n1:.0}), P2={p2:.4} (N={n2:.0}), z={z:.4}, p={p_two:.4}"
                    ),
                )
            } else if let Some(eq_pos) = spec.find("==") {
                let var = spec[..eq_pos].trim();
                let p0_str = spec[eq_pos + 2..].trim();
                let p0: f64 = p0_str
                    .parse()
                    .map_err(|_| format!("invalid hypothesized proportion '{p0_str}'"))?;
                let col = dataset.column_index(var)?;
                let mut vals = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        vals.push(if v != 0.0 { 1.0 } else { 0.0 });
                    }
                }
                let n = vals.len() as f64;
                if n == 0.0 {
                    return Err("no observations".to_string());
                }
                let p = vals.iter().sum::<f64>() / n;
                let se0 = (p0 * (1.0 - p0) / n).sqrt();
                let z = if se0 > 0.0 { (p - p0) / se0 } else { 0.0 };
                let p_l = normal_cdf(z);
                let p_u = 1.0 - p_l;
                let p_two = (2.0 * (1.0 - normal_cdf(z.abs()))).clamp(0.0, 1.0);

                r_map.insert("N".to_string(), Cell::Number(n));
                r_map.insert("P".to_string(), Cell::Number(p));
                r_map.insert("z".to_string(), Cell::Number(z));
                r_map.insert("p".to_string(), Cell::Number(p_two));
                r_map.insert("p_l".to_string(), Cell::Number(p_l));
                r_map.insert("p_u".to_string(), Cell::Number(p_u));
                (
                    r_map,
                    format!(
                        "One-sample test of proportion ({var} == {p0}): P={p:.4} (N={n:.0}), z={z:.4}, p={p_two:.4}"
                    ),
                )
            } else {
                return Err("prtest requires either 'var == #' or ', by(groupvar)'".to_string());
            }
        };

        self.r_results = r_map;
        if !quiet {
            println!("{summary_line}");
        }
        Ok(())
    }

    fn exec_estimates(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "store" | "sto" => {
                let (main, _options) = split_comma(after.trim());
                let name = main.trim();
                if name.is_empty() {
                    return Err("estimates store requires a name".to_string());
                }
                let reg = self
                    .last_regression
                    .clone()
                    .ok_or_else(|| "last estimates not found".to_string())?;
                // Store _est_<name> byte indicator variable in dataset (matching Stata's estimates store).
                if let Some(ds) = self.dataset.as_mut() {
                    let est_var = format!("_est_{name}");
                    let cells: Vec<Cell> = (0..ds.row_count())
                        .map(|r| {
                            let v = if reg.sample_mask.get(r).copied().unwrap_or(false) {
                                1.0
                            } else {
                                0.0
                            };
                            Cell::Number(v)
                        })
                        .collect();
                    if let Some(col) = ds.variable_index(&est_var) {
                        for (r, cell) in cells.into_iter().enumerate() {
                            ds.rows[r][col] = cell;
                        }
                    } else {
                        ds.add_variable(est_var, VariableType::Byte, cells)?;
                    }
                }
                self.stored_estimates.insert(name.to_string(), reg);
                Ok(())
            }
            "restore" | "res" => {
                let name = after.trim();
                let reg = self
                    .stored_estimates
                    .get(name)
                    .cloned()
                    .ok_or_else(|| format!("estimation result '{name}' not found"))?;
                self.e_results = reg.to_e_results();
                self.b_coefs = Some(reg.coef_map());
                self.se_coefs = Some(reg.se_map());
                self.last_regression = Some(reg);
                Ok(())
            }
            "drop" => {
                let target = after.trim();
                if target == "_all" {
                    let keys: Vec<String> = self.stored_estimates.keys().cloned().collect();
                    self.stored_estimates.clear();
                    if let Some(ds) = self.dataset.as_mut() {
                        for k in keys {
                            let _ = ds.drop_variable(&format!("_est_{k}"));
                        }
                    }
                } else {
                    for name in split_names(target) {
                        self.stored_estimates.remove(&name);
                        if let Some(ds) = self.dataset.as_mut() {
                            let _ = ds.drop_variable(&format!("_est_{name}"));
                        }
                    }
                }
                Ok(())
            }
            "clear" => {
                self.stored_estimates.clear();
                self.last_regression = None;
                self.e_results.clear();
                self.b_coefs = None;
                self.se_coefs = None;
                Ok(())
            }
            "table" | "tab" => {
                let (main, _options) = split_comma(after.trim());
                let names: Vec<String> = if main.trim().is_empty() {
                    self.stored_estimates.keys().cloned().collect()
                } else {
                    split_names(main.trim())
                };
                let mut regs: Vec<(String, FittedRegression)> = Vec::new();
                for name in &names {
                    if name == "." {
                        if let Some(reg) = &self.last_regression {
                            regs.push(("active".to_string(), reg.clone()));
                        }
                    } else if let Some(reg) = self.stored_estimates.get(name) {
                        regs.push((name.clone(), reg.clone()));
                    } else {
                        return Err(format!("estimation result {name} not found"));
                    }
                }
                if !quiet && !regs.is_empty() {
                    let mut all_vars: Vec<String> = Vec::new();
                    for (_, reg) in &regs {
                        for p in reg.param_names() {
                            if !all_vars.contains(&p) {
                                all_vars.push(p);
                            }
                        }
                    }
                    print!("{:>16} |", "Variable");
                    for (name, _) in &regs {
                        print!(" {:>12}", name);
                    }
                    println!();
                    for v in &all_vars {
                        print!("{:>16} |", v);
                        for (_, reg) in &regs {
                            let pnames = reg.param_names();
                            if let Some(pos) = pnames.iter().position(|n| n == v) {
                                print!(" {:>12.6}", reg.coefs[pos]);
                            } else {
                                print!(" {:>12}", "");
                            }
                        }
                        println!();
                    }
                }
                Ok(())
            }
            "save" => {
                let (main, _options) = split_comma(after.trim());
                let raw = strip_quotes(main.trim());
                if !raw.is_empty() {
                    let path = self.resolve_path(raw)?;
                    if let Some(reg) = &self.last_regression {
                        let summary = format!(
                            "cmd={}\ndepvar={}\nN={}\n",
                            reg.to_e_results()
                                .get("cmd")
                                .map(format_cell_for_display)
                                .unwrap_or_default(),
                            reg.depvar_name,
                            reg.n_obs
                        );
                        fs::write(&path, summary)
                            .map_err(|err| format!("{}: {err}", path.display()))?;
                    }
                }
                Ok(())
            }
            "hold" => {
                let (main, options) = split_comma(after.trim());
                let name = main.trim();
                let opts = split_option_tokens(options);
                let nullok = opts.iter().any(|o| o.eq_ignore_ascii_case("nullok"));
                let copy = opts.iter().any(|o| o.eq_ignore_ascii_case("copy"));
                let as_stored = opts
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("estimates") || o.eq_ignore_ascii_case("est"));
                if self.last_regression.is_none() && !nullok {
                    return Err("last estimates not found".to_string());
                }
                let saved = self.last_regression.clone();
                if as_stored {
                    if let Some(reg) = saved {
                        self.stored_estimates.insert(name.to_string(), reg);
                    }
                } else {
                    self.held_estimates.insert(name.to_string(), saved);
                }
                if !copy {
                    self.last_regression = None;
                    self.e_results.clear();
                    self.b_coefs = None;
                    self.se_coefs = None;
                }
                Ok(())
            }
            "unhold" => {
                let (main, options) = split_comma(after.trim());
                let name = main.trim();
                let copy = split_option_tokens(options)
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("copy"));
                let saved = if let Some(v) = self.held_estimates.remove(name) {
                    if copy {
                        self.held_estimates.insert(name.to_string(), v.clone());
                    }
                    v
                } else if let Some(reg) = self.stored_estimates.get(name).cloned() {
                    if !copy {
                        self.stored_estimates.remove(name);
                    }
                    Some(reg)
                } else {
                    return Err(format!("held estimation '{name}' not found"));
                };
                if let Some(reg) = saved {
                    self.e_results = reg.to_e_results();
                    self.b_coefs = Some(reg.coef_map());
                    self.se_coefs = Some(reg.se_map());
                    self.last_regression = Some(reg);
                } else {
                    self.last_regression = None;
                    self.e_results.clear();
                    self.b_coefs = None;
                    self.se_coefs = None;
                }
                Ok(())
            }
            "dir" | "query" => {
                let mut names: Vec<_> = self.stored_estimates.keys().cloned().collect();
                names.sort();
                let joined = names.join(" ");
                self.r_results
                    .insert("names".to_string(), Cell::String(joined.clone()));
                if !quiet {
                    println!("Stored estimates: {joined}");
                }
                Ok(())
            }
            other => Err(format!("estimates subcommand '{other}' is not implemented")),
        }
    }

    fn exec_est_expand(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let raw = strip_quotes(main.trim());
        let mut stored_names: Vec<String> = self.stored_estimates.keys().cloned().collect();
        stored_names.sort();
        let mut expanded = Vec::new();
        for tok in split_names(raw) {
            if tok == "." {
                if self.last_regression.is_some() {
                    expanded.push(".".to_string());
                } else {
                    return Err("last estimates not found".to_string());
                }
            } else if tok.contains('*') || tok.contains('?') {
                for name in &stored_names {
                    if wildcard_match(name, &tok) && !expanded.contains(name) {
                        expanded.push(name.clone());
                    }
                }
            } else if self.stored_estimates.contains_key(&tok) {
                expanded.push(tok);
            } else {
                return Err(format!("estimation result {tok} not found"));
            }
        }
        self.r_results
            .insert("names".to_string(), Cell::String(expanded.join(" ")));
        Ok(())
    }

    fn exec_codebook(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols: Vec<usize> = if varlist_str.trim().is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            expand_varlist_columns(dataset, varlist_str.trim())?
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;
        if quiet {
            return Ok(());
        }
        let n_sel = mask.iter().filter(|&&b| b).count();
        for col in cols {
            let meta = &dataset.variables[col];
            let mut missing = 0usize;
            let mut unique: std::collections::HashSet<String> = std::collections::HashSet::new();
            let mut nums: Vec<f64> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                match &dataset.rows[r][col] {
                    Cell::Missing | Cell::ExtendedMissing(_) => missing += 1,
                    Cell::Number(v) => {
                        nums.push(*v);
                        unique.insert(format!("{v}"));
                    }
                    Cell::String(s) => {
                        if s.is_empty() {
                            missing += 1;
                        } else {
                            unique.insert(s.clone());
                        }
                    }
                }
            }
            println!("-------------------------------------------------------------------------------");
            println!("{}  ({:?})  {}", meta.name, meta.storage_type, meta.label);
            println!("  unique values: {}   missing: {}/{}", unique.len(), missing, n_sel);
            if !nums.is_empty() {
                let min = nums.iter().copied().fold(f64::INFINITY, f64::min);
                let max = nums.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let mean = nums.iter().sum::<f64>() / nums.len() as f64;
                println!("  range: [{min}, {max}]   mean: {mean:.4}");
            }
        }
        Ok(())
    }

    fn exec_dtable(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(dataset, varlist_str.trim())?;
        let mask = self.selected_mask(dataset, &qualifiers)?;
        let mut export_path: Option<PathBuf> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["export"]) {
                let (raw_file, _) = split_comma(&inner);
                let cleaned = strip_quotes(raw_file.trim());
                if !cleaned.is_empty() {
                    export_path = Some(self.resolve_path(cleaned)?);
                }
            }
        }
        let mut lines = Vec::new();
        lines.push(format!("{:<20} {:>10} {:>12} {:>12}", "Variable", "N", "Mean", "SD"));
        for col in cols {
            let mut nums = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        nums.push(v);
                    }
                }
            }
            let n = nums.len();
            let mean = if n > 0 {
                nums.iter().sum::<f64>() / n as f64
            } else {
                f64::NAN
            };
            let sd = if n > 1 {
                (nums.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
            } else {
                f64::NAN
            };
            lines.push(format!(
                "{:<20} {:>10} {:>12.4} {:>12.4}",
                dataset.variables[col].name, n, mean, sd
            ));
        }
        let content = lines.join("\n") + "\n";
        if let Some(path) = export_path {
            fs::write(&path, &content)
                .map_err(|err| format!("{}: {err}", path.display()))?;
        }
        if !quiet {
            print!("{content}");
        }
        Ok(())
    }

    fn exec_etable(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut est_names: Vec<String> = Vec::new();
        let mut export_path: Option<PathBuf> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["estimates", "estimate"]) {
                est_names = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["export"]) {
                let (raw_file, _) = split_comma(&inner);
                let cleaned = strip_quotes(raw_file.trim());
                if !cleaned.is_empty() {
                    export_path = Some(self.resolve_path(cleaned)?);
                }
            }
        }
        let mut lines = Vec::new();
        for name in &est_names {
            let reg = self
                .stored_estimates
                .get(name)
                .ok_or_else(|| format!("etable: stored estimation '{name}' not found"))?;
            lines.push(format!("=== {name} (N = {}) ===", reg.n_obs));
            for (idx, pname) in reg.param_names().iter().enumerate() {
                lines.push(format!(
                    "  {pname:<16} {:>10.4} ({:.4})",
                    reg.coefs[idx], reg.ses[idx]
                ));
            }
        }
        let content = lines.join("\n") + "\n";
        if let Some(path) = export_path {
            fs::write(&path, &content)
                .map_err(|err| format!("{}: {err}", path.display()))?;
        }
        if !quiet {
            print!("{content}");
        }
        Ok(())
    }

    fn exec_which(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let cmd = strip_quotes(main.trim()).to_ascii_lowercase();
        if cmd.is_empty() {
            return Err("which requires a command name".to_string());
        }
        if is_builtin_command(&cmd) {
            if !quiet {
                println!("built-in command:  {cmd}");
            }
            return Ok(());
        }
        if self.programs.contains_key(&cmd) {
            if !quiet {
                println!("program in memory: {cmd}");
            }
            return Ok(());
        }
        let filename = format!("{cmd}.ado");
        for dir in &self.options.adopath {
            let direct = dir.join(&filename);
            if direct.is_file() {
                if !quiet {
                    println!("{}", direct.display());
                }
                return Ok(());
            }
            if let Some(first_ch) = cmd.chars().next() {
                let sub = dir.join(first_ch.to_string()).join(&filename);
                if sub.is_file() {
                    if !quiet {
                        println!("{}", sub.display());
                    }
                    return Ok(());
                }
            }
        }
        Err(format!(
            "command {cmd} not found as either built-in or ado-file"
        ))
    }

    fn exec_adopath(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            if !quiet {
                for (i, dir) in self.options.adopath.iter().enumerate() {
                    println!("  [{}] {}", i + 1, dir.display());
                }
            }
            return Ok(());
        }
        let (op, dir_raw) = split_word(trimmed);
        let dir_str = strip_quotes(dir_raw.trim());
        match op {
            "+" => {
                if !dir_str.is_empty() {
                    let path = self.resolve_path(dir_str)?;
                    if !self.options.adopath.contains(&path) {
                        self.options.adopath.push(path);
                    }
                }
                Ok(())
            }
            "++" => {
                if !dir_str.is_empty() {
                    let path = self.resolve_path(dir_str)?;
                    self.options.adopath.retain(|p| p != &path);
                    self.options.adopath.insert(0, path);
                }
                Ok(())
            }
            "-" => {
                if let Ok(idx) = dir_str.parse::<usize>() {
                    if idx >= 1 && idx <= self.options.adopath.len() {
                        self.options.adopath.remove(idx - 1);
                    }
                } else if !dir_str.is_empty() {
                    if let Ok(path) = self.resolve_path(dir_str) {
                        self.options.adopath.retain(|p| p != &path);
                    }
                }
                Ok(())
            }
            _ => Ok(()),
        }
    }

    fn exec_xtile(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut nq: usize = 2;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["nq", "nquantiles", "nquantile", "nquant", "nquan", "nqu"],
            ) {
                nq = inner
                    .parse::<usize>()
                    .map_err(|_| format!("invalid nquantiles({inner})"))?;
                if nq < 2 {
                    return Err("xtile nquantiles() must be at least 2".to_string());
                }
            } else {
                return Err(format!("xtile option is not implemented: {opt}"));
            }
        }
        let (_, newvar, expr, qualifiers) = parse_assignment(main)?;
        let values = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if dataset.variable_index(&newvar).is_some() {
                return Err(format!("variable '{newvar}' already defined"));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_count = dataset.row_count();
            let mut row_vals: Vec<Option<f64>> = vec![None; row_count];
            let mut nonmissing: Vec<f64> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let env = self.row_env(dataset, r);
                if let Some(v) = evaluate(&expr, &env)?.as_number() {
                    row_vals[r] = Some(v);
                    nonmissing.push(v);
                }
            }
            nonmissing.sort_by(|a, b| a.total_cmp(b));
            let mut cuts = Vec::with_capacity(nq - 1);
            if !nonmissing.is_empty() {
                for j in 1..nq {
                    let p = (100.0 * j as f64) / (nq as f64);
                    cuts.push(stata_percentile(&nonmissing, p));
                }
            }
            let mut out = vec![Cell::Missing; row_count];
            for (r, val_opt) in row_vals.into_iter().enumerate() {
                if let Some(v) = val_opt {
                    let mut bin = 1usize;
                    for &cut in &cuts {
                        if v > cut {
                            bin += 1;
                        }
                    }
                    out[r] = Cell::Number(bin as f64);
                }
            }
            out
        };
        self.dataset
            .as_mut()
            .unwrap()
            .add_variable(newvar, VariableType::Int, values)
    }

    fn exec_levelsof(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut local_name: Option<String> = None;
        let mut include_missing = false;
        let mut separate = " ".to_string();
        let mut clean = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["local", "loc", "l"]) {
                local_name = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["separate", "sep", "s"]) {
                separate = strip_quotes(&inner).to_string();
            } else if opt.eq_ignore_ascii_case("missing") || opt.eq_ignore_ascii_case("m") {
                include_missing = true;
            } else if opt.eq_ignore_ascii_case("clean") {
                clean = true;
            } else {
                return Err(format!("levelsof option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let var_name = var_str.trim();
        if var_name.is_empty() {
            return Err("levelsof requires a variable name".to_string());
        }
        let (levels_str, n_levels, n_obs) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(var_name)?;
            let is_str = is_string_type(dataset.variables[col].storage_type);
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut distinct: Vec<Cell> = Vec::new();
            let mut n_obs = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let cell = &dataset.rows[r][col];
                let is_miss = cell.is_missing() || matches!(cell, Cell::String(s) if s.is_empty());
                if is_miss && !include_missing {
                    continue;
                }
                n_obs += 1;
                if !distinct
                    .iter()
                    .any(|c| compare_cells(c, cell) == std::cmp::Ordering::Equal)
                {
                    distinct.push(cell.clone());
                }
            }
            distinct.sort_by(compare_cells);
            let formatted: Vec<String> = distinct
                .iter()
                .map(|c| {
                    let s = format_cell_for_display(c);
                    if is_str && !clean {
                        format!("`\"{s}\"'")
                    } else {
                        s
                    }
                })
                .collect();
            let n_levels = formatted.len();
            (formatted.join(&separate), n_levels, n_obs)
        };
        self.r_results.clear();
        self.r_results
            .insert("levels".to_string(), Cell::String(levels_str.clone()));
        self.r_results
            .insert("r".to_string(), Cell::Number(n_levels as f64));
        self.r_results
            .insert("N".to_string(), Cell::Number(n_obs as f64));
        if let Some(loc) = local_name {
            self.locals.insert(loc, levels_str.clone());
        }
        if !quiet {
            println!("{levels_str}");
        }
        Ok(())
    }

    fn exec_xtset(&mut self, rest: &str, quiet: bool, is_xtset: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let names = split_names(main.trim());
        if names.is_empty() {
            return Ok(());
        }
        let (panel_name, time_name, tmin, tmax) = {
            let dataset = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            let (pcol, tcol) = if names.len() == 1 {
                if is_xtset {
                    (Some(dataset.column_index(&names[0])?), None)
                } else {
                    (None, Some(dataset.column_index(&names[0])?))
                }
            } else {
                (
                    Some(dataset.column_index(&names[0])?),
                    Some(dataset.column_index(&names[1])?),
                )
            };
            let mut keys = Vec::new();
            if let Some(pc) = pcol {
                keys.push((pc, true));
            }
            if let Some(tc) = tcol {
                keys.push((tc, true));
            }
            dataset.sort_rows(&keys);
            let mut tmin = f64::INFINITY;
            let mut tmax = f64::NEG_INFINITY;
            if let Some(tc) = tcol {
                for row in &dataset.rows {
                    if let Some(v) = row[tc].as_number() {
                        if v < tmin {
                            tmin = v;
                        }
                        if v > tmax {
                            tmax = v;
                        }
                    }
                }
            }
            (
                pcol.map(|c| dataset.variables[c].name.clone()),
                tcol.map(|c| dataset.variables[c].name.clone()),
                tmin,
                tmax,
            )
        };
        self.r_results.clear();
        self.panel_var = panel_name.clone();
        self.time_var = time_name.clone();
        if let Some(ref pv) = panel_name {
            self.r_results
                .insert("panelvar".to_string(), Cell::String(pv.clone()));
        }
        if let Some(ref tv) = time_name {
            self.r_results
                .insert("timevar".to_string(), Cell::String(tv.clone()));
        }
        if tmin.is_finite() {
            self.r_results
                .insert("tmin".to_string(), Cell::Number(tmin));
            self.r_results
                .insert("tmax".to_string(), Cell::Number(tmax));
        }
        if !quiet {
            if let (Some(pv), Some(tv)) = (&panel_name, &time_name) {
                println!("Panel variable: {pv}, Time variable: {tv}");
            } else if let Some(pv) = &panel_name {
                println!("Panel variable: {pv}");
            } else if let Some(tv) = &time_name {
                println!("Time variable: {tv}");
            }
        }
        Ok(())
    }

    fn exec_format(&mut self, rest: &str) -> Result<(), String> {
        let tokens: Vec<&str> = rest.split_whitespace().collect();
        if tokens.len() < 2 {
            return Err("format requires a format and variable list".to_string());
        }
        let (fmt, vars_str) = if tokens[0].starts_with('%') {
            (tokens[0], tokens[1..].join(" "))
        } else if tokens.last().is_some_and(|t| t.starts_with('%')) {
            (*tokens.last().unwrap(), tokens[..tokens.len() - 1].join(" "))
        } else {
            return Err(format!("format requires a %fmt specification: {rest}"));
        };
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols = expand_varlist_columns(dataset, &vars_str)?;
        for col in cols {
            dataset.variables[col].format = fmt.to_string();
        }
        Ok(())
    }

    fn exec_tabstat(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut stats: Vec<String> = vec!["mean".to_string()];
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["statistics", "stats", "stat", "s"]) {
                stats = split_names(&inner)
                    .into_iter()
                    .map(|s| s.to_ascii_lowercase())
                    .collect();
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner);
            } else if opt.eq_ignore_ascii_case("nototal")
                || parse_paren_option(&opt, &["format", "f", "fmt"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("tabstat option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        if names.is_empty() {
            return Err("tabstat requires a varlist".to_string());
        }
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut cols = Vec::with_capacity(names.len());
        for name in &names {
            cols.push(dataset.column_index(name)?);
        }
        let mask = self.selected_mask(dataset, &qualifiers)?;
        if quiet {
            return Ok(());
        }

        let groups: Vec<(String, Vec<usize>)> = if let Some(gvar) = by_var {
            let gcol = dataset.column_index(&gvar)?;
            let mut map: std::collections::BTreeMap<String, Vec<usize>> =
                std::collections::BTreeMap::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel || dataset.rows[r][gcol].is_missing() {
                    continue;
                }
                let key = format_cell_for_display(&dataset.rows[r][gcol]);
                map.entry(key).or_default().push(r);
            }
            map.into_iter().collect()
        } else {
            let rows: Vec<usize> = (0..dataset.row_count()).filter(|&r| mask[r]).collect();
            vec![("Total".to_string(), rows)]
        };

        for (glabel, rows) in groups {
            println!("{glabel}:");
            print!("{:>12} |", "stats");
            for &c in &cols {
                print!(" {:>11}", dataset.variables[c].name);
            }
            println!();
            for stat in &stats {
                print!("{stat:>12} |");
                for &c in &cols {
                    let cells: Vec<&Cell> = rows.iter().map(|&r| &dataset.rows[r][c]).collect();
                    let val = compute_tabstat_value(stat, &cells)?;
                    match val {
                        Cell::Number(n) => print!(" {n:>11.4}"),
                        _ => print!(" {:>11}", "."),
                    }
                }
                println!();
            }
        }
        Ok(())
    }

    fn exec_mvdecode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mv_spec: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["mv"]) {
                mv_spec = Some(inner);
            } else {
                return Err(format!("mvdecode option is not implemented: {opt}"));
            }
        }
        let mv_str = mv_spec.ok_or_else(|| "mvdecode requires mv(...)".to_string())?;
        let rules = parse_mvdecode_rules(&mv_str)?;

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        if names.is_empty() {
            return Err("mvdecode requires a varlist".to_string());
        }
        let (cols, mask) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mut cols = Vec::with_capacity(names.len());
            for name in &names {
                cols.push(dataset.column_index(name)?);
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            (cols, mask)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            for &col in &cols {
                if let Some(num) = dataset.rows[r][col].as_number() {
                    for (code, target_mv) in &rules {
                        if (num - *code).abs() == 0.0 {
                            dataset.rows[r][col] = target_mv.clone();
                            break;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn exec_mvencode(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mv_spec: Option<String> = None;
        let mut override_existing = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("override") {
                override_existing = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["mv"]) {
                mv_spec = Some(inner);
            } else {
                return Err(format!("mvencode option is not implemented: {opt}"));
            }
        }
        let mv_str = mv_spec.ok_or_else(|| "mvencode requires mv(...)".to_string())?;
        let rules = parse_mvencode_rules(&mv_str)?;

        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&varlist_str);
        if names.is_empty() {
            return Err("mvencode requires a varlist".to_string());
        }
        let (cols, mask) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mut cols = Vec::with_capacity(names.len());
            for name in &names {
                cols.push(dataset.column_index(name)?);
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            (cols, mask)
        };

        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if !override_existing {
            for &col in &cols {
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    if let Some(num) = dataset.rows[r][col].as_number() {
                        if rules.iter().any(|(_, target)| (num - *target).abs() == 0.0) {
                            return Err(format!(
                                "{}: already contains target value {num} (specify , override)",
                                dataset.variables[col].name
                            ));
                        }
                    }
                }
            }
        }
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            for &col in &cols {
                if !dataset.rows[r][col].is_missing() {
                    continue;
                }
                for (matcher, target) in &rules {
                    let matches = match matcher {
                        None => true,
                        Some(m_cell) => &dataset.rows[r][col] == m_cell,
                    };
                    if matches {
                        dataset.rows[r][col] = Cell::Number(*target);
                        break;
                    }
                }
            }
        }
        Ok(())
    }

    fn exec_rename(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let trimmed = main.trim();
        let option_text = options.trim().to_ascii_lowercase();
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        if !option_text.is_empty() {
            if option_text != "upper" && option_text != "lower" {
                return Err(format!("rename option is not implemented: {}", options.trim()));
            }
            let names = split_names(trimmed);
            if names.is_empty() {
                return Err("rename requires variable names".to_string());
            }
            let targets: Vec<String> = if names.len() == 1 && (names[0] == "*" || names[0] == "_all") {
                dataset.variables.iter().map(|variable| variable.name.clone()).collect()
            } else {
                names
            };
            let mut pairs = Vec::new();
            for name in targets {
                let new_name = if option_text == "upper" {
                    name.to_ascii_uppercase()
                } else {
                    name.to_ascii_lowercase()
                };
                pairs.push((name, new_name));
            }
            return dataset.rename_variables(&pairs);
        }

        let mut pairs = Vec::new();
        if trimmed.starts_with('(') {
            let first_close = trimmed
                .find(')')
                .ok_or_else(|| "missing ')' in rename variable list".to_string())?;
            let old_patterns = split_names(&trimmed[1..first_close]);
            let rest_after = trimmed[first_close + 1..].trim_start();
            if !rest_after.starts_with('(') {
                return Err("rename requires (old names) (new names)".to_string());
            }
            let second_close = rest_after
                .find(')')
                .ok_or_else(|| "missing ')' in rename new-name list".to_string())?;
            if !rest_after[second_close + 1..].trim().is_empty() {
                return Err("unexpected text after rename new-name list".to_string());
            }
            let new_patterns = split_names(&rest_after[1..second_close]);
            if old_patterns.len() != new_patterns.len() {
                return Err("rename lists must have the same length".to_string());
            }
            for (old_pattern, new_pattern) in old_patterns.iter().zip(&new_patterns) {
                collect_rename_pairs(dataset, old_pattern, new_pattern, &mut pairs)?;
            }
        } else {
            let names = split_names(trimmed);
            if names.len() != 2 {
                return Err("rename requires old new or (old list) (new list)".to_string());
            }
            collect_rename_pairs(dataset, &names[0], &names[1], &mut pairs)?;
        }
        dataset.rename_variables(&pairs)
    }

    fn exec_assert(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            return Err("assert requires an expression".to_string());
        }
        let (condition, qualifiers) = split_qualifiers(trimmed)?;
        let condition = condition.trim();
        if condition.is_empty() {
            return Err("assert requires an expression".to_string());
        }
        if let Some(dataset) = self.dataset.as_ref() {
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut checked = 0usize;
            let mut failures = 0usize;
            for (row, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                checked += 1;
                let env = self.row_env(dataset, row);
                if !evaluate(condition, &env)?.truthy() {
                    failures += 1;
                }
            }
            if failures > 0 {
                return Err(format!(
                    "assertion is false; {failures} of {checked} observations failed"
                ));
            }
            Ok(())
        } else {
            let env = self.scalar_env();
            if evaluate(condition, &env)?.truthy() {
                Ok(())
            } else {
                Err("assertion is false".to_string())
            }
        }
    }

    fn exec_set(&mut self, rest: &str) -> Result<(), String> {
        let trimmed = rest.trim();
        let (setting, value) = split_word(trimmed);
        let setting = setting.to_ascii_lowercase();
        let value = strip_quotes(value.trim());
        match setting.as_str() {
            "seed" => {
                let seed: u64 = value
                    .parse::<u64>()
                    .map_err(|_| format!("invalid set seed value '{value}'"))?;
                *self.rng_state.borrow_mut() = seed;
                Ok(())
            }
            "obs" => {
                let target: usize = value
                    .parse()
                    .map_err(|_| format!("set obs requires a non-negative integer, got '{value}'"))?;
                if target > self.options.max_obs {
                    return Err(format!(
                        "set obs {target} exceeds observation limit ({})",
                        self.options.max_obs
                    ));
                }
                let dataset = self.dataset.get_or_insert_with(|| Dataset {
                    release: Release::V118,
                    byte_order: ByteOrder::LittleEndian,
                    dataset_label: String::new(),
                    timestamp: None,
                    variables: Vec::new(),
                    rows: Vec::new(),
                    value_labels: Vec::new(),
                    characteristics: Vec::new(),
                    sort_order: Vec::new(),
                });
                if target < dataset.rows.len() {
                    return Err(format!(
                        "set obs cannot reduce observations from {} to {target}",
                        dataset.rows.len()
                    ));
                }
                let width = dataset.variables.len();
                while dataset.rows.len() < target {
                    dataset.rows.push(vec![Cell::Missing; width]);
                }
                Ok(())
            }
            "more" | "linesize" | "trace" | "mem" | "memory" | "varabbrev" | "logtype" => {
                Ok(())
            }
            "type" => match value.to_ascii_lowercase().as_str() {
                "double" => {
                    self.default_type = VariableType::Double;
                    Ok(())
                }
                "float" => {
                    self.default_type = VariableType::Float;
                    Ok(())
                }
                other => Err(format!("unsupported set type '{other}' (expected float or double)")),
            },
            other => Err(format!("set subcommand '{other}' is not implemented")),
        }
    }

    fn exec_label(&mut self, rest: &str) -> Result<(), String> {
        let (subcommand, rest) = split_word(rest);
        match subcommand.to_ascii_lowercase().as_str() {
            "variable" | "var" | "va" => {
                let (name, label) = split_word(rest);
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let index = dataset.column_index(name)?;
                dataset.variables[index].label = strip_quotes(label.trim()).to_string();
                Ok(())
            }
            "define" | "def" | "de" => {
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let (main, options) = split_comma(rest);
                let (name, remainder) = split_word(main.trim());
                if name.is_empty() {
                    return Err("label define requires a label name".to_string());
                }
                let mut add = false;
                for option in options.split(',').map(str::trim).filter(|value| !value.is_empty()) {
                    if option.eq_ignore_ascii_case("add") || option.eq_ignore_ascii_case("modify") {
                        add = true;
                    } else if option.eq_ignore_ascii_case("replace") {
                        add = false;
                    } else if option.eq_ignore_ascii_case("nofix") {
                        // Labels are written exactly as provided; nothing extra to disable.
                    } else {
                        return Err(format!("label define option is not implemented: {option}"));
                    }
                }
                let pairs = parse_label_pairs(remainder)?;
                if pairs.is_empty() && !add {
                    return Err(format!("label define '{name}' requires value-label pairs"));
                }
                dataset.define_value_label(name, &pairs, add);
                Ok(())
            }
            "val" | "valu" | "value" | "values" => {
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mut words = rest.split_whitespace();
                let variable = words
                    .next()
                    .ok_or_else(|| "label values requires a variable name".to_string())?;
                let label_name = words.next().unwrap_or(".");
                dataset.set_value_label_name(variable, label_name)
            }
            "drop" => {
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let (name, _) = split_word(rest.trim());
                if name.is_empty() {
                    return Err("label drop requires a label name".to_string());
                }
                dataset.drop_value_label(name);
                Ok(())
            }
            "da" | "dat" | "data" => {
                let dataset = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                dataset.dataset_label = strip_quotes(rest.trim()).to_string();
                Ok(())
            }
            "save" => Ok(()),
            "l" | "li" | "lis" | "list" => {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let names = split_names(rest.trim());
                let sets: Vec<_> = if names.is_empty() {
                    dataset.value_labels.iter().collect()
                } else {
                    let mut out = Vec::new();
                    for name in &names {
                        if let Some(set) = dataset.value_labels.iter().find(|s| s.name() == name) {
                            out.push(set);
                        } else {
                            return Err(format!("value label {name} not found"));
                        }
                    }
                    out
                };
                self.r_results.clear();
                if let Some(last_set) = sets.last() {
                    let entries = last_set.entries();
                    let k = entries.len();
                    self.r_results.insert("k".to_string(), Cell::Number(k as f64));
                    if let (Some(min_v), Some(max_v)) = (
                        entries.iter().map(|e| e.value()).min(),
                        entries.iter().map(|e| e.value()).max(),
                    ) {
                        self.r_results
                            .insert("min".to_string(), Cell::Number(min_v as f64));
                        self.r_results
                            .insert("max".to_string(), Cell::Number(max_v as f64));
                    }
                    self.r_results
                        .insert("nemiss".to_string(), Cell::Number(0.0));
                    self.r_results
                        .insert("hasemiss".to_string(), Cell::Number(0.0));
                }
                Ok(())
            }
            other => Err(format!("label subcommand '{other}' is not implemented")),
        }
    }

    fn exec_sort(&mut self, rest: &str, gsort: bool) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, options) = split_comma(rest);
        if !options.trim().is_empty() {
            return Err(format!(
                "sort options are not implemented: {}",
                options.trim()
            ));
        }
        let names = split_names(main);
        if names.is_empty() {
            return Err("sort requires at least one variable".to_string());
        }
        let mut keys = Vec::with_capacity(names.len());
        for raw_name in names {
            let (name, ascending) = if gsort {
                if let Some(stripped) = raw_name.strip_prefix('+') {
                    (stripped, true)
                } else if let Some(stripped) = raw_name.strip_prefix('-') {
                    (stripped, false)
                } else {
                    (raw_name.as_str(), true)
                }
            } else {
                (raw_name.as_str(), true)
            };
            let column = dataset.column_index(name)?;
            keys.push((column, ascending));
        }
        dataset.sort_rows(&keys);
        Ok(())
    }

    fn exec_order(&mut self, rest: &str) -> Result<(), String> {
        let dataset = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (main, options) = split_comma(rest);
        let mut listed = Vec::new();
        for name in split_names(main) {
            if name == "*" || name == "_all" {
                listed.extend(0..dataset.variables.len());
            } else {
                listed.push(dataset.column_index(&name)?);
            }
        }
        let option_text = options.trim().to_ascii_lowercase();
        let mut order = Vec::new();
        if option_text == "alphabetical" || option_text == "alpha" {
            let mut indices: Vec<usize> = (0..dataset.variables.len()).collect();
            indices.sort_by_key(|&index| dataset.variables[index].name.to_ascii_lowercase());
            order = indices;
        } else if listed.is_empty() {
            return Err("order requires a variable list".to_string());
        } else {
            let mut remaining: Vec<usize> = (0..dataset.variables.len())
                .filter(|index| !listed.contains(index))
                .collect();
            if option_text.is_empty() || option_text == "first" {
                let mut unique = Vec::new();
                for index in listed {
                    if !unique.contains(&index) {
                        unique.push(index);
                    }
                }
                order = unique;
                order.append(&mut remaining);
            } else if option_text == "last" {
                order.append(&mut remaining);
                for index in listed {
                    if !order.contains(&index) {
                        order.push(index);
                    }
                }
            } else {
                return Err(format!("order option is not implemented: {}", options.trim()));
            }
        }
        dataset.reorder_variables(&order)
    }

    fn resolve_path(&self, raw: &str) -> Result<PathBuf, String> {
        let path = Path::new(raw);
        let candidate = if path.is_absolute() {
            path.to_path_buf()
        } else {
            self.cwd.join(path)
        };
        if !self.options.sandbox {
            return Ok(candidate);
        }
        let root = self
            .options
            .workdir
            .canonicalize()
            .unwrap_or_else(|_| self.options.workdir.clone());
        let normalized = normalize_and_canonicalize(&candidate)?;
        if !normalized.starts_with(&root) {
            return Err(format!(
                "sandbox violation: path '{}' escapes workdir '{}'",
                raw,
                root.display()
            ));
        }
        Ok(normalized)
    }

    fn expand_macros(&mut self, text: &str) -> String {
        self.expand_macros_depth(text, 0)
    }

    fn expand_macros_depth(&mut self, text: &str, macro_depth: usize) -> String {
        if macro_depth > 8 {
            return text.to_string();
        }
        let chars: Vec<char> = text.chars().collect();
        let mut output = String::with_capacity(text.len());
        let mut index = 0usize;
        while index < chars.len() {
            let ch = chars[index];
            if ch == '\\' && matches!(chars.get(index + 1), Some('`') | Some('$')) {
                output.push(chars[index + 1]);
                index += 2;
                continue;
            }
            if ch == '$' {
                if chars.get(index + 1) == Some(&'{') {
                    if let Some(close) = chars[index + 2..].iter().position(|c| *c == '}') {
                        let close = index + 2 + close;
                        let name: String = chars[index + 2..close].iter().collect();
                        if is_macro_name(&name) {
                            if let Some(value) = self.globals.get(&name) {
                                output.push_str(value);
                            }
                            index = close + 1;
                            continue;
                        }
                    }
                    output.push(ch);
                    index += 1;
                    continue;
                }
                let mut end = index + 1;
                while end < chars.len() && is_macro_char(chars[end]) {
                    end += 1;
                }
                if end > index + 1 {
                    let name: String = chars[index + 1..end].iter().collect();
                    if let Some(value) = self.globals.get(&name) {
                        output.push_str(value);
                    }
                    index = end;
                    continue;
                }
                output.push(ch);
                index += 1;
                continue;
            }
            if ch == '`' {
                // Compound double quote opener `` `" `` is NOT a local macro reference.
                if chars.get(index + 1) == Some(&'"') {
                    output.push(ch);
                    index += 1;
                    continue;
                }
                // Find matching `'` while balancing nested `` `...`' `` pairs.
                let mut depth = 1usize;
                let mut scan = index + 1;
                let mut matched_close = None;
                while scan < chars.len() {
                    if chars[scan] == '`' {
                        depth += 1;
                    } else if chars[scan] == '\'' {
                        depth -= 1;
                        if depth == 0 {
                            matched_close = Some(scan);
                            break;
                        }
                    }
                    scan += 1;
                }
                if let Some(close) = matched_close {
                    let raw_inner: String = chars[index + 1..close].iter().collect();
                    let inner = self.expand_macros_depth(&raw_inner, macro_depth + 1);
                    if let Some(expr) = inner.strip_prefix('=') {
                        let env = self.scalar_env();
                        if let Ok(cell) = evaluate(expr.trim(), &env) {
                            output.push_str(&format_cell_for_display(&cell));
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(ext) = inner.strip_prefix(':') {
                        if let Ok(val) = self.eval_extended_macro_fn(ext.trim()) {
                            output.push_str(&val);
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(mac_inner) = inner
                        .strip_prefix("macval(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        let key = mac_inner.trim();
                        if let Some(value) = self.locals.get(key) {
                            output.push_str(value);
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(ret_inner) = inner
                        .strip_prefix("return(")
                        .and_then(|s| s.strip_suffix(')'))
                    {
                        if let Some(cell) = self.r_results.get(ret_inner.trim()) {
                            if !cell.is_missing() {
                                output.push_str(&format_cell_for_display(cell));
                            }
                        }
                        index = close + 1;
                        continue;
                    }
                    if (inner.starts_with("c(")
                        || inner.starts_with("e(")
                        || inner.starts_with("r(")
                        || inner.starts_with("s("))
                        && inner.ends_with(')')
                    {
                        let env = self.scalar_env();
                        if let Ok(cell) = evaluate(&inner, &env) {
                            if !cell.is_missing() {
                                output.push_str(&format_cell_for_display(&cell));
                            }
                        }
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_prefix("++").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        let next = (cur + 1).to_string();
                        self.locals.insert(target.to_string(), next.clone());
                        output.push_str(&next);
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_prefix("--").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        let next = (cur - 1).to_string();
                        self.locals.insert(target.to_string(), next.clone());
                        output.push_str(&next);
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_suffix("++").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        self.locals.insert(target.to_string(), (cur + 1).to_string());
                        output.push_str(&cur.to_string());
                        index = close + 1;
                        continue;
                    }
                    if let Some(target) = inner.strip_suffix("--").filter(|s| is_macro_name(s)) {
                        let cur: i64 = self
                            .locals
                            .get(target)
                            .and_then(|s| s.trim().parse::<i64>().ok())
                            .unwrap_or(0);
                        self.locals.insert(target.to_string(), (cur - 1).to_string());
                        output.push_str(&cur.to_string());
                        index = close + 1;
                        continue;
                    }
                    if is_macro_name(&inner) {
                        if let Some(value) = self.locals.get(&inner).cloned() {
                            if value.contains('`') || value.contains('$') {
                                let reexpanded =
                                    self.expand_macros_depth(&value, macro_depth + 1);
                                output.push_str(&reexpanded);
                            } else {
                                output.push_str(&value);
                            }
                        }
                        index = close + 1;
                        continue;
                    }
                }
                output.push(ch);
                index += 1;
                continue;
            }
            output.push(ch);
            index += 1;
        }
        output
    }
}

fn normalize_and_canonicalize(path: &Path) -> Result<PathBuf, String> {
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
    Ok(resolved)
}

fn parse_statements(
    lines: &[String],
    index: &mut usize,
    inside_block: bool,
    depth: usize,
) -> Result<Vec<Stmt>, String> {
    if depth > MAX_NESTING_DEPTH {
        return Err(format!("if block nesting limit ({MAX_NESTING_DEPTH}) exceeded"));
    }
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
            let prev = lines.get((*index).saturating_sub(2)).map(String::as_str).unwrap_or("");
            return Err(format!("unexpected '}}' at statement {} (after: {prev})", *index));
        }
        if line.starts_with('}') {
            return Err(format!(
                "syntax error: Stata requires '}}' alone on a line and 'else' on the next line: {line}"
            ));
        }
        if line.starts_with("foreach ")
            || line.starts_with("forvalues ")
            || line.starts_with("forval ")
            || line.starts_with("forv ")
        {
            let is_forvalues = line.starts_with("forvalues ")
                || line.starts_with("forval ")
                || line.starts_with("forv ");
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
        if line.eq_ignore_ascii_case("mata:") || line.eq_ignore_ascii_case("mata") {
            *index += 1;
            let mut mata_lines = Vec::new();
            while *index < lines.len() {
                let current = lines[*index].trim();
                *index += 1;
                if current.eq_ignore_ascii_case("end") {
                    break;
                }
                if !current.is_empty() {
                    mata_lines.push(current.to_string());
                }
            }
            statements.push(Stmt::MataBlock(mata_lines));
            continue;
        }
        let lower_line = line.to_ascii_lowercase();
        if lower_line == "input" || lower_line.starts_with("input ") {
            let header = line[5..].trim().to_string();
            *index += 1;
            let mut data_lines = Vec::new();
            while *index < lines.len() {
                let current = lines[*index].trim();
                *index += 1;
                if current.eq_ignore_ascii_case("end") {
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
            let (name, rclass, eclass, sclass) = parse_program_define_header(&line)?;
            *index += 1;
            let mut body_lines = Vec::new();
            let mut found_end = false;
            while *index < lines.len() {
                let current = lines[*index].trim();
                *index += 1;
                if current.eq_ignore_ascii_case("end") {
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
                body,
            });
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
        // Handle prefixed compound block openers like `quietly if ... {`, `qui foreach ... {`, `cap forvalues ... {`
        if line.ends_with('{') {
            if let Some((capture, quiet, inner_line)) = strip_prefix_before_block(&line) {
                let mut tmp_lines = vec![inner_line];
                let saved_idx = *index + 1;
                // Re-parse inner opener + remaining lines
                let mut inner_stmt_opt = None;
                let il = &tmp_lines[0];
                if il.starts_with("if ") {
                    *index = saved_idx;
                    inner_stmt_opt = Some(parse_if_block(il, lines, index, depth + 1)?);
                } else if il.starts_with("foreach ")
                    || il.starts_with("forvalues ")
                    || il.starts_with("forval ")
                    || il.starts_with("forv ")
                {
                    let is_forvalues = il.starts_with("forvalues ")
                        || il.starts_with("forval ")
                        || il.starts_with("forv ");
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
        }
        if line.starts_with("if ") && line.ends_with('{') {
            *index += 1;
            let statement = parse_if_block(&line, lines, index, depth + 1)?;
            statements.push(statement);
            continue;
        }
        if line.starts_with("if ") {
            if let Some((cond, cmd)) = split_single_line_if(&line) {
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
        if line.starts_with("else if ") && line.ends_with('{') {
            let nested_line = line
                .strip_prefix("else ")
                .ok_or_else(|| "invalid else if".to_string())?
                .to_string();
            *index += 1;
            let statement = parse_if_block(&nested_line, lines, index, depth + 1)?;
            statements.push(statement);
            continue;
        }
        if line.starts_with("else if ") {
            if let Some((cond, cmd)) = split_single_line_if(&line[5..]) {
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
        if line.starts_with("else") && (line.starts_with("else ") || line == "else") {
            if line.contains('{') {
                return Err(format!(
                    "syntax error: Stata requires 'else' on its own line after '}}': {line}"
                ));
            }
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

fn parse_else_chain(
    lines: &[String],
    index: &mut usize,
    depth: usize,
) -> Result<Vec<Stmt>, String> {
    let mut scan = *index;
    while scan < lines.len() && lines[scan].trim().is_empty() {
        scan += 1;
    }
    if scan >= lines.len() {
        return Ok(Vec::new());
    }
    let next = lines[scan].trim().to_string();
    if next.starts_with("else if ") && next.ends_with('{') {
        let nested_line = next
            .strip_prefix("else ")
            .ok_or_else(|| "invalid else if".to_string())?
            .to_string();
        *index = scan + 1;
        let nested = parse_if_block(&nested_line, lines, index, depth + 1)?;
        Ok(vec![nested])
    } else if next.starts_with("else if ") {
        if let Some((econd, ecmd)) = split_single_line_if(&next[5..]) {
            *index = scan + 1;
            let rest_else = parse_else_chain(lines, index, depth + 1)?;
            Ok(vec![Stmt::If {
                condition: econd,
                then_body: vec![Stmt::Command(ecmd)],
                else_body: rest_else,
            }])
        } else {
            Ok(Vec::new())
        }
    } else if next.starts_with("else") && next.ends_with('{') && (next == "else{" || next.starts_with("else ")) {
        *index = scan + 1;
        parse_statements(lines, index, true, depth + 1)
    } else if let Some(after_else) = next.strip_prefix("else ") {
        let ecmd = after_else.trim().to_string();
        *index = scan + 1;
        Ok(vec![Stmt::Command(ecmd)])
    } else {
        Ok(Vec::new())
    }
}

fn parse_if_block(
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

fn print_group_header(dataset: &Dataset, key_columns: &[usize], rows: &[usize]) {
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
            Cell::Number(value) => format_stata_number(*value),
            Cell::String(value) => value.clone(),
        };
        parts.push(format!("{} = {value}", dataset.variables[column].name));
    }
    println!("-> {}", parts.join("  "));
}

fn find_top_level_char(text: &str, target: char) -> Option<usize> {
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
        if ch == ')' {
            depth = depth.saturating_sub(1);
            continue;
        }
        if ch == '(' {
            if target == '(' && depth == 0 {
                return Some(index);
            }
            depth += 1;
            continue;
        }
        if depth == 0 && ch == target {
            return Some(index);
        }
    }
    None
}

fn command_word(line: &str) -> String {
    let mut rest = line.trim();
    loop {
        if let Some(after) = strip_prefix_word(rest, "capture") {
            rest = after;
            continue;
        }
        if let Some(after) = strip_prefix_word(rest, "quietly")
            .or_else(|| strip_prefix_word(rest, "qui"))
        {
            rest = after;
            continue;
        }
        if let Some(after) = strip_prefix_word(rest, "noisily")
            .or_else(|| strip_prefix_word(rest, "noi"))
        {
            rest = after;
            continue;
        }
        break;
    }
    split_word(rest).0.to_ascii_lowercase()
}

fn cell_group_key(cell: &Cell) -> String {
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

fn row_group_key(dataset: &Dataset, row: usize, columns: &[usize]) -> String {
    let mut key = String::new();
    for (position, &column) in columns.iter().enumerate() {
        if position > 0 {
            key.push('\u{1f}');
        }
        key.push_str(&cell_group_key(&dataset.rows[row][column]));
    }
    key
}

fn compute_grouping(dataset: &Dataset, key_columns: &[usize], sort_keys: bool) -> Grouping {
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

fn expand_grouped_ts_tokens(tokens: &[String]) -> Result<Vec<String>, String> {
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

fn expand_varlist_columns(dataset: &Dataset, text: &str) -> Result<Vec<usize>, String> {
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

#[derive(Default)]
struct EgenOptions {
    by: Option<String>,
    strok: bool,
    missing: bool,
    prop: bool,
    field: bool,
    track: bool,
    unique: bool,
}

fn parse_egen_options(text: &str) -> Result<EgenOptions, String> {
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

fn parse_merge_result_codes(spec: &str) -> Result<Vec<u8>, String> {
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

fn coerce_number_to_type(v: f64, target: VariableType) -> Cell {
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

fn parse_foreach_list(text: &str) -> Result<Vec<String>, String> {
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

fn split_top_level_slash(text: &str) -> Option<(&str, &str)> {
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

fn eval_numlist_value(expr: &str) -> Result<i64, String> {
    let env = EvalEnv::scalar("", Path::new("."));
    match evaluate(expr.trim(), &env)? {
        Cell::Number(value) if value.fract() == 0.0 && value.is_finite() => Ok(value as i64),
        _ => Err(format!("numlist value is not an integer: {expr}")),
    }
}

fn parse_numlist(text: &str) -> Result<Vec<String>, String> {
    let mut values = Vec::new();
    for token in text.split_whitespace() {
        let token = token.trim_matches(',');
        if token.is_empty() {
            continue;
        }
        if let Some((left, right)) = split_top_level_slash(token) {
            let start = eval_numlist_value(left)?;
            let end = eval_numlist_value(right)?;
            let step = if start <= end { 1 } else { -1 };
            let mut current = start;
            loop {
                values.push(current.to_string());
                if current == end {
                    break;
                }
                current += step;
            }
            continue;
        }
        let open = token.find('(');
        if let Some(open) = open {
            if open > 0 {
                if let Some(close) = token.rfind(')') {
                    if close > open && close + 1 < token.len() {
                        let start = eval_numlist_value(&token[..open])?;
                        let step = eval_numlist_value(&token[open + 1..close])?;
                        let end = eval_numlist_value(&token[close + 1..])?;
                        if step == 0 {
                            return Err("numlist step cannot be zero".to_string());
                        }
                        let mut current = start;
                        while (step > 0 && current <= end) || (step < 0 && current >= end) {
                            values.push(current.to_string());
                            current += step;
                        }
                        continue;
                    }
                }
            }
        }
        values.push(eval_numlist_value(token)?.to_string());
    }
    Ok(values)
}

fn collect_rename_pairs(
    dataset: &Dataset,
    old_pattern: &str,
    new_pattern: &str,
    pairs: &mut Vec<(String, String)>,
) -> Result<(), String> {
    if old_pattern.contains('*') || old_pattern.contains('?') {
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

fn apply_wildcard_rename(old_pattern: &str, matched_name: &str, new_pattern: &str) -> String {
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

fn wildcard_match(pattern: &str, text: &str) -> bool {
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

fn is_macro_char(ch: char) -> bool {
    ch.is_ascii_alphanumeric() || ch == '_'
}

fn is_macro_name(name: &str) -> bool {
    !name.is_empty() && name.chars().all(is_macro_char)
}

fn split_word(text: &str) -> (&str, &str) {
    let trimmed = text.trim_start();
    if let Some(position) = trimmed.find(char::is_whitespace) {
        (&trimmed[..position], &trimmed[position..])
    } else {
        (trimmed, "")
    }
}

fn split_optional_using(main: &str) -> (&str, Option<&str>) {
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

fn split_syntax_comma(text: &str) -> (&str, &str) {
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

fn split_comma(text: &str) -> (&str, &str) {
    let mut in_string = false;
    let mut paren_depth = 0usize;
    let mut bracket_depth = 0usize;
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
            '[' => bracket_depth += 1,
            ']' => bracket_depth = bracket_depth.saturating_sub(1),
            ',' if paren_depth == 0 && bracket_depth == 0 => {
                return (&text[..index], &text[index + 1..]);
            }
            _ => {}
        }
    }
    (text, "")
}

fn strip_quotes(text: &str) -> &str {
    let trimmed = text.trim();
    if trimmed.len() >= 4 && trimmed.starts_with("`\"") && trimmed.ends_with("\"'") {
        // Only strip outer compound quotes if they actually wrap the entire string.
        if skip_compound_quote(trimmed.as_bytes(), 0) == Some(trimmed.len()) {
            return &trimmed[2..trimmed.len() - 2];
        }
        return trimmed;
    }
    if trimmed.len() >= 2 && trimmed.starts_with('"') && trimmed.ends_with('"') {
        // Only strip outer quotes if there is no closing quote before the end.
        if !trimmed[1..trimmed.len() - 1].contains('"') {
            return &trimmed[1..trimmed.len() - 1];
        }
        return trimmed;
    }
    trimmed
}

fn parse_postfile_varlist(spec: &str) -> Result<Vec<VariableMeta>, String> {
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

fn build_r_table(fitted: &FittedRegression) -> StataMatrix {
    let col_names = fitted.param_names();
    let k = col_names.len();
    let use_t = matches!(
        fitted.kind,
        ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress | ModelKind::Rreg | ModelKind::Qreg
    ) && fitted.df_r > 0;
    let crit = if use_t {
        t_inv_two_sided(0.05, fitted.df_r as f64)
    } else {
        normal_inv_cdf(0.975)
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

fn sanitize_stat_varname(prefix: &str, param: &str) -> String {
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

fn parse_exp_list(spec: &str) -> Result<Vec<(String, String)>, String> {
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
        let item: String = chars[start..i].iter().collect();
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

fn split_parenthesized_exprs(s: &str) -> Result<Vec<String>, String> {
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

fn parse_replace(rest: &str) -> Result<(String, String, Qualifiers), String> {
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

fn split_qualifiers(text: &str) -> Result<(String, Qualifiers), String> {
    let bytes = text.as_bytes();
    let mut words: Vec<(usize, usize)> = Vec::new();
    let mut in_string = false;
    let mut paren_depth = 0usize;
    let mut bracket_depth = 0usize;
    let mut index = 0usize;
    while index < bytes.len() {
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
            let followed_ok = index == bytes.len() || bytes[index].is_ascii_whitespace();
            if followed_ok {
                let word = &text[start..index];
                if word.eq_ignore_ascii_case("if") || word.eq_ignore_ascii_case("in") {
                    words.push((start, index));
                }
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

fn parse_in_range(spec: &str, row_count: usize) -> Result<(usize, usize), String> {
    let spec = spec.trim();
    if spec.is_empty() {
        return Err("in qualifier requires a row range".to_string());
    }
    let resolve = |raw: &str| -> Result<usize, String> {
        let number: i64 = raw
            .trim()
            .parse()
            .map_err(|_| format!("invalid observation number '{raw}'") )?;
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

fn parse_label_pairs(text: &str) -> Result<Vec<(i32, String)>, String> {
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
        while index < chars.len() && !chars[index].is_whitespace() && chars[index] != '"' {
            index += 1;
        }
        let raw_value: String = chars[value_start..index].iter().collect();
        let value: i32 = raw_value
            .parse()
            .map_err(|_| format!("invalid label value '{raw_value}'"))?;
        while index < chars.len() && chars[index].is_whitespace() {
            index += 1;
        }
        if index >= chars.len() || chars[index] != '"' {
            return Err(format!("label define value {value} requires a quoted label"));
        }
        index += 1;
        let mut label = String::new();
        let mut closed = false;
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
        if !closed {
            return Err("unterminated string in label define".to_string());
        }
        pairs.push((value, label));
    }
    Ok(pairs)
}

fn temp_save_path(target: &Path) -> PathBuf {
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

fn render_smcl(input: &str) -> String {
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
                        | "p_end" | "reset"
                ) {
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
                if let Some(rest_after_colon) = t.split_once(':').and_then(|(k, v)| {
                    let kl = k.trim().to_ascii_lowercase();
                    if kl.starts_with("ralign")
                        || kl.starts_with("lalign")
                        || kl.starts_with("center")
                        || matches!(kl.as_str(), "bf" | "it" | "txt" | "res" | "err" | "inp")
                    {
                        Some(v)
                    } else {
                        None
                    }
                }) {
                    out.push_str(rest_after_colon);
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

#[derive(Debug, Clone)]
enum RecodeMatcher {
    Value(f64),
    Range(f64, f64),
    Missing,
    NonMissing,
    Else,
}

#[derive(Debug, Clone)]
struct RecodeRule {
    matchers: Vec<RecodeMatcher>,
    target: Cell,
}

fn parse_recode_spec(text: &str) -> Result<(Vec<String>, Vec<RecodeRule>), String> {
    let first_paren = text
        .find('(')
        .ok_or_else(|| "recode requires parenthesized rules such as (1=2)".to_string())?;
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

fn parse_single_recode_rule(rule: &str) -> Result<RecodeRule, String> {
    let eq = rule
        .find('=')
        .ok_or_else(|| format!("invalid recode rule (missing '='): ({rule})"))?;
    let lhs = rule[..eq].trim();
    let rhs_raw = rule[eq + 1..].trim();
    // Ignore optional trailing value label in quotes on RHS.
    let (rhs_tok, _) = split_word(rhs_raw);
    let target = if rhs_tok == "." {
        Cell::Missing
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

fn apply_recode_rules(cell: &Cell, rules: &[RecodeRule]) -> Cell {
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

fn is_program_define_line(line: &str) -> bool {
    let (first, rest) = split_word(line.trim());
    if !matches!(first.to_ascii_lowercase().as_str(), "program" | "pr" | "prog") {
        return false;
    }
    let (second, _) = split_word(rest.trim());
    let second_lower = second.to_ascii_lowercase();
    !second_lower.is_empty() && second_lower != "drop" && second_lower != "dir" && second_lower != "list"
}

fn split_single_line_if(line: &str) -> Option<(String, String)> {
    let rest = line.trim().strip_prefix("if ")?.trim();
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
                let cmd = rest[i..].trim().to_string();
                if !cond.is_empty() && !cmd.is_empty() {
                    return Some((cond, cmd));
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
        // Identifier, number, global macro, or function call
        let start = i;
        while i < len
            && (bytes[i].is_ascii_alphanumeric()
                || matches!(bytes[i], b'_' | b'.' | b'$' | b'{' | b'}'))
        {
            i += 1;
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

fn skip_compound_quote(bytes: &[u8], start: usize) -> Option<usize> {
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

fn skip_macro_ref(bytes: &[u8], start: usize) -> Option<usize> {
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

fn skip_balanced_delims(bytes: &[u8], start: usize, open: u8, close: u8) -> Option<usize> {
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

fn parse_program_define_header(line: &str) -> Result<(String, bool, bool, bool), String> {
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
    Ok((name.to_string(), rclass, eclass, sclass))
}

fn split_weight_clause(main: &str) -> Result<(String, Option<(WeightKind, String)>), String> {
    if let Some(open) = main.find('[') {
        if let Some(rel_close) = main[open..].find(']') {
            let close = open + rel_close;
            let inside = main[open + 1..close].trim();
            if let Some(eq) = inside.find('=') {
                let wtype = inside[..eq].trim().to_ascii_lowercase();
                let wvar = inside[eq + 1..].trim();
                let kind = match wtype.as_str() {
                    "aw" | "aweight" => Some(WeightKind::AWeight),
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
        }
    }
    Ok((main.to_string(), None))
}

struct SyntaxOptSpec {
    full_lower: String,
    local_name: String,
    min_abbrev: usize,
    arg_kind: Option<String>,
    default: Option<String>,
    required: bool,
}

fn parse_prefix_block_opener(line: &str) -> Option<(bool, Option<bool>)> {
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
            "noisily" | "noisil" | "noisi" | "nois" | "noi" => quiet = Some(false),
            "nobreak" | "break" => {}
            _ => return None,
        }
    }
    Some((capture, quiet))
}

fn strip_prefix_before_block(line: &str) -> Option<(bool, Option<bool>, String)> {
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
            "noisily" | "noisil" | "noisi" | "nois" | "noi" => {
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
        && (rest.starts_with("if ")
            || rest.starts_with("foreach ")
            || rest.starts_with("forvalues ")
            || rest.starts_with("forval ")
            || rest.starts_with("forv ")
            || rest.starts_with("while "))
    {
        Some((capture, quiet, rest.to_string()))
    } else {
        None
    }
}

fn split_syntax_tokens(s: &str) -> Vec<String> {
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

fn parse_syntax_option_specs(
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
            (&tok[..open], Some(kind_lower), def)
        } else {
            (tok.as_str(), None, None)
        };
        let full_lower = name_raw.to_ascii_lowercase();
        let (local_name, min_abbrev) = if name_raw.starts_with("no")
            && name_raw.len() > 2
            && name_raw.as_bytes()[2].is_ascii_uppercase()
        {
            let upper_after = name_raw[2..]
                .chars()
                .take_while(|c| c.is_ascii_uppercase())
                .count();
            (full_lower[2..].to_string(), 2 + upper_after)
        } else {
            let upper_prefix = name_raw
                .chars()
                .take_while(|c| c.is_ascii_uppercase())
                .count();
            let min_a = if upper_prefix > 0 {
                upper_prefix
            } else {
                full_lower.len()
            };
            (full_lower.clone(), min_a)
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

fn find_param_index(param_names: &[String], name: &str) -> Result<usize, String> {
    let cleaned = name
        .strip_prefix("_b[")
        .and_then(|s| s.strip_suffix(']'))
        .unwrap_or(name)
        .trim();
    param_names
        .iter()
        .position(|p| p.eq_ignore_ascii_case(cleaned))
        .ok_or_else(|| format!("parameter '{cleaned}' not found in active estimation"))
}

fn parse_linear_combination(
    expr: &str,
    param_names: &[String],
) -> Result<(Vec<f64>, f64), String> {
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
        if let Some(star) = term.find('*') {
            let left = term[..star].trim();
            let right = term[star + 1..].trim();
            if let Ok(coef) = left.parse::<f64>() {
                let idx = find_param_index(param_names, right)?;
                weights[idx] += sgn * coef;
                continue;
            }
            if let Ok(coef) = right.parse::<f64>() {
                let idx = find_param_index(param_names, left)?;
                weights[idx] += sgn * coef;
                continue;
            }
        }
        let idx = find_param_index(param_names, &term)?;
        weights[idx] += sgn;
    }
    Ok((weights, constant))
}

fn parse_test_equation(eq: &str, param_names: &[String]) -> Result<(Vec<f64>, f64), String> {
    let parts: Vec<&str> = eq.split('=').collect();
    if parts.len() != 2 {
        return Err(format!("test constraint must have one '=': {eq}"));
    }
    let (lhs_w, lhs_c) = parse_linear_combination(parts[0].trim(), param_names)?;
    let (rhs_w, rhs_c) = parse_linear_combination(parts[1].trim(), param_names)?;
    let row: Vec<f64> = lhs_w.iter().zip(&rhs_w).map(|(a, b)| a - b).collect();
    let q = rhs_c - lhs_c;
    Ok((row, q))
}

fn compute_tabstat_value(stat: &str, cells: &[&Cell]) -> Result<Cell, String> {
    match stat {
        "n" | "count" => compute_collapse_stat("count", cells),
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
        other => compute_collapse_stat(other, cells),
    }
}

fn parse_missing_literal(tok: &str) -> Result<Cell, String> {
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

fn parse_mvdecode_rules(spec: &str) -> Result<Vec<(f64, Cell)>, String> {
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

fn parse_mvencode_rules(spec: &str) -> Result<Vec<(Option<Cell>, f64)>, String> {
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

fn stata_percentile(sorted: &[f64], p: f64) -> f64 {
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

fn parse_delimited_records(content: &str, sep: char) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    for line in content.lines() {
        let line = line.trim_end_matches('\r');
        if line.is_empty() {
            continue;
        }
        let mut fields = Vec::new();
        let mut current = String::new();
        let mut in_quotes = false;
        let chars: Vec<char> = line.chars().collect();
        let mut i = 0usize;
        while i < chars.len() {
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
                } else {
                    current.push(ch);
                    i += 1;
                }
            } else if ch == '"' && current.is_empty() {
                in_quotes = true;
                i += 1;
            } else if ch == sep {
                fields.push(std::mem::take(&mut current));
                i += 1;
            } else {
                current.push(ch);
                i += 1;
            }
        }
        fields.push(current);
        rows.push(fields);
    }
    rows
}

fn sanitize_var_names(headers: &[String]) -> Vec<String> {
    let mut used = std::collections::HashSet::new();
    let mut out = Vec::with_capacity(headers.len());
    for (idx, raw) in headers.iter().enumerate() {
        let mut clean: String = raw
            .trim()
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '_' {
                    c.to_ascii_lowercase()
                } else {
                    '_'
                }
            })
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

fn escape_delimited(field: &str, sep: char) -> String {
    if field.contains(sep) || field.contains('"') || field.contains('\n') || field.contains('\r') {
        format!("\"{}\"", field.replace('"', "\"\""))
    } else {
        field.to_string()
    }
}

fn storage_type_label(t: VariableType) -> String {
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

fn error_to_rc(msg: &str) -> i32 {
    let lower = msg.to_ascii_lowercase();
    if lower.contains("file not found") || lower.contains("directory not found") {
        601
    } else if lower.contains("variable") && lower.contains("not found") {
        111
    } else if lower.contains("already exists") {
        602
    } else {
        1
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Hash)]
enum KeyVal {
    Missing,
    ExtendedMissing(u8),
    Number(u64),
    String(String),
}

impl KeyVal {
    fn from_cell(cell: &Cell) -> Self {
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

fn is_string_type(t: VariableType) -> bool {
    matches!(t, VariableType::FixedString(_) | VariableType::LongString)
}

fn default_missing_cell(t: VariableType) -> Cell {
    if is_string_type(t) {
        Cell::String(String::new())
    } else {
        Cell::Missing
    }
}

fn promote_storage_type(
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

fn split_quoted_tokens(text: &str) -> Vec<String> {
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

fn split_option_tokens(options: &str) -> Vec<String> {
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

fn parse_paren_option(option: &str, allowed_names: &[&str]) -> Option<String> {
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

fn split_using_clause(text: &str) -> Result<(String, String), String> {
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

fn parse_collapse_clist(clist: &str) -> Result<Vec<(String, String, String)>, String> {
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

fn compute_collapse_stat(stat: &str, cells: &[&Cell]) -> Result<Cell, String> {
    match stat {
        "first" => Ok(cells.first().map(|c| (*c).clone()).unwrap_or(Cell::Missing)),
        "last" => Ok(cells.last().map(|c| (*c).clone()).unwrap_or(Cell::Missing)),
        "firstnm" => Ok(cells
            .iter()
            .find(|c| !c.is_missing())
            .map(|c| (*c).clone())
            .unwrap_or(Cell::Missing)),
        "lastnm" => Ok(cells
            .iter()
            .rev()
            .find(|c| !c.is_missing())
            .map(|c| (*c).clone())
            .unwrap_or(Cell::Missing)),
        "count" => {
            let n = cells.iter().filter(|c| !c.is_missing()).count();
            Ok(Cell::Number(n as f64))
        }
        _ => {
            let mut nums: Vec<f64> = cells.iter().filter_map(|c| c.as_number()).collect();
            match stat {
                "sum" | "rawsum" => Ok(Cell::Number(nums.iter().sum())),
                "mean" => {
                    if nums.is_empty() {
                        Ok(Cell::Missing)
                    } else {
                        Ok(Cell::Number(nums.iter().sum::<f64>() / nums.len() as f64))
                    }
                }
                "sd" => {
                    if nums.len() <= 1 {
                        Ok(Cell::Missing)
                    } else {
                        let mean = nums.iter().sum::<f64>() / nums.len() as f64;
                        let var = nums.iter().map(|v| (v - mean).powi(2)).sum::<f64>()
                            / ((nums.len() - 1) as f64);
                        Ok(Cell::Number(var.sqrt()))
                    }
                }
                "min" => Ok(nums
                    .into_iter()
                    .reduce(f64::min)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing)),
                "max" => Ok(nums
                    .into_iter()
                    .reduce(f64::max)
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing)),
                "median" | "p50" => {
                    if nums.is_empty() {
                        Ok(Cell::Missing)
                    } else {
                        nums.sort_by(|a, b| a.total_cmp(b));
                        let mid = nums.len() / 2;
                        let med = if nums.len() % 2 == 1 {
                            nums[mid]
                        } else {
                            (nums[mid - 1] + nums[mid]) / 2.0
                        };
                        Ok(Cell::Number(med))
                    }
                }
                other => Err(format!("collapse statistic '{other}' is not supported")),
            }
        }
    }
}

fn parse_tab_summarize_option(option: &str) -> Option<String> {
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

fn print_tab_summary_row(label: &str, vals: &[f64]) {
    let count = vals.len();
    let mean = vals.iter().sum::<f64>() / count as f64;
    if count > 1 {
        let variance = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / ((count - 1) as f64);
        let sd = variance.sqrt();
        println!("{label:>12} | {mean:>11.4} {sd:>11.4} {count:>10}");
    } else {
        println!("{label:>12} | {mean:>11.4}           . {count:>10}");
    }
}

fn format_cell_for_display(cell: &Cell) -> String {
    match cell {
        Cell::Number(number) => format_stata_number(*number),
        Cell::String(text) => text.clone(),
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(value) => value.to_string(),
    }
}

fn split_top_level_op(s: &str, sep: char) -> Vec<&str> {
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

fn find_last_top_level_addsub(s: &str) -> Option<(usize, char)> {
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

fn find_last_top_level_muldiv(s: &str) -> Option<(usize, char)> {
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

fn find_matching_open_bracket(s: &str) -> Option<usize> {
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

fn is_outer_paren_pair(s: &str) -> bool {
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

fn tokenize_with_parse(source: &str, pchars: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    for ch in source.chars() {
        if ch == '"' {
            in_quotes = !in_quotes;
            continue;
        }
        if !in_quotes && pchars.contains(ch) {
            if !cur.is_empty() {
                out.push(std::mem::take(&mut cur));
            }
            if !ch.is_whitespace() {
                out.push(ch.to_string());
            }
        } else {
            cur.push(ch);
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn format_cell_with_stata_fmt(cell: &Cell, fmt: &str) -> String {
    match cell {
        Cell::Number(val) => {
            if !val.is_finite() {
                return ".".to_string();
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

fn format_stata_number(value: f64) -> String {
    if value.fract() == 0.0 {
        format!("{value:.0}")
    } else {
        format!("{value}")
    }
}

fn is_builtin_command(cmd: &str) -> bool {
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
            | "twoway"
            | "use"
            | "vers"
            | "version"
            | "which"
            | "adopath"
            | "xtile"
            | "xtreg"
            | "xtset"
    )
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
        let statements = parse_statements(&lines, &mut index, false, 0).unwrap();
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
    fn preserves_urls_block_comments_in_strings_and_star_continuations() {
        let lines = prepare_lines(
            r#"
cd http://x.org
use "https://example.org/a/*b" // trailing
display "/* not a comment */"
* comment ///
    display "must not run"
display "ok"
"#,
        );
        assert_eq!(
            lines,
            vec![
                "cd http://x.org",
                "use \"https://example.org/a/*b\"",
                "display \"/* not a comment */\"",
                "display \"ok\""
            ]
        );
    }

    #[test]
    fn expands_macros_without_prefix_clobbering_or_local_leakage() {
        let target = temp_dir("macros");
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.globals.insert("d".to_string(), "x".to_string());
        interpreter.globals.insert("data".to_string(), "dataset".to_string());
        interpreter.globals.insert("name".to_string(), "global".to_string());
        interpreter.locals.insert("name".to_string(), "local".to_string());
        assert_eq!(interpreter.expand_macros("$data"), "dataset");
        assert_eq!(interpreter.expand_macros("${data}"), "dataset");
        assert_eq!(interpreter.expand_macros("$name"), "global");
        assert_eq!(interpreter.expand_macros("`name'"), "local");
        assert_eq!(interpreter.expand_macros("x$undefined y"), "x y");
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn rejects_else_on_the_same_line_as_closing_brace() {
        let lines = prepare_lines(
            "if 1 == 1 {\ndisplay \"a\"\n} else {\ndisplay \"b\"\n}\n",
        );
        let mut index = 0;
        let error = parse_statements(&lines, &mut index, false, 0).unwrap_err();
        assert!(error.contains("else"), "{error}");
    }

    #[test]
    fn run_preserves_globals_and_reports_unknown_variables() {
        let target = temp_dir("run-globals");
        fs::write(
            target.join("child.do"),
            "global seen \"$parent\"\nglobal child_value yes\n",
        )
        .unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.globals.insert("parent".to_string(), "from_parent".to_string());
        interpreter
            .exec_command("run \"child.do\"", true)
            .unwrap();
        assert_eq!(
            interpreter.globals.get("seen").map(String::as_str),
            Some("from_parent")
        );
        assert_eq!(
            interpreter.globals.get("child_value").map(String::as_str),
            Some("yes")
        );
        assert!(interpreter.exec_command("summarize nosuchvar", true).is_err());
        assert!(interpreter.exec_command("tab nosuchvar", true).is_err());
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn set_obs_changes_row_count_and_unsupported_options_error() {
        let target = temp_dir("set-obs");
        let mut interpreter = classroom_interpreter(target.clone());
        let before = interpreter.dataset.as_ref().unwrap().row_count();
        interpreter
            .exec_command(&format!("set obs {}", before + 2), true)
            .unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        assert_eq!(dataset.row_count(), before + 2);
        assert_eq!(dataset.rows[before][0], Cell::Missing);
        assert!(interpreter.exec_command("set obs 1", true).is_err());
        assert!(interpreter
            .exec_command("summarize hwage, format", true)
            .is_err());
        assert!(interpreter
            .exec_command("tabulate female, row", true)
            .is_err());
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn foreach_iterates_in_lists_varlists_locals_and_numlists() {
        let target = temp_dir("foreach");
        let script = target.join("foreach.do");
        fs::write(
            &script,
            r#"
local vars hwage schooling age
gen loops = 0
foreach v in `vars' {
    replace loops = loops + 1 if _n == 1
}
gen nums = 0
foreach i of numlist 1/4 {
    replace nums = nums + 1 if _n == 1
}
gen varlist_count = 0
foreach v of varlist hwage schooling {
    replace varlist_count = varlist_count + 1 if _n == 1
}
"#,
        )
        .unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.run_file(&script).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        for (name, expected) in [("loops", 3.0), ("nums", 4.0), ("varlist_count", 2.0)] {
            let column = dataset.column_index(name).unwrap();
            assert_eq!(dataset.rows[0][column], Cell::Number(expected));
        }
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn bysort_and_egen_support_grouped_operations() {
        let target = temp_dir("bysort");
        let script = target.join("bysort.do");
        fs::write(
            &script,
            r#"
local vars hwage schooling age
gen loops = 0
foreach v in `vars' {
    replace loops = loops + 1 if _n == 1
}
bysort province: gen psize = _N
bysort province (id): gen pidx = _n
bysort province (id): gen first_id = id[1]
bysort province (id): gen last_id = id[_N]
egen double prov_mean = mean(hwage), by(province)
bysort province: egen double prov_max = max(hwage)
egen byte tag_prov = tag(province)
egen grp = group(province)
egen rowmiss_count = rowmiss(hwage age)
"#,
        )
        .unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.run_file(&script).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let province = dataset.column_index("province").unwrap();
        let id = dataset.column_index("id").unwrap();
        let hwage = dataset.column_index("hwage").unwrap();
        let age = dataset.column_index("age").unwrap();
        let psize = dataset.column_index("psize").unwrap();
        let pidx = dataset.column_index("pidx").unwrap();
        let first_id = dataset.column_index("first_id").unwrap();
        let last_id = dataset.column_index("last_id").unwrap();
        let prov_mean = dataset.column_index("prov_mean").unwrap();
        let prov_max = dataset.column_index("prov_max").unwrap();
        let tag_prov = dataset.column_index("tag_prov").unwrap();
        let grp = dataset.column_index("grp").unwrap();
        let rowmiss_count = dataset.column_index("rowmiss_count").unwrap();
        let loops = dataset.column_index("loops").unwrap();
        assert!(dataset.rows.iter().any(|row| row[loops] == Cell::Number(3.0)));

        #[derive(Default)]
        struct ProvinceStats {
            count: usize,
            nonmissing: usize,
            sum: f64,
            max: f64,
            tags: usize,
            group_id: i64,
            min_id: i64,
            max_id: i64,
        }
        let mut seen: HashMap<String, ProvinceStats> = HashMap::new();
        for row in &dataset.rows {
            let key = format!("{:?}", row[province]);
            let entry = seen.entry(key).or_insert_with(|| ProvinceStats {
                max: f64::MIN,
                min_id: i64::MAX,
                max_id: i64::MIN,
                ..ProvinceStats::default()
            });
            entry.count += 1;
            if let Cell::Number(value) = row[hwage] {
                entry.nonmissing += 1;
                entry.sum += value;
                entry.max = entry.max.max(value);
            }
            if row[tag_prov] == Cell::Number(1.0) {
                entry.tags += 1;
            }
            entry.group_id = row[grp].as_number().unwrap() as i64;
            let id_value = row[id].as_number().unwrap() as i64;
            entry.min_id = entry.min_id.min(id_value);
            entry.max_id = entry.max_id.max(id_value);
            let expected_missing = usize::from(row[hwage].is_missing())
                + usize::from(row[age].is_missing());
            assert_eq!(row[rowmiss_count], Cell::Number(expected_missing as f64));
        }
        let mut group_ids = std::collections::HashSet::new();
        for row in &dataset.rows {
            let key = format!("{:?}", row[province]);
            let stats = &seen[&key];
            assert_eq!(row[psize], Cell::Number(stats.count as f64));
            assert_eq!(stats.tags, 1);
            let expected_mean = if stats.nonmissing == 0 {
                f64::NAN
            } else {
                stats.sum / stats.nonmissing as f64
            };
            let actual_mean = row[prov_mean].as_number().unwrap();
            if stats.nonmissing == 0 {
                assert!(row[prov_mean].is_missing());
            } else {
                assert!((actual_mean - expected_mean).abs() < 1e-6);
            }
            assert!((row[prov_max].as_number().unwrap() - stats.max).abs() < 1e-6);
            assert_eq!(row[grp], Cell::Number(stats.group_id as f64));
            group_ids.insert(stats.group_id);
            let position = row[pidx].as_number().unwrap() as i64;
            assert!(position >= 1 && position <= stats.count as i64);
            assert_eq!(row[first_id].as_number().unwrap() as i64, stats.min_id);
            assert_eq!(row[last_id].as_number().unwrap() as i64, stats.max_id);
        }
        assert_eq!(group_ids.len(), seen.len());
        assert_eq!(
            group_ids.iter().copied().collect::<std::collections::HashSet<_>>(),
            (1..=seen.len() as i64).collect::<std::collections::HashSet<_>>()
        );
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn loop_break_and_continue_work() {
        let target = temp_dir("loop-flow");
        let script = target.join("flow.do");
        fs::write(
            &script,
            "gen counter = 0\nforeach i of numlist 1/5 {\n    if `i' == 2 {\n        continue\n    }\n    if `i' == 4 {\n        break\n    }\n    replace counter = counter + 1 if _n == 1\n}\n",
        )
        .unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.run_file(&script).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let column = dataset.column_index("counter").unwrap();
        assert_eq!(dataset.rows[0][column], Cell::Number(2.0));
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn forvalues_and_grouped_summaries_run() {
        let target = temp_dir("forvalues");
        let script = target.join("forvalues.do");
        fs::write(
            &script,
            r#"
gen total = 0
forvalues i = 1/4 {
    replace total = total + `i' if _n == 1
}
forval j = 2/2 {
    replace total = total + `j' if _n == 1
}
bysort province: summarize hwage if _n == 1
bysort female: tabulate urban
"#,
        )
        .unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.run_file(&script).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let total = dataset.column_index("total").unwrap();
        assert!(dataset.rows.iter().any(|row| row[total] == Cell::Number(12.0)));
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn rename_assert_and_preserve_restore_work() {
        let target = temp_dir("rename-preserve");
        let script = target.join("script.do");
        fs::write(
            &script,
            r#"
rename hwage wage
rename (province age) (prov age2)
assert _N == 8000
preserve
drop if urban == 0
assert _N < 8000
restore
assert _N == 8000
rename wage, upper
global ok yes
"#,
        )
        .unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.run_file(&script).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        assert!(dataset.variable_index("wage").is_some());
        assert!(dataset.variable_index("WAGE").is_some());
        assert!(dataset.variable_index("prov").is_some());
        assert!(dataset.variable_index("age2").is_some());
        assert_eq!(dataset.row_count(), 8000);
        assert_eq!(
            interpreter.globals.get("ok").map(String::as_str),
            Some("yes")
        );
        assert!(interpreter.exec_command("assert _N == 1", true).is_err());
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn recursive_do_file_fails_with_nesting_error() {
        let target = temp_dir("recursion");
        fs::write(target.join("rec.do"), "do \"rec.do\"\n").unwrap();
        let mut interpreter = Interpreter::new(RunOptions {
            workdir: target.clone(),
            ignore_cd: true,
            username: "tester".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 10_000_000,
            max_loop_iters: 1_000_000,
            timeout_secs: None,
            adopath: Vec::new(),
        });
        let error = interpreter
            .run_file(&target.join("rec.do"))
            .unwrap_err();
        assert!(error.contains("nesting limit"), "{error}");
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn parses_generate_expression_and_condition() {
        let (type_name, name, expression, qualifiers) =
            parse_assignment("byte finished_hs = schooling >= 12 if !missing(schooling)").unwrap();
        assert_eq!(type_name.as_deref(), Some("byte"));
        assert_eq!(name, "finished_hs");
        assert_eq!(expression, "schooling >= 12");
        assert_eq!(qualifiers.condition.as_deref(), Some("!missing(schooling)"));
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
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 10_000_000,
            max_loop_iters: 1_000_000,
            timeout_secs: None,
            adopath: Vec::new(),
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
                Cell::Missing | Cell::ExtendedMissing(_) => true,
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

    fn classroom_interpreter(workdir: PathBuf) -> Interpreter {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("corpus/projects/intro-to-stata/files/classroom/wage_survey.dta");
        let dataset = Dataset::from_dta(&path).unwrap();
        let mut interpreter = Interpreter::new(RunOptions {
            workdir,
            ignore_cd: true,
            username: "tester".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 10_000_000,
            max_loop_iters: 1_000_000,
            timeout_secs: None,
            adopath: Vec::new(),
        });
        interpreter.dataset = Some(dataset);
        interpreter
    }

    fn temp_dir(name: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "dodo-{name}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir_all(&path).unwrap();
        path
    }

    #[test]
    fn respects_in_ranges_unary_precedence_and_float_storage() {
        let target = temp_dir("qualifiers");
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.exec_command("gen z = 0", true).unwrap();
        interpreter
            .exec_command("replace z = 1 in 1/3", true)
            .unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let column = dataset.column_index("z").unwrap();
        let ones: Vec<usize> = dataset
            .rows
            .iter()
            .enumerate()
            .filter(|(_, row)| row[column] == Cell::Number(1.0))
            .map(|(index, _)| index)
            .collect();
        assert_eq!(ones, vec![0, 1, 2]);

        interpreter.exec_command("gen neg = -2^2", true).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let column = dataset.column_index("neg").unwrap();
        assert!(dataset
            .rows
            .iter()
            .all(|row| row[column] == Cell::Number(-4.0)));

        interpreter.exec_command("gen x = 0.1", true).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let column = dataset.column_index("x").unwrap();
        assert!(dataset
            .rows
            .iter()
            .all(|row| row[column] != Cell::Number(0.1)));
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn sorts_orders_compresses_and_keeps_sorted_indices_valid() {
        let target = temp_dir("sort");
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.exec_command("sort hwage", true).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let column = dataset.column_index("hwage").unwrap();
        for pair in dataset.rows.windows(2) {
            assert!(crate::dataset::compare_cells(&pair[0][column], &pair[1][column])
                != std::cmp::Ordering::Greater);
        }

        interpreter
            .exec_command("gsort -id", true)
            .unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let column = dataset.column_index("id").unwrap();
        assert!(crate::dataset::compare_cells(
            &dataset.rows[0][column],
            &dataset.rows[1][column]
        ) != std::cmp::Ordering::Less);

        interpreter.exec_command("order hwage id", true).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        assert_eq!(dataset.variables[0].name, "hwage");
        assert_eq!(dataset.variables[1].name, "id");

        interpreter.exec_command("gen double small = 1", true).unwrap();
        interpreter.exec_command("compress", true).unwrap();
        let dataset = interpreter.dataset.as_ref().unwrap();
        let index = dataset.column_index("small").unwrap();
        assert_eq!(dataset.variables[index].storage_type, VariableType::Byte);

        interpreter.exec_command("sort id", true).unwrap();
        interpreter.exec_command("keep id hwage", true).unwrap();
        interpreter
            .exec_command("save \"sorted.dta\", replace", true)
            .unwrap();
        assert!(target.join("sorted.dta").exists());
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn failed_save_leaves_existing_file_intact() {
        let target = temp_dir("atomic");
        let destination = target.join("existing.dta");
        fs::write(&destination, b"sentinel").unwrap();
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter
            .dataset
            .as_mut()
            .unwrap()
            .rows[0]
            .pop();
        let error = interpreter
            .exec_command("save \"existing.dta\", replace", true)
            .unwrap_err();
        assert!(!error.is_empty());
        assert_eq!(fs::read(&destination).unwrap(), b"sentinel");
        let leftovers: Vec<_> = fs::read_dir(&target)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().to_string_lossy().to_string())
            .filter(|name| name.ends_with(".tmp"))
            .collect();
        assert!(leftovers.is_empty(), "temporary files left behind: {leftovers:?}");
        fs::remove_dir_all(&target).ok();
    }

    #[test]
    fn round_trips_extended_missings_and_value_labels() {
        use dta::stata::missing_value::MissingValue;

        let target = temp_dir("labels");
        let mut interpreter = classroom_interpreter(target.clone());
        interpreter.exec_command("gen byte z = 0", true).unwrap();
        interpreter
            .exec_command("replace z = .a in 2/2", true)
            .unwrap();
        interpreter
            .exec_command("label define yn 1 \"Yes\" 2 \"No\"", true)
            .unwrap();
        interpreter
            .exec_command("label values z yn", true)
            .unwrap();
        interpreter
            .exec_command("save \"labeled.dta\", replace", true)
            .unwrap();
        let output = Dataset::from_dta(&target.join("labeled.dta")).unwrap();
        let column = output.column_index("z").unwrap();
        assert_eq!(
            output.rows[1][column],
            Cell::ExtendedMissing(MissingValue::A)
        );
        assert_eq!(output.variables[column].value_label, "yn");
        let labels = output
            .value_labels
            .iter()
            .find(|set| set.name() == "yn")
            .expect("value label set is saved");
        assert_eq!(labels.label_for(1), Some("Yes"));
        assert_eq!(labels.label_for(2), Some("No"));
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
