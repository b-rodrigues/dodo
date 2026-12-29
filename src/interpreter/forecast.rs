use std::collections::HashMap;

use crate::dataset::{compare_cells, parse_ts_op, Cell, Dataset};
use crate::errors::rc_err;
use crate::interpreter::options::ParsedOptions;
use crate::interpreter::parser::{split_comma, split_word};
use crate::interpreter::Interpreter;
use crate::matrix::StataMatrix;
use crate::output::println;
use crate::regression::FittedRegression;
use dta::stata::dta::variable_type::VariableType;

type ForecastEquations = Vec<(String, Vec<(String, f64)>)>;
type ForecastEquationsResult = Result<ForecastEquations, String>;

#[derive(Debug, Clone, Default)]
pub(super) struct ForecastState {
    pub(super) models: HashMap<String, ForecastModel>,
    pub(super) active: Option<String>,
}

#[derive(Debug, Clone)]
pub(super) struct ForecastModel {
    pub(super) name: String,
    /// Ordered list of endogenous variables (unique, case-insensitive).
    pub(super) endog: Vec<String>,
    /// Equations added via `forecast estimates` or `forecast identity`.
    pub(super) equations: Vec<ForecastEquation>,
}

impl ForecastModel {
    fn new(name: String) -> Self {
        Self {
            name,
            endog: Vec::new(),
            equations: Vec::new(),
        }
    }

    fn has_endog(&self, name: &str) -> bool {
        self.endog.iter().any(|e| e.eq_ignore_ascii_case(name))
    }
}

#[derive(Debug, Clone)]
pub(super) enum ForecastEquation {
    Linear {
        depvar: String,
        /// `(term_name, coef)` where `term_name` is `_cons`, a variable name,
        /// or a time-series operator token such as `L.p` / `L2.y`.
        terms: Vec<(String, f64)>,
        vcov: Option<Vec<Vec<f64>>>,
        rmse: Option<f64>,
    },
    Identity {
        lhs: String,
        expr: Expr,
        raw_expr: String,
    },
    Arima {
        depvar: String,
        d: usize,
        exog_names: Vec<String>,
        exog_betas: Vec<f64>,
        mu: f64,
        has_const: bool,
        ar_lags: Vec<usize>,
        ar_coefs: Vec<f64>,
        ma_lags: Vec<usize>,
        ma_coefs: Vec<f64>,
        sigma: f64,
        b: Vec<f64>,
        v: Vec<Vec<f64>>,
        param_labels: Vec<(String, String)>,
    },
    Dsge(Box<crate::dsge::DsgeEstimation>),
}

impl ForecastEquation {
    fn depvar(&self) -> &str {
        match self {
            Self::Linear { depvar, .. } => depvar,
            Self::Identity { lhs, .. } => lhs,
            Self::Arima { depvar, .. } => depvar,
            Self::Dsge(est) => est.model.observed.first().map(String::as_str).unwrap_or(""),
        }
    }
}

#[derive(Debug, Clone)]
pub(super) enum Expr {
    Number(f64),
    Var(String),
    UnaryMinus(Box<Expr>),
    Binary {
        op: BinOp,
        lhs: Box<Expr>,
        rhs: Box<Expr>,
    },
    Call {
        name: String,
        args: Vec<Expr>,
    },
}

#[derive(Debug, Clone, Copy)]
pub(super) enum BinOp {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
}

#[derive(Debug, Clone)]
enum Tok {
    Number(f64),
    Ident(String),
    Plus,
    Minus,
    Star,
    Slash,
    Caret,
    LParen,
    RParen,
    Comma,
}

fn tokenize_expr(input: &str) -> Result<Vec<Tok>, String> {
    let bytes = input.as_bytes();
    let n = bytes.len();
    let mut i = 0usize;
    let mut out = Vec::new();

    while i < n {
        let ch = bytes[i] as char;
        if ch.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        match ch {
            '+' => {
                out.push(Tok::Plus);
                i += 1;
            }
            '-' => {
                out.push(Tok::Minus);
                i += 1;
            }
            '*' => {
                out.push(Tok::Star);
                i += 1;
            }
            '/' => {
                out.push(Tok::Slash);
                i += 1;
            }
            '^' => {
                out.push(Tok::Caret);
                i += 1;
            }
            '(' => {
                out.push(Tok::LParen);
                i += 1;
            }
            ')' => {
                out.push(Tok::RParen);
                i += 1;
            }
            ',' => {
                out.push(Tok::Comma);
                i += 1;
            }
            '.' => {
                if i + 1 < n && (bytes[i + 1] as char).is_ascii_digit() {
                    let start = i;
                    i += 1;
                    while i < n && (bytes[i] as char).is_ascii_digit() {
                        i += 1;
                    }
                    if i < n && matches!(bytes[i] as char, 'e' | 'E') {
                        i += 1;
                        if i < n && matches!(bytes[i] as char, '+' | '-') {
                            i += 1;
                        }
                        while i < n && (bytes[i] as char).is_ascii_digit() {
                            i += 1;
                        }
                    }
                    let val = input[start..i].parse::<f64>().map_err(|_| {
                        rc_err(198, format!("invalid numeric literal '{}'", &input[start..i]))
                    })?;
                    out.push(Tok::Number(val));
                } else {
                    // Stata missing value `.` (or `.a`..`.z`).
                    i += 1;
                    if i < n && (bytes[i] as char).is_ascii_alphabetic() {
                        i += 1;
                    }
                    out.push(Tok::Number(f64::NAN));
                }
            }
            '0'..='9' => {
                let start = i;
                while i < n && (bytes[i] as char).is_ascii_digit() {
                    i += 1;
                }
                if i < n && bytes[i] == b'.' {
                    i += 1;
                    while i < n && (bytes[i] as char).is_ascii_digit() {
                        i += 1;
                    }
                }
                if i < n && matches!(bytes[i] as char, 'e' | 'E') {
                    let exp_start = i;
                    i += 1;
                    if i < n && matches!(bytes[i] as char, '+' | '-') {
                        i += 1;
                    }
                    let digits_start = i;
                    while i < n && (bytes[i] as char).is_ascii_digit() {
                        i += 1;
                    }
                    if i == digits_start {
                        i = exp_start;
                    }
                }
                let val = input[start..i].parse::<f64>().map_err(|_| {
                    rc_err(198, format!("invalid numeric literal '{}'", &input[start..i]))
                })?;
                out.push(Tok::Number(val));
            }
            c if c.is_ascii_alphabetic() || c == '_' => {
                let start = i;
                while i < n {
                    let cc = bytes[i] as char;
                    if cc.is_ascii_alphanumeric() || cc == '_' {
                        i += 1;
                    } else {
                        break;
                    }
                }
                // Check for time-series operator prefix like `L.k`, `L2.y`, `D.p`, `F.x`, `S.z`.
                if i < n && bytes[i] == b'.' && i + 1 < n {
                    let next = bytes[i + 1] as char;
                    if next.is_ascii_alphabetic() || next == '_' {
                        let prefix = &input[start..i];
                        let is_ts_prefix = {
                            let mut chars = prefix.chars();
                            matches!(
                                chars.next().map(|c| c.to_ascii_uppercase()),
                                Some('L' | 'F' | 'D' | 'S')
                            ) && chars.all(|c| c.is_ascii_digit())
                        };
                        if is_ts_prefix {
                            i += 1; // consume '.'
                            while i < n {
                                let cc = bytes[i] as char;
                                if cc.is_ascii_alphanumeric() || cc == '_' {
                                    i += 1;
                                } else {
                                    break;
                                }
                            }
                        }
                    }
                }
                out.push(Tok::Ident(input[start..i].to_string()));
            }
            other => {
                return Err(rc_err(
                    198,
                    format!("unexpected character '{other}' in forecast identity expression"),
                ));
            }
        }
    }
    Ok(out)
}

struct ExprParser {
    toks: Vec<Tok>,
    pos: usize,
}

impl ExprParser {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }

    fn next(&mut self) -> Option<Tok> {
        let t = self.toks.get(self.pos).cloned();
        if t.is_some() {
            self.pos += 1;
        }
        t
    }

    fn parse(mut self) -> Result<Expr, String> {
        if self.toks.is_empty() {
            return Err(rc_err(198, "empty forecast identity expression"));
        }
        let expr = self.parse_add()?;
        if self.pos < self.toks.len() {
            return Err(rc_err(
                198,
                "unexpected trailing tokens in forecast identity expression",
            ));
        }
        Ok(expr)
    }

    fn parse_add(&mut self) -> Result<Expr, String> {
        let mut lhs = self.parse_mul()?;
        loop {
            match self.peek() {
                Some(Tok::Plus) => {
                    self.next();
                    let rhs = self.parse_mul()?;
                    lhs = Expr::Binary {
                        op: BinOp::Add,
                        lhs: Box::new(lhs),
                        rhs: Box::new(rhs),
                    };
                }
                Some(Tok::Minus) => {
                    self.next();
                    let rhs = self.parse_mul()?;
                    lhs = Expr::Binary {
                        op: BinOp::Sub,
                        lhs: Box::new(lhs),
                        rhs: Box::new(rhs),
                    };
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_mul(&mut self) -> Result<Expr, String> {
        let mut lhs = self.parse_unary()?;
        loop {
            match self.peek() {
                Some(Tok::Star) => {
                    self.next();
                    let rhs = self.parse_unary()?;
                    lhs = Expr::Binary {
                        op: BinOp::Mul,
                        lhs: Box::new(lhs),
                        rhs: Box::new(rhs),
                    };
                }
                Some(Tok::Slash) => {
                    self.next();
                    let rhs = self.parse_unary()?;
                    lhs = Expr::Binary {
                        op: BinOp::Div,
                        lhs: Box::new(lhs),
                        rhs: Box::new(rhs),
                    };
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self) -> Result<Expr, String> {
        match self.peek() {
            Some(Tok::Plus) => {
                self.next();
                self.parse_unary()
            }
            Some(Tok::Minus) => {
                self.next();
                let inner = self.parse_unary()?;
                Ok(Expr::UnaryMinus(Box::new(inner)))
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<Expr, String> {
        let lhs = self.parse_primary()?;
        if matches!(self.peek(), Some(Tok::Caret)) {
            self.next();
            let rhs = self.parse_unary()?;
            Ok(Expr::Binary {
                op: BinOp::Pow,
                lhs: Box::new(lhs),
                rhs: Box::new(rhs),
            })
        } else {
            Ok(lhs)
        }
    }

    fn parse_primary(&mut self) -> Result<Expr, String> {
        match self.next() {
            Some(Tok::Number(v)) => Ok(Expr::Number(v)),
            Some(Tok::Ident(name)) => {
                if matches!(self.peek(), Some(Tok::LParen)) {
                    self.next();
                    let mut args = Vec::new();
                    if !matches!(self.peek(), Some(Tok::RParen)) {
                        loop {
                            args.push(self.parse_add()?);
                            if matches!(self.peek(), Some(Tok::Comma)) {
                                self.next();
                            } else {
                                break;
                            }
                        }
                    }
                    if !matches!(self.next(), Some(Tok::RParen)) {
                        return Err(rc_err(
                            198,
                            format!("unclosed '(' in call to '{name}'"),
                        ));
                    }
                    Ok(Expr::Call { name, args })
                } else {
                    Ok(Expr::Var(name))
                }
            }
            Some(Tok::LParen) => {
                let expr = self.parse_add()?;
                if !matches!(self.next(), Some(Tok::RParen)) {
                    return Err(rc_err(198, "unmatched '(' in forecast identity expression"));
                }
                Ok(expr)
            }
            _ => Err(rc_err(198, "invalid syntax in forecast identity expression")),
        }
    }
}

fn parse_expr(input: &str) -> Result<Expr, String> {
    let toks = tokenize_expr(input)?;
    ExprParser { toks, pos: 0 }.parse()
}

fn eval_expr<F>(expr: &Expr, resolve: &F) -> f64
where
    F: Fn(&str) -> f64,
{
    match expr {
        Expr::Number(v) => *v,
        Expr::Var(name) => resolve(name),
        Expr::UnaryMinus(inner) => -eval_expr(inner, resolve),
        Expr::Binary { op, lhs, rhs } => {
            let a = eval_expr(lhs, resolve);
            let b = eval_expr(rhs, resolve);
            if !a.is_finite() || !b.is_finite() {
                return f64::NAN;
            }
            let out = match op {
                BinOp::Add => a + b,
                BinOp::Sub => a - b,
                BinOp::Mul => a * b,
                BinOp::Div => {
                    if b == 0.0 {
                        f64::NAN
                    } else {
                        a / b
                    }
                }
                BinOp::Pow => a.powf(b),
            };
            if out.is_finite() {
                out
            } else {
                f64::NAN
            }
        }
        Expr::Call { name, args } => {
            let vals: Vec<f64> = args.iter().map(|a| eval_expr(a, resolve)).collect();
            let low = name.to_ascii_lowercase();
            match low.as_str() {
                "exp" if vals.len() == 1 => vals[0].exp(),
                "ln" | "log" if vals.len() == 1 => {
                    if vals[0] > 0.0 {
                        vals[0].ln()
                    } else {
                        f64::NAN
                    }
                }
                "log10" if vals.len() == 1 => {
                    if vals[0] > 0.0 {
                        vals[0].log10()
                    } else {
                        f64::NAN
                    }
                }
                "sqrt" if vals.len() == 1 => {
                    if vals[0] >= 0.0 {
                        vals[0].sqrt()
                    } else {
                        f64::NAN
                    }
                }
                "abs" if vals.len() == 1 => vals[0].abs(),
                "sin" if vals.len() == 1 => vals[0].sin(),
                "cos" if vals.len() == 1 => vals[0].cos(),
                "tan" if vals.len() == 1 => vals[0].tan(),
                "round" if vals.len() == 1 => vals[0].round(),
                "min" if !vals.is_empty() => vals
                    .into_iter()
                    .filter(|v| v.is_finite())
                    .fold(f64::INFINITY, f64::min),
                "max" if !vals.is_empty() => vals
                    .into_iter()
                    .filter(|v| v.is_finite())
                    .fold(f64::NEG_INFINITY, f64::max),
                _ => f64::NAN,
            }
        }
    }
}

fn fmt_period(t: f64) -> String {
    if t.is_finite() && (t - t.round()).abs() < 1e-9 && t.abs() < 1e15 {
        format!("{}", t.round() as i64)
    } else {
        format!("{t}")
    }
}

fn binom_coeff(n: usize, k: usize) -> f64 {
    let mut c = 1.0_f64;
    for i in 0..k {
        c = c * ((n - i) as f64) / ((i + 1) as f64);
    }
    c
}

/// Extract `(depvar, terms)` equations from a `FittedRegression`.
fn equations_from_regression(
    reg: &FittedRegression,
    name_overrides: Option<&[String]>,
) -> ForecastEquationsResult {
    let pnames = reg.param_names();
    if pnames.len() != reg.coefs.len() {
        return Err(rc_err(
            322,
            "stored estimation results have mismatched parameter names and coefficients",
        ));
    }

    let has_eq_prefix = pnames.iter().any(|p| p.contains(':'));
    if !has_eq_prefix {
        let dep = name_overrides
            .and_then(|o| o.first().cloned())
            .unwrap_or_else(|| reg.depvar_name.clone());
        let terms: Vec<(String, f64)> = pnames
            .into_iter()
            .zip(reg.coefs.iter().copied())
            .collect();
        return Ok(vec![(dep, terms)]);
    }

    let mut eq_to_dep: HashMap<String, String> = HashMap::new();
    if let (Some(Cell::String(eqs_s)), Some(Cell::String(deps_s))) =
        (reg.extra_e.get("eqnames"), reg.extra_e.get("depvar"))
    {
        for (eq, dep) in eqs_s.split_whitespace().zip(deps_s.split_whitespace()) {
            eq_to_dep.insert(eq.to_ascii_lowercase(), dep.to_string());
        }
    }

    let mut eq_order: Vec<String> = Vec::new();
    let mut eq_terms: HashMap<String, Vec<(String, f64)>> = HashMap::new();
    let mut eq_display: HashMap<String, String> = HashMap::new();
    for (pname, coef) in pnames.into_iter().zip(reg.coefs.iter().copied()) {
        let (eq_raw, term_raw) = match pname.split_once(':') {
            Some((e, t)) => (e, t),
            None => (reg.depvar_name.as_str(), pname.as_str()),
        };
        let eq_key = eq_raw.to_ascii_lowercase();
        if !eq_terms.contains_key(&eq_key) {
            eq_order.push(eq_key.clone());
            eq_display.insert(eq_key.clone(), eq_raw.to_string());
            eq_terms.insert(eq_key.clone(), Vec::new());
        }
        eq_terms
            .get_mut(&eq_key)
            .unwrap()
            .push((term_raw.to_string(), coef));
    }

    let mut result = Vec::with_capacity(eq_order.len());
    for (idx, eq_key) in eq_order.into_iter().enumerate() {
        let dep = name_overrides
            .and_then(|o| o.get(idx).cloned())
            .or_else(|| eq_to_dep.get(&eq_key).cloned())
            .unwrap_or_else(|| eq_display.get(&eq_key).cloned().unwrap_or(eq_key.clone()));
        let terms = eq_terms.remove(&eq_key).unwrap_or_default();
        result.push((dep, terms));
    }
    Ok(result)
}

/// Fallback extraction from `e(b)` matrix when no `FittedRegression` is stored.
fn equations_from_eb(
    b: &StataMatrix,
    e_results: &HashMap<String, Cell>,
    name_overrides: Option<&[String]>,
) -> ForecastEquationsResult {
    if b.cols == 0 || b.data.len() < b.cols {
        return Err(rc_err(301, "stored estimation matrix e(b) is empty"));
    }
    let dep_list: Vec<String> = match e_results.get("depvar") {
        Some(Cell::String(s)) => s.split_whitespace().map(|w| w.to_string()).collect(),
        _ => Vec::new(),
    };
    let eq_list: Vec<String> = match e_results.get("eqnames") {
        Some(Cell::String(s)) => s.split_whitespace().map(|w| w.to_string()).collect(),
        _ => Vec::new(),
    };
    let mut eq_to_dep: HashMap<String, String> = HashMap::new();
    for (eq, dep) in eq_list.iter().zip(dep_list.iter()) {
        eq_to_dep.insert(eq.to_ascii_lowercase(), dep.clone());
    }

    let has_eqs = b.col_eqs.iter().any(|e| !e.is_empty());
    if !has_eqs {
        let dep = name_overrides
            .and_then(|o| o.first().cloned())
            .or_else(|| dep_list.first().cloned())
            .ok_or_else(|| rc_err(322, "could not determine dependent variable from e(depvar)"))?;
        let mut terms = Vec::with_capacity(b.cols);
        for j in 0..b.cols {
            let cname = b.col_names.get(j).cloned().unwrap_or_else(|| format!("_x{j}"));
            terms.push((cname, b.data[j]));
        }
        return Ok(vec![(dep, terms)]);
    }

    let mut eq_order: Vec<String> = Vec::new();
    let mut eq_terms: HashMap<String, Vec<(String, f64)>> = HashMap::new();
    let mut eq_display: HashMap<String, String> = HashMap::new();
    for j in 0..b.cols {
        let eq_raw = b.col_eqs.get(j).map(|s| s.as_str()).unwrap_or("");
        let cname = b.col_names.get(j).cloned().unwrap_or_else(|| format!("_x{j}"));
        let eq_key = eq_raw.to_ascii_lowercase();
        if !eq_terms.contains_key(&eq_key) {
            eq_order.push(eq_key.clone());
            eq_display.insert(eq_key.clone(), eq_raw.to_string());
            eq_terms.insert(eq_key.clone(), Vec::new());
        }
        eq_terms.get_mut(&eq_key).unwrap().push((cname, b.data[j]));
    }
    let mut out = Vec::with_capacity(eq_order.len());
    for (idx, eq_key) in eq_order.into_iter().enumerate() {
        let dep = name_overrides
            .and_then(|o| o.get(idx).cloned())
            .or_else(|| eq_to_dep.get(&eq_key).cloned())
            .or_else(|| dep_list.get(idx).cloned())
            .unwrap_or_else(|| eq_display.get(&eq_key).cloned().unwrap_or(eq_key.clone()));
        let terms = eq_terms.remove(&eq_key).unwrap_or_default();
        out.push((dep, terms));
    }
    Ok(out)
}

impl Interpreter {
    pub(super) fn exec_forecast(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, rest_after) = split_word(rest.trim());
        let (sub, after_owned) = if let Some((s, o)) = sub_raw.split_once(',') {
            let tail = if rest_after.trim().is_empty() {
                format!(",{o}")
            } else {
                format!(",{o} {rest_after}")
            };
            (s, tail)
        } else {
            (sub_raw, rest_after.to_string())
        };
        let after = after_owned.as_str();
        match sub.to_ascii_lowercase().as_str() {
            "create" | "cr" | "cre" | "crea" | "creat" => self.forecast_create(after, quiet),
            "estimates" | "est" | "esti" | "estim" | "estima" | "estimat" | "estimate" => {
                self.forecast_estimates(after, quiet)
            }
            "identity" | "id" | "ide" | "iden" | "ident" | "identi" | "identit" => {
                self.forecast_identity(after, quiet)
            }
            "solve" | "sol" | "solv" => self.forecast_solve(after, quiet),
            "clear" => {
                self.forecast_models.models.clear();
                self.forecast_models.active = None;
                Ok(())
            }
            "drop" => self.forecast_drop(after),
            "describe" | "list" | "query" => self.forecast_describe(quiet),
            "" => Err(rc_err(198, "forecast requires a subcommand")),
            other => Err(rc_err(
                198,
                format!("forecast subcommand '{other}' is not supported"),
            )),
        }
    }

    fn active_forecast_model_mut(&mut self) -> Result<&mut ForecastModel, String> {
        let active = self
            .forecast_models
            .active
            .clone()
            .ok_or_else(|| rc_err(301, "no forecast model is currently active; use forecast create"))?;
        self.forecast_models
            .models
            .get_mut(&active)
            .ok_or_else(|| rc_err(301, format!("forecast model '{active}' not found")))
    }

    fn forecast_create(&mut self, after: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_comma(after);
        let mut opts = ParsedOptions::parse("forecast create", options_raw);
        let replace = opts.flag(&["replace"]);
        opts.finish()?;

        let name = {
            let trimmed = main.trim();
            if trimmed.is_empty() {
                "_default".to_string()
            } else {
                let (first, rest) = split_word(trimmed);
                if !rest.trim().is_empty() {
                    return Err(rc_err(198, format!("invalid forecast model name '{trimmed}'")));
                }
                first.to_string()
            }
        };

        if self.forecast_models.models.contains_key(&name) && !replace {
            return Err(rc_err(110, format!("forecast model {name} already exists")));
        }
        self.forecast_models
            .models
            .insert(name.clone(), ForecastModel::new(name.clone()));
        self.forecast_models.active = Some(name.clone());

        if !quiet {
            println!("Forecast model {name} started.");
        }
        Ok(())
    }

    fn forecast_drop(&mut self, after: &str) -> Result<(), String> {
        let name = after.trim();
        if name.is_empty() {
            return Err(rc_err(198, "forecast drop requires a model name"));
        }
        if self.forecast_models.models.remove(name).is_none() {
            return Err(rc_err(111, format!("forecast model '{name}' not found")));
        }
        if self.forecast_models.active.as_deref() == Some(name) {
            self.forecast_models.active = None;
        }
        Ok(())
    }

    fn forecast_describe(&self, quiet: bool) -> Result<(), String> {
        let active = self
            .forecast_models
            .active
            .as_deref()
            .ok_or_else(|| rc_err(301, "no forecast model is currently active; use forecast create"))?;
        let model = self
            .forecast_models
            .models
            .get(active)
            .ok_or_else(|| rc_err(301, format!("forecast model '{active}' not found")))?;
        if !quiet {
            println!("Model: {}", model.name);
            println!("Endogenous variables ({}): {}", model.endog.len(), model.endog.join(" "));
            println!("Equations: {}", model.equations.len());
            for eq in &model.equations {
                match eq {
                    ForecastEquation::Linear { depvar, terms, .. } => {
                        let rhs: Vec<String> = terms
                            .iter()
                            .map(|(t, c)| format!("{c:.6}*{t}"))
                            .collect();
                        println!("  {depvar} = {}", rhs.join(" + "));
                    }
                    ForecastEquation::Identity { lhs, raw_expr, .. } => {
                        println!("  {lhs} = {raw_expr}");
                    }
                    ForecastEquation::Arima { depvar, ar_lags, ma_lags, .. } => {
                        println!(
                            "  {depvar} = ARMA({},{})",
                            ar_lags.len(),
                            ma_lags.len()
                        );
                    }
                    ForecastEquation::Dsge(est) => {
                        println!("  DSGE ({})", est.model.observed.join(" "));
                    }
                }
            }
        }
        Ok(())
    }

    fn forecast_estimates(&mut self, after: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_comma(after);
        let mut opts = ParsedOptions::parse("forecast estimates", options_raw);
        let names_opt = opts.value(&["names"]);
        opts.accept_flag(&["advise", "noinst", "nocons"]);
        opts.accept_value(&["predict", "number"]);
        opts.finish()?;

        let est_name = main.trim();
        if est_name.is_empty() {
            return Err(rc_err(198, "forecast estimates requires an estimation name"));
        }

        // Verify active model exists before inspecting estimates.
        if self.forecast_models.active.is_none() {
            return Err(rc_err(
                301,
                "no forecast model is currently active; use forecast create",
            ));
        }

        let name_overrides: Option<Vec<String>> = names_opt.map(|raw| {
            let (before_comma, _) = split_comma(&raw);
            before_comma
                .split_whitespace()
                .map(|s| s.to_string())
                .collect()
        });

        if let Some(est) = self
            .stored_eclass
            .get(est_name)
            .and_then(|s| s.dsge.clone())
        {
            let cmd_name = match est.model.kind {
                crate::dsge::DsgeKind::Linear => "dsge",
                crate::dsge::DsgeKind::Nonlinear => "dsgenl",
            };
            let model = self.active_forecast_model_mut()?;
            for depvar in &est.model.observed {
                if model.has_endog(depvar) {
                    return Err(rc_err(
                        110,
                        format!("variable {depvar} is already endogenous in model {}", model.name),
                    ));
                }
            }
            for depvar in &est.model.observed {
                model.endog.push(depvar.clone());
            }
            model.equations.push(ForecastEquation::Dsge(Box::new(est)));
            let model_name = model.name.clone();
            let n_endog = model.endog.len();
            if !quiet {
                println!("Added estimation results from {cmd_name}.");
                println!(
                    "Forecast model {model_name} now contains {n_endog} endogenous variables."
                );
            }
            return Ok(());
        }

        let extract_v_block = |v_mat: &StataMatrix, start: usize, len: usize| -> Option<Vec<Vec<f64>>> {
            if v_mat.rows != v_mat.cols || start + len > v_mat.rows || len == 0 {
                return None;
            }
            let mut blk = vec![vec![0.0_f64; len]; len];
            for (i, row) in blk.iter_mut().enumerate() {
                for (j, slot) in row.iter_mut().enumerate() {
                    let val = v_mat.data[(start + i) * v_mat.cols + (start + j)];
                    if !val.is_finite() {
                        return None;
                    }
                    *slot = val;
                }
            }
            Some(blk)
        };
        let extract_reg_sim = |reg: &FittedRegression, eq_idx: usize, start: usize, len: usize| -> (Option<Vec<Vec<f64>>>, Option<f64>) {
            let vcov = if reg.vcov.len() >= start + len && len > 0 {
                let mut blk = vec![vec![0.0_f64; len]; len];
                let mut ok = true;
                for (i, row) in blk.iter_mut().enumerate() {
                    if reg.vcov[start + i].len() < start + len {
                        ok = false;
                        break;
                    }
                    for (j, slot) in row.iter_mut().enumerate() {
                        let val = reg.vcov[start + i][start + j];
                        if !val.is_finite() {
                            ok = false;
                            break;
                        }
                        *slot = val;
                    }
                }
                ok.then_some(blk)
            } else {
                None
            };
            let rmse = if eq_idx == 0 && reg.rmse.is_finite() && reg.rmse > 0.0 {
                Some(reg.rmse)
            } else {
                None
            };
            (vcov, rmse)
        };

        type LinearEqWithSim = (String, Vec<(String, f64)>, Option<Vec<Vec<f64>>>, Option<f64>);
        let (cmd_name, extracted_linear, extracted_arima): (String, Vec<LinearEqWithSim>, Vec<ForecastEquation>) = if let Some(snap) = self.stored_eclass.get(est_name) {
            let cmd = match snap.e_results.get("cmd") {
                Some(Cell::String(s)) if !s.is_empty() => s.clone(),
                _ => "regress".to_string(),
            };
            if let Some(ar) = snap.arima.as_ref() {
                let eq = ForecastEquation::Arima {
                    depvar: name_overrides
                        .as_ref()
                        .and_then(|o| o.first().cloned())
                        .unwrap_or_else(|| ar.depvar.clone()),
                    d: ar.d_order,
                    exog_names: ar.exog_names.clone(),
                    exog_betas: ar.fit.exog_betas.clone(),
                    mu: ar.fit.mu,
                    has_const: ar.fit.has_const,
                    ar_lags: ar.fit.ar_lags.clone(),
                    ar_coefs: ar.fit.ar_coefs.clone(),
                    ma_lags: ar.fit.ma_lags.clone(),
                    ma_coefs: ar.fit.ma_coefs.clone(),
                    sigma: ar.fit.sigma,
                    b: ar.fit.b.clone(),
                    v: ar.fit.v.clone(),
                    param_labels: ar.fit.param_labels.clone(),
                };
                (cmd, Vec::new(), vec![eq])
            } else if let Some(reg) = snap.regression.as_ref() {
                let eqs = equations_from_regression(reg, name_overrides.as_deref())?;
                let mut offset = 0usize;
                let with_sim = eqs
                    .into_iter()
                    .enumerate()
                    .map(|(ei, (dv, terms))| {
                        let len = terms.len();
                        let (vcov, rmse) = extract_reg_sim(reg, ei, offset, len);
                        offset += len;
                        (dv, terms, vcov, rmse)
                    })
                    .collect();
                (cmd, with_sim, Vec::new())
            } else if let Some(b) = snap.e_matrices.get("b") {
                let eqs = equations_from_eb(b, &snap.e_results, name_overrides.as_deref())?;
                let v_mat = snap.e_matrices.get("V");
                let sigma_mat = snap.e_matrices.get("Sigma");
                let e_rmse = snap.e_results.get("rmse").and_then(|c| c.as_number()).filter(|v| v.is_finite() && *v > 0.0);
                let mut offset = 0usize;
                let with_sim = eqs
                    .into_iter()
                    .enumerate()
                    .map(|(ei, (dv, terms))| {
                        let len = terms.len();
                        let vcov = v_mat.and_then(|vm| extract_v_block(vm, offset, len));
                        offset += len;
                        let rmse = sigma_mat
                            .and_then(|sm| {
                                if ei < sm.rows && ei < sm.cols {
                                    let var = sm.data[ei * sm.cols + ei];
                                    (var.is_finite() && var > 0.0).then(|| var.sqrt())
                                } else {
                                    None
                                }
                            })
                            .or(if ei == 0 { e_rmse } else { None });
                        (dv, terms, vcov, rmse)
                    })
                    .collect();
                (cmd, with_sim, Vec::new())
            } else {
                return Err(rc_err(
                    301,
                    format!("estimation result '{est_name}' has no stored coefficients"),
                ));
            }
        } else if let Some(reg) = self.stored_estimates.get(est_name) {
            let cmd = match reg.extra_e.get("cmd") {
                Some(Cell::String(s)) if !s.is_empty() => s.clone(),
                _ => "regress".to_string(),
            };
            let eqs = equations_from_regression(reg, name_overrides.as_deref())?;
            let mut offset = 0usize;
            let with_sim = eqs
                .into_iter()
                .enumerate()
                .map(|(ei, (dv, terms))| {
                    let len = terms.len();
                    let (vcov, rmse) = extract_reg_sim(reg, ei, offset, len);
                    offset += len;
                    (dv, terms, vcov, rmse)
                })
                .collect();
            (cmd, with_sim, Vec::new())
        } else {
            return Err(rc_err(
                111,
                format!("estimation result {est_name} not found"),
            ));
        };

        if extracted_linear.is_empty() && extracted_arima.is_empty() {
            return Err(rc_err(
                322,
                format!("estimation result '{est_name}' contains no equations"),
            ));
        }

        let model = self.active_forecast_model_mut()?;
        for (depvar, _, _, _) in &extracted_linear {
            if model.has_endog(depvar) {
                return Err(rc_err(
                    110,
                    format!("variable {depvar} is already endogenous in model {}", model.name),
                ));
            }
        }
        for eq in &extracted_arima {
            let depvar = eq.depvar();
            if model.has_endog(depvar) {
                return Err(rc_err(
                    110,
                    format!("variable {depvar} is already endogenous in model {}", model.name),
                ));
            }
        }
        for (depvar, terms, vcov, rmse) in extracted_linear {
            model.endog.push(depvar.clone());
            model.equations.push(ForecastEquation::Linear { depvar, terms, vcov, rmse });
        }
        for eq in extracted_arima {
            model.endog.push(eq.depvar().to_string());
            model.equations.push(eq);
        }
        let model_name = model.name.clone();
        let n_endog = model.endog.len();

        if !quiet {
            println!("Added estimation results from {cmd_name}.");
            println!(
                "Forecast model {model_name} now contains {n_endog} endogenous variables."
            );
        }
        Ok(())
    }

    fn forecast_identity(&mut self, after: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_comma(after);
        let mut opts = ParsedOptions::parse("forecast identity", options_raw);
        opts.accept_flag(&["double"]);
        opts.accept_value(&["generate"]);
        opts.finish()?;

        if self.forecast_models.active.is_none() {
            return Err(rc_err(
                301,
                "no forecast model is currently active; use forecast create",
            ));
        }

        let (lhs_raw, rhs_raw) = main
            .split_once('=')
            .ok_or_else(|| rc_err(198, "forecast identity requires '<lhs> = <expression>'"))?;
        let lhs = lhs_raw.trim().to_string();
        if lhs.is_empty() || lhs.split_whitespace().count() != 1 {
            return Err(rc_err(
                198,
                format!("invalid left-hand side '{lhs}' in forecast identity"),
            ));
        }
        let raw_expr = rhs_raw.trim().to_string();
        let expr = parse_expr(&raw_expr)?;

        let model = self.active_forecast_model_mut()?;
        if model.has_endog(&lhs) {
            return Err(rc_err(
                110,
                format!("variable {lhs} is already endogenous in model {}", model.name),
            ));
        }
        model.endog.push(lhs.clone());
        model.equations.push(ForecastEquation::Identity {
            lhs,
            expr,
            raw_expr,
        });
        let model_name = model.name.clone();
        let n_endog = model.endog.len();

        if !quiet {
            println!(
                "Forecast model {model_name} now contains {n_endog} endogenous variables."
            );
        }
        Ok(())
    }

    fn forecast_solve(&mut self, after: &str, quiet: bool) -> Result<(), String> {
        let (main, options_raw) = split_comma(after);
        if !main.trim().is_empty() {
            return Err(rc_err(198, format!("unexpected token '{}'", main.trim())));
        }
        let mut begin_opt: Option<f64> = None;
        let mut end_opt: Option<f64> = None;
        let mut prefix = "f_".to_string();
        let mut is_static = false;
        let mut use_double = false;
        let mut tol = 1e-9_f64;
        let mut max_iter = 2000usize;
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum SimStatKind {
            Stddev,
            Mean,
            Variance,
        }
        type SimCfg = (bool, bool, Vec<(SimStatKind, String)>, usize);
        let mut sim_cfg: Option<SimCfg> = None;

        let eval_period_expr = |interp: &Interpreter, raw: &str| -> Result<f64, String> {
            let t = raw.trim();
            if let Ok(v) = t.parse::<f64>() {
                return Ok(v);
            }
            let env = interp.scalar_env();
            match crate::expression::evaluate(t, &env)? {
                Cell::Number(v) if v.is_finite() => Ok(v),
                _ => Err(rc_err(198, format!("invalid period expression '{t}'"))),
            }
        };

        for tok in super::fin_cmds::split_top_options(options_raw) {
            let (nm, arg) = super::fin_cmds::opt_name_and_arg(&tok);
            match nm.as_str() {
                "begin" => {
                    if let Some(s) = arg {
                        begin_opt = Some(eval_period_expr(self, &s)?);
                    }
                }
                "end" => {
                    if let Some(s) = arg {
                        end_opt = Some(eval_period_expr(self, &s)?);
                    }
                }
                "prefix" => {
                    if let Some(s) = arg {
                        let p = s.trim();
                        if !p.is_empty() {
                            prefix = p.to_string();
                        }
                    }
                }
                "static" => is_static = true,
                "double" => use_double = true,
                "vtol" | "ztol" | "ftol" | "tol" => {
                    if let Some(s) = arg {
                        tol = s.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid {nm}({s})")))?;
                    }
                }
                "iterate" | "iter" => {
                    if let Some(s) = arg {
                        max_iter = s.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid {nm}({s})")))?.max(1);
                    }
                }
                "log" | "nolog" => {}
                "simulate" | "sim" => {
                    let s = arg.unwrap_or_default();
                    let (sm, sopts) = super::fin_cmds::split_top_comma(&s);
                    let mut sim_betas = false;
                    let mut sim_errors = false;
                    for w in sm.split_whitespace() {
                        match w.to_ascii_lowercase().as_str() {
                            "betas" | "beta" => sim_betas = true,
                            "errors" | "error" => sim_errors = true,
                            other => return Err(rc_err(198, format!("unknown simulate() keyword '{other}'"))),
                        }
                    }
                    if !sim_betas && !sim_errors {
                        sim_betas = true;
                        sim_errors = true;
                    }
                    let mut stats_cfg: Vec<(SimStatKind, String)> = Vec::new();
                    let mut reps = 50usize;
                    for stok in super::fin_cmds::split_top_options(sopts) {
                        let (snm, sarg) = super::fin_cmds::opt_name_and_arg(&stok);
                        match snm.as_str() {
                            "reps" => {
                                if let Some(rs) = sarg {
                                    reps = rs.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid reps({rs})")))?.max(1);
                                }
                            }
                            "statistic" | "stat" => {
                                if let Some(st_raw) = sarg {
                                    let (stat_kind_s, stat_opts) = super::fin_cmds::split_top_comma(&st_raw);
                                    let sk = match stat_kind_s.trim().to_ascii_lowercase().as_str() {
                                        "" | "stddev" | "sd" => SimStatKind::Stddev,
                                        "mean" => SimStatKind::Mean,
                                        "variance" | "var" => SimStatKind::Variance,
                                        other => {
                                            return Err(rc_err(198, format!("unknown simulate() statistic '{other}'")));
                                        }
                                    };
                                    let mut pfx = match sk {
                                        SimStatKind::Stddev => "sd_".to_string(),
                                        SimStatKind::Mean => "mean_".to_string(),
                                        SimStatKind::Variance => "var_".to_string(),
                                    };
                                    for sttok in super::fin_cmds::split_top_options(stat_opts) {
                                        let (pnm, parg) = super::fin_cmds::opt_name_and_arg(&sttok);
                                        if pnm == "prefix" {
                                            if let Some(pv) = parg {
                                                let pt = pv.trim();
                                                if !pt.is_empty() {
                                                    pfx = pt.to_string();
                                                }
                                            }
                                        }
                                    }
                                    stats_cfg.push((sk, pfx));
                                }
                            }
                            _ => {}
                        }
                    }
                    if stats_cfg.is_empty() {
                        stats_cfg.push((SimStatKind::Stddev, "sd_".to_string()));
                    }
                    sim_cfg = Some((sim_betas, sim_errors, stats_cfg, reps));
                }
                other => return Err(rc_err(198, format!("option {other} not allowed in forecast solve"))),
            }
        }

        let active = self
            .forecast_models
            .active
            .clone()
            .ok_or_else(|| rc_err(301, "no forecast model is currently active; use forecast create"))?;
        let model = self
            .forecast_models
            .models
            .get(&active)
            .cloned()
            .ok_or_else(|| rc_err(301, format!("forecast model '{active}' not found")))?;
        if model.endog.is_empty() {
            return Err(rc_err(498, format!("forecast model '{}' has no equations", model.name)));
        }

        let tvar = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "time variable not set; use tsset"))?;
        let pvar = self.panel_var.clone();

        let (model_name, n_endog, begin_t, end_t, n_periods, tfmt, new_vars) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no variables defined"))?;
            let nrows = ds.row_count();
            if nrows == 0 {
                return Err(rc_err(2000, "no observations"));
            }

            let t_col = ds.column_index(&tvar)?;
            let tfmt = ds.variables[t_col].format.clone();
            let p_col = match pvar.as_deref() {
                Some(pv) => Some(ds.column_index(pv)?),
                None => None,
            };

            // Case-insensitive variable column lookup.
            let mut col_map: HashMap<String, usize> = HashMap::with_capacity(ds.variables.len());
            for (ci, vm) in ds.variables.iter().enumerate() {
                col_map.insert(vm.name.to_ascii_lowercase(), ci);
            }

            // Ensure output variables do not already exist or collide.
            let mut planned_outs = std::collections::HashSet::new();
            for ename in &model.endog {
                let out_name = format!("{prefix}{ename}");
                if ds.variable_index(&out_name).is_some() || !planned_outs.insert(out_name.to_ascii_lowercase()) {
                    return Err(rc_err(
                        110,
                        format!("variable {out_name} already defined"),
                    ));
                }
                if let Some((_, _, ref stats_cfg, _)) = sim_cfg {
                    for (_, stat_pfx) in stats_cfg {
                        let stat_name = format!("{stat_pfx}{ename}");
                        if ds.variable_index(&stat_name).is_some() || !planned_outs.insert(stat_name.to_ascii_lowercase()) {
                            return Err(rc_err(
                                110,
                                format!("variable {stat_name} already defined"),
                            ));
                        }
                    }
                }
            }

            // Collect rows with valid numeric time values sorted ascending.
            let mut time_rows: Vec<(f64, usize)> = Vec::with_capacity(nrows);
            for r in 0..nrows {
                if let Some(tv) = ds.rows[r][t_col].as_number() {
                    time_rows.push((tv, r));
                }
            }
            if time_rows.is_empty() {
                return Err(rc_err(2000, "no valid time observations"));
            }
            time_rows.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));

            let min_t = time_rows.first().unwrap().0;
            let max_t = time_rows.last().unwrap().0;
            let begin_t = begin_opt.unwrap_or(min_t);
            let end_t = end_opt.unwrap_or(max_t);
            if end_t < begin_t - 1e-9 {
                return Err(rc_err(198, "end() period precedes begin() period"));
            }

            let solve_rows: Vec<(f64, usize)> = time_rows
                .iter()
                .copied()
                .filter(|&(tv, _)| tv >= begin_t - 1e-9 && tv <= end_t + 1e-9)
                .collect();
            if solve_rows.is_empty() {
                return Err(rc_err(2000, "no observations in forecast period"));
            }
            let n_periods = solve_rows.len();

            // Map each endogenous variable (lowercase) to its index in `model.endog`.
            let n_endog = model.endog.len();
            let mut endog_map: HashMap<String, usize> = HashMap::with_capacity(n_endog);
            let mut endog_cols: Vec<Option<usize>> = Vec::with_capacity(n_endog);
            for (ei, ename) in model.endog.iter().enumerate() {
                let low = ename.to_ascii_lowercase();
                endog_map.insert(low.clone(), ei);
                endog_cols.push(col_map.get(&low).copied());
            }

            // Initialize forecast matrix: copy historical observed values for all rows;
            // periods > end_t will be overwritten with Missing when outputting.
            let mut sim_vals: Vec<Vec<f64>> = vec![vec![f64::NAN; nrows]; n_endog];
            for ei in 0..n_endog {
                if let Some(col) = endog_cols[ei] {
                    for (r, slot) in sim_vals[ei].iter_mut().enumerate() {
                        if let Some(v) = ds.rows[r][col].as_number() {
                            *slot = v;
                        }
                    }
                }
            }

            // Populate any DSGE equations via the Kalman filter first, preserving them
            // if non-DSGE equations (identities or linear equations) are also present.
            let mut dsge_endog = vec![false; n_endog];
            let begin_idx = time_rows
                .iter()
                .position(|&(tv, _)| tv >= begin_t - 1e-9)
                .unwrap_or(time_rows.len());
            for eq in &model.equations {
                if let ForecastEquation::Dsge(est) = eq {
                    let raw_pairs: Vec<(f64, Vec<Option<f64>>)> = time_rows
                        .iter()
                        .map(|&(tv, r)| {
                            let yrow = est
                                .model
                                .observed
                                .iter()
                                .map(|vname| {
                                    col_map
                                        .get(&vname.to_ascii_lowercase())
                                        .and_then(|&c| ds.rows[r][c].as_number())
                                        .filter(|x| x.is_finite())
                                })
                                .collect();
                            (tv, yrow)
                        })
                        .collect();
                    let (y_all, kf_pos) =
                        super::dsge_cmds::pad_ts_gaps(&raw_pairs, est.model.observed.len());
                    let dynamic_from = if is_static {
                        None
                    } else {
                        kf_pos.get(begin_idx).copied()
                    };
                    let kf = crate::dsge::kalman_filter(
                        &est.model,
                        &est.sol,
                        &y_all,
                        &est.means,
                        dynamic_from,
                        true,
                    )?;
                    for (ti, &(tv, r)) in time_rows.iter().enumerate() {
                        if tv > end_t + 1e-9 {
                            continue;
                        }
                        let pos = kf_pos[ti];
                        for (j, vname) in est.model.observed.iter().enumerate() {
                            if let Some(ei) = model
                                .endog
                                .iter()
                                .position(|e| e.eq_ignore_ascii_case(vname))
                            {
                                sim_vals[ei][r] = if ti < begin_idx {
                                    raw_pairs[ti].1[j].unwrap_or(f64::NAN)
                                } else {
                                    kf.y_pred[pos][j]
                                };
                                dsge_endog[ei] = true;
                            }
                        }
                    }
                }
            }
            let has_non_dsge = model
                .equations
                .iter()
                .any(|eq| !matches!(eq, ForecastEquation::Dsge(_)));

            // Time-offset lookup matching Stata's `eval_ts_op`.
            let lookup_time_row = |row: usize, delta: f64| -> Option<usize> {
                let t_cur = ds.rows[row][t_col].as_number()?;
                if delta == 0.0 {
                    return Some(row);
                }
                let target_t = t_cur + delta;
                if let Some(pc) = p_col {
                    let p_cur = &ds.rows[row][pc];
                    if delta < 0.0 {
                        let mut r = row;
                        while r > 0 {
                            r -= 1;
                            if compare_cells(&ds.rows[r][pc], p_cur) != std::cmp::Ordering::Equal {
                                break;
                            }
                            if let Some(tr) = ds.rows[r][t_col].as_number() {
                                if (tr - target_t).abs() < 1e-9 {
                                    return Some(r);
                                }
                                if tr < target_t - 1e-9 {
                                    break;
                                }
                            }
                        }
                    } else {
                        let mut r = row + 1;
                        while r < nrows {
                            if compare_cells(&ds.rows[r][pc], p_cur) != std::cmp::Ordering::Equal {
                                break;
                            }
                            if let Some(tr) = ds.rows[r][t_col].as_number() {
                                if (tr - target_t).abs() < 1e-9 {
                                    return Some(r);
                                }
                                if tr > target_t + 1e-9 {
                                    break;
                                }
                            }
                            r += 1;
                        }
                    }
                    None
                } else {
                    let idx = time_rows.partition_point(|&(tv, _)| tv < target_t - 1e-9);
                    time_rows
                        .get(idx)
                        .filter(|&&(tv, _)| (tv - target_t).abs() < 1e-9)
                        .map(|&(_, r)| r)
                }
            };

            // Resolve equation target indices up front.
            let eq_targets: Vec<usize> = model
                .equations
                .iter()
                .map(|eq| {
                    endog_map
                        .get(&eq.depvar().to_ascii_lowercase())
                        .copied()
                        .ok_or_else(|| {
                            rc_err(
                                498,
                                format!("internal error: equation target '{}' missing", eq.depvar()),
                            )
                        })
                })
                .collect::<Result<Vec<_>, _>>()?;

            // Helper to compute d-th difference of a token/endog series at `row`.
            let eval_diff_endog = |vals: &[Vec<f64>], ei: usize, row: usize, d: usize, use_obs: bool| -> f64 {
                let mut acc = 0.0_f64;
                for j in 0..=d {
                    let tr = match lookup_time_row(row, -(j as f64)) {
                        Some(r) => r,
                        None => return f64::NAN,
                    };
                    let v = if use_obs {
                        endog_cols[ei]
                            .and_then(|c| ds.rows[tr][c].as_number())
                            .unwrap_or(vals[ei][tr])
                    } else {
                        vals[ei][tr]
                    };
                    if !v.is_finite() {
                        return f64::NAN;
                    }
                    let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                    acc += sign * binom_coeff(d, j) * v;
                }
                acc
            };
            let eval_diff_exog = |vals: &[Vec<f64>], tok: &str, row: usize, d: usize, force_static: bool| -> f64 {
                let mut acc = 0.0_f64;
                for j in 0..=d {
                    let tr = match lookup_time_row(row, -(j as f64)) {
                        Some(r) => r,
                        None => return f64::NAN,
                    };
                    let v = resolve_forecast_token(
                        tok,
                        tr,
                        force_static,
                        vals,
                        &endog_map,
                        &col_map,
                        ds,
                        &lookup_time_row,
                    );
                    if !v.is_finite() {
                        return f64::NAN;
                    }
                    let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                    acc += sign * binom_coeff(d, j) * v;
                }
                acc
            };
            let arima_mean_at = |vals: &[Vec<f64>], mu: f64, exog_names: &[String], exog_betas: &[f64], row: usize, d: usize, force_static: bool| -> f64 {
                let mut m = mu;
                for (en, &eb) in exog_names.iter().zip(exog_betas.iter()) {
                    let xv = eval_diff_exog(vals, en, row, d, force_static);
                    if !xv.is_finite() {
                        return f64::NAN;
                    }
                    m += eb * xv;
                }
                m
            };

            // Precompute historical innovations for any ARIMA equations.
            let n_eqs = model.equations.len();
            let mut arima_hist_eps: Vec<Vec<f64>> = vec![vec![0.0; nrows]; n_eqs];
            for (eq_idx, eq) in model.equations.iter().enumerate() {
                if let ForecastEquation::Arima {
                    d, exog_names, exog_betas, mu, ar_lags, ar_coefs, ma_lags, ma_coefs, ..
                } = eq
                {
                    let target_ei = eq_targets[eq_idx];
                    for &(_, row) in &time_rows {
                        let z_cur = eval_diff_endog(&sim_vals, target_ei, row, *d, false);
                        let mean_cur = arima_mean_at(&sim_vals, *mu, exog_names, exog_betas, row, *d, false);
                        if !z_cur.is_finite() || !mean_cur.is_finite() {
                            arima_hist_eps[eq_idx][row] = 0.0;
                            continue;
                        }
                        let mut pred = mean_cur;
                        for (&lag, &phi) in ar_lags.iter().zip(ar_coefs.iter()) {
                            if let Some(pr) = lookup_time_row(row, -(lag as f64)) {
                                let zp = eval_diff_endog(&sim_vals, target_ei, pr, *d, false);
                                let mp = arima_mean_at(&sim_vals, *mu, exog_names, exog_betas, pr, *d, false);
                                if zp.is_finite() && mp.is_finite() {
                                    pred += phi * (zp - mp);
                                }
                            }
                        }
                        for (&lag, &theta) in ma_lags.iter().zip(ma_coefs.iter()) {
                            if let Some(pr) = lookup_time_row(row, -(lag as f64)) {
                                pred += theta * arima_hist_eps[eq_idx][pr];
                            }
                        }
                        arima_hist_eps[eq_idx][row] = z_cur - pred;
                    }
                }
            }

            if has_non_dsge {
            // Solve period-by-period in ascending time order using Gauss-Seidel.
            for &(t_val, row) in &solve_rows {
                // Ensure starting guesses for non-DSGE endogenous vars in this row are finite.
                for (ei, vals) in sim_vals.iter_mut().enumerate() {
                    if dsge_endog[ei] {
                        continue;
                    }
                    if !vals[row].is_finite() {
                        let prev = lookup_time_row(row, -1.0)
                            .map(|pr| vals[pr])
                            .filter(|v| v.is_finite())
                            .unwrap_or(0.0);
                        vals[row] = prev;
                    }
                }

                let mut converged = false;
                let mut any_nan_final = false;
                let mut damping = 1.0_f64;
                let mut prev_max_diff = f64::INFINITY;
                let mut diverged_streak = 0usize;

                for iter in 0..max_iter {
                    let mut max_diff = 0.0_f64;
                    let mut any_nan = false;

                    for (eq_idx, eq) in model.equations.iter().enumerate() {
                        if matches!(eq, ForecastEquation::Dsge(_)) {
                            continue;
                        }
                        let target_ei = eq_targets[eq_idx];
                        let old_val = sim_vals[target_ei][row];

                        let resolve_tok = |tok: &str| -> f64 {
                            resolve_forecast_token(
                                tok,
                                row,
                                is_static,
                                &sim_vals,
                                &endog_map,
                                &col_map,
                                ds,
                                &lookup_time_row,
                            )
                        };

                        let raw_new = match eq {
                            ForecastEquation::Linear { terms, .. } => {
                                let mut acc = 0.0_f64;
                                for (tname, coef) in terms {
                                    if tname == "_cons" {
                                        acc += coef;
                                    } else {
                                        let v = resolve_tok(tname);
                                        if !v.is_finite() {
                                            acc = f64::NAN;
                                            break;
                                        }
                                        acc += coef * v;
                                    }
                                }
                                acc
                            }
                            ForecastEquation::Identity { expr, .. } => eval_expr(expr, &resolve_tok),
                            ForecastEquation::Arima {
                                d, exog_names, exog_betas, mu, ar_lags, ar_coefs, ma_lags, ma_coefs, ..
                            } => {
                                let mean_cur = arima_mean_at(&sim_vals, *mu, exog_names, exog_betas, row, *d, is_static);
                                if !mean_cur.is_finite() {
                                    f64::NAN
                                } else {
                                    let mut z_pred = mean_cur;
                                    for (&lag, &phi) in ar_lags.iter().zip(ar_coefs.iter()) {
                                        if let Some(pr) = lookup_time_row(row, -(lag as f64)) {
                                            let zp = eval_diff_endog(&sim_vals, target_ei, pr, *d, is_static);
                                            let mp = arima_mean_at(&sim_vals, *mu, exog_names, exog_betas, pr, *d, is_static);
                                            if zp.is_finite() && mp.is_finite() {
                                                z_pred += phi * (zp - mp);
                                            }
                                        }
                                    }
                                    for (&lag, &theta) in ma_lags.iter().zip(ma_coefs.iter()) {
                                        if let Some(pr) = lookup_time_row(row, -(lag as f64)) {
                                            z_pred += theta * arima_hist_eps[eq_idx][pr];
                                        }
                                    }
                                    arima_hist_eps[eq_idx][row] = 0.0;
                                    let mut y_pred = z_pred;
                                    for j in 1..=*d {
                                        if let Some(pr) = lookup_time_row(row, -(j as f64)) {
                                            let prev = if is_static {
                                                endog_cols[target_ei]
                                                    .and_then(|c| ds.rows[pr][c].as_number())
                                                    .unwrap_or(sim_vals[target_ei][pr])
                                            } else {
                                                sim_vals[target_ei][pr]
                                            };
                                            if !prev.is_finite() {
                                                y_pred = f64::NAN;
                                                break;
                                            }
                                            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                                            y_pred -= sign * binom_coeff(*d, j) * prev;
                                        } else {
                                            y_pred = f64::NAN;
                                            break;
                                        }
                                    }
                                    y_pred
                                }
                            }
                            ForecastEquation::Dsge(_) => continue,
                        };

                        if !raw_new.is_finite() {
                            any_nan = true;
                            sim_vals[target_ei][row] = f64::NAN;
                            continue;
                        }

                        let updated = if old_val.is_finite() && damping < 1.0 {
                            damping * raw_new + (1.0 - damping) * old_val
                        } else {
                            raw_new
                        };
                        let diff = if old_val.is_finite() {
                            (raw_new - old_val).abs()
                        } else {
                            f64::INFINITY
                        };
                        if diff > max_diff {
                            max_diff = diff;
                        }
                        sim_vals[target_ei][row] = updated;
                    }

                    if any_nan {
                        any_nan_final = true;
                        break;
                    }
                    if max_diff <= tol {
                        converged = true;
                        break;
                    }
                    if iter > 20 && max_diff > prev_max_diff * 1.01 {
                        diverged_streak += 1;
                        if diverged_streak >= 3 && damping > 0.1 {
                            damping *= 0.5;
                            diverged_streak = 0;
                        }
                    } else {
                        diverged_streak = 0;
                    }
                    prev_max_diff = max_diff;
                }

                if !converged && !any_nan_final {
                    return Err(rc_err(
                        498,
                        format!(
                            "forecast solve did not converge in period {} (max_iter={max_iter})",
                            fmt_period(t_val)
                        ),
                    ));
                }
            }
            }

            // Build output variable columns:
            // - For t <= end_t: historical (t < begin_t) or solved (begin_t <= t <= end_t)
            // - For t > end_t: missing
            let mut new_vars: Vec<(String, Vec<Cell>)> = Vec::with_capacity(n_endog * 2);
            for (ei, ename) in model.endog.iter().enumerate() {
                let out_name = format!("{prefix}{ename}");
                let mut cells = Vec::with_capacity(nrows);
                for (r, &v) in sim_vals[ei].iter().enumerate() {
                    let t_opt = ds.rows[r][t_col].as_number();
                    let in_range = t_opt.map(|tv| tv <= end_t + 1e-9).unwrap_or(false);
                    if in_range && v.is_finite() {
                        cells.push(Cell::Number(v));
                    } else {
                        cells.push(Cell::Missing);
                    }
                }
                new_vars.push((out_name, cells));
            }

            // Optional Monte Carlo simulation for stddev/mean/variance forecast intervals.
            if let Some((sim_betas, sim_errors, ref stats_cfg, reps)) = sim_cfg {
                let draw_std_normal = |rng: &std::cell::RefCell<crate::rng::Mt64>| -> f64 {
                    let u1 = ((rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).max(1e-300);
                    let u2 = (rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
                };
                let make_chol = |v: &[Vec<f64>]| -> Option<Vec<Vec<f64>>> {
                    if v.is_empty() || !sim_betas {
                        return None;
                    }
                    let k = v.len();
                    let mut sym = vec![vec![0.0_f64; k]; k];
                    for i in 0..k {
                        for j in 0..k {
                            sym[i][j] = 0.5 * (v[i][j] + v[j][i]);
                        }
                    }
                    Some(crate::bayes::cholesky_jitter(&sym))
                };
                // Symmetrized Cholesky factor of parameter covariance per ARIMA or Linear equation.
                let chols: Vec<Option<Vec<Vec<f64>>>> = model
                    .equations
                    .iter()
                    .map(|eq| match eq {
                        ForecastEquation::Arima { v, .. } => make_chol(v),
                        ForecastEquation::Linear { vcov: Some(v), .. } => make_chol(v),
                        _ => None,
                    })
                    .collect();

                let n_sr = solve_rows.len();
                let mut sum_v = vec![vec![0.0_f64; n_sr]; n_endog];
                let mut sum_v2 = vec![vec![0.0_f64; n_sr]; n_endog];
                let mut count_v = vec![vec![0usize; n_sr]; n_endog];
                for _rep in 0..reps {
                    let mut rep_vals = vec![vec![f64::NAN; nrows]; n_endog];
                    for ei in 0..n_endog {
                        if let Some(col) = endog_cols[ei] {
                            for (r, slot) in rep_vals[ei].iter_mut().enumerate() {
                                if let Some(v) = ds.rows[r][col].as_number() {
                                    *slot = v;
                                }
                            }
                        }
                    }
                    let mut rep_eps = arima_hist_eps.clone();
                    // Draw equation parameters once per replication.
                    type DrawnArima = (f64, Vec<f64>, Vec<f64>, Vec<f64>, f64);
                    let mut drawn_arima: Vec<Option<DrawnArima>> = Vec::with_capacity(n_eqs);
                    let mut drawn_linear: Vec<Option<Vec<f64>>> = Vec::with_capacity(n_eqs);
                    for (eq_idx, eq) in model.equations.iter().enumerate() {
                        match eq {
                            ForecastEquation::Arima {
                                exog_names, exog_betas, mu, has_const, ar_lags, ar_coefs, ma_lags, ma_coefs, sigma, b, param_labels, ..
                            } => {
                                let mut b_r = b.clone();
                                if let Some(ref l_mat) = chols[eq_idx] {
                                    let k = b.len();
                                    let z: Vec<f64> = (0..k).map(|_| draw_std_normal(&self.rng_state)).collect();
                                    for i in 0..k {
                                        let mut step = 0.0;
                                        for j in 0..=i {
                                            step += l_mat[i][j] * z[j];
                                        }
                                        b_r[i] += step;
                                    }
                                }
                                let mut mu_r = *mu;
                                let mut eb_r = exog_betas.clone();
                                let mut ar_r = ar_coefs.clone();
                                let mut ma_r = ma_coefs.clone();
                                let mut sig_r = *sigma;
                                for (j, (eq_lbl, col_lbl)) in param_labels.iter().enumerate() {
                                    if eq_lbl == "/" && col_lbl == "sigma" {
                                        sig_r = b_r[j].abs().max(1e-8);
                                    } else if *has_const && col_lbl == "_cons" && eq_lbl != "ARMA" {
                                        mu_r = b_r[j];
                                    } else if eq_lbl == "ARMA" {
                                        if let Some(ls) = col_lbl.strip_suffix(".ar") {
                                            if let Ok(lv) = ls.trim_start_matches('L').parse::<usize>() {
                                                if let Some(pos) = ar_lags.iter().position(|&x| x == lv) {
                                                    ar_r[pos] = b_r[j];
                                                }
                                            }
                                        } else if let Some(ls) = col_lbl.strip_suffix(".ma") {
                                            if let Ok(lv) = ls.trim_start_matches('L').parse::<usize>() {
                                                if let Some(pos) = ma_lags.iter().position(|&x| x == lv) {
                                                    ma_r[pos] = b_r[j];
                                                }
                                            }
                                        }
                                    } else if let Some(pos) = exog_names.iter().position(|x| x.eq_ignore_ascii_case(col_lbl)) {
                                        eb_r[pos] = b_r[j];
                                    }
                                }
                                drawn_arima.push(Some((mu_r, eb_r, ar_r, ma_r, sig_r)));
                                drawn_linear.push(None);
                            }
                            ForecastEquation::Linear { terms, .. } => {
                                let mut coefs_r: Vec<f64> = terms.iter().map(|(_, c)| *c).collect();
                                if let Some(ref l_mat) = chols[eq_idx] {
                                    let k = coefs_r.len();
                                    let z: Vec<f64> = (0..k).map(|_| draw_std_normal(&self.rng_state)).collect();
                                    for i in 0..k {
                                        let mut step = 0.0;
                                        for j in 0..=i {
                                            step += l_mat[i][j] * z[j];
                                        }
                                        coefs_r[i] += step;
                                    }
                                }
                                drawn_arima.push(None);
                                drawn_linear.push(Some(coefs_r));
                            }
                            ForecastEquation::Identity { .. } | ForecastEquation::Dsge(_) => {
                                drawn_arima.push(None);
                                drawn_linear.push(None);
                            }
                        }
                    }

                    for (sr_i, &(_, row)) in solve_rows.iter().enumerate() {
                        for (eq_idx, eq) in model.equations.iter().enumerate() {
                            if matches!(eq, ForecastEquation::Dsge(_)) {
                                continue;
                            }
                            let target_ei = eq_targets[eq_idx];
                            if let ForecastEquation::Arima { d, exog_names, ar_lags, ma_lags, .. } = eq {
                                let (mu_r, ref eb_r, ref ar_r, ref ma_r, sig_r) =
                                    *drawn_arima[eq_idx].as_ref().unwrap();
                                let mean_cur = arima_mean_at(&rep_vals, mu_r, exog_names, eb_r, row, *d, is_static);
                                let mut z_pred = mean_cur;
                                if z_pred.is_finite() {
                                    for (&lag, &phi) in ar_lags.iter().zip(ar_r.iter()) {
                                        if let Some(pr) = lookup_time_row(row, -(lag as f64)) {
                                            let zp = eval_diff_endog(&rep_vals, target_ei, pr, *d, is_static);
                                            let mp = arima_mean_at(&rep_vals, mu_r, exog_names, eb_r, pr, *d, is_static);
                                            if zp.is_finite() && mp.is_finite() {
                                                z_pred += phi * (zp - mp);
                                            }
                                        }
                                    }
                                    for (&lag, &theta) in ma_lags.iter().zip(ma_r.iter()) {
                                        if let Some(pr) = lookup_time_row(row, -(lag as f64)) {
                                            z_pred += theta * rep_eps[eq_idx][pr];
                                        }
                                    }
                                }
                                let e_t = if sim_errors {
                                    sig_r * draw_std_normal(&self.rng_state)
                                } else {
                                    0.0
                                };
                                rep_eps[eq_idx][row] = e_t;
                                let mut val = z_pred + e_t;
                                if val.is_finite() {
                                    for j in 1..=*d {
                                        if let Some(pr) = lookup_time_row(row, -(j as f64)) {
                                            let prev = if is_static {
                                                endog_cols[target_ei]
                                                    .and_then(|c| ds.rows[pr][c].as_number())
                                                    .unwrap_or(rep_vals[target_ei][pr])
                                            } else {
                                                rep_vals[target_ei][pr]
                                            };
                                            if !prev.is_finite() {
                                                val = f64::NAN;
                                                break;
                                            }
                                            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                                            val -= sign * binom_coeff(*d, j) * prev;
                                        } else {
                                            val = f64::NAN;
                                            break;
                                        }
                                    }
                                }
                                rep_vals[target_ei][row] = val;
                                if val.is_finite() {
                                    sum_v[target_ei][sr_i] += val;
                                    sum_v2[target_ei][sr_i] += val * val;
                                    count_v[target_ei][sr_i] += 1;
                                }
                            } else {
                                let resolve_tok = |tok: &str| -> f64 {
                                    resolve_forecast_token(
                                        tok,
                                        row,
                                        is_static,
                                        &rep_vals,
                                        &endog_map,
                                        &col_map,
                                        ds,
                                        &lookup_time_row,
                                    )
                                };
                                let val = match eq {
                                    ForecastEquation::Linear { terms, rmse, .. } => {
                                        let coefs_r = drawn_linear[eq_idx].as_ref().unwrap();
                                        let mut acc = 0.0_f64;
                                        for ((t, _), &c) in terms.iter().zip(coefs_r.iter()) {
                                            if t == "_cons" {
                                                acc += c;
                                            } else {
                                                let v = resolve_tok(t);
                                                if !v.is_finite() {
                                                    acc = f64::NAN;
                                                    break;
                                                }
                                                acc += c * v;
                                            }
                                        }
                                        if acc.is_finite() && sim_errors {
                                            if let Some(s) = rmse {
                                                acc += s * draw_std_normal(&self.rng_state);
                                            }
                                        }
                                        acc
                                    }
                                    ForecastEquation::Identity { expr, .. } => eval_expr(expr, &resolve_tok),
                                    ForecastEquation::Arima { .. } | ForecastEquation::Dsge(_) => unreachable!(),
                                };
                                rep_vals[target_ei][row] = val;
                                if val.is_finite() {
                                    sum_v[target_ei][sr_i] += val;
                                    sum_v2[target_ei][sr_i] += val * val;
                                    count_v[target_ei][sr_i] += 1;
                                }
                            }
                        }
                    }
                }
                for (sk, stat_pfx) in stats_cfg {
                    for (ei, ename) in model.endog.iter().enumerate() {
                        let out_name = format!("{stat_pfx}{ename}");
                        let mut cells = vec![Cell::Missing; nrows];
                        for (sr_i, &(_, row)) in solve_rows.iter().enumerate() {
                            let cnt = count_v[ei][sr_i];
                            if cnt == 0 {
                                continue;
                            }
                            let cf = cnt as f64;
                            let m = sum_v[ei][sr_i] / cf;
                            let var = if cnt > 1 {
                                ((sum_v2[ei][sr_i] - cf * m * m) / (cf - 1.0)).max(0.0)
                            } else {
                                0.0
                            };
                            let val = match sk {
                                SimStatKind::Stddev => var.sqrt(),
                                SimStatKind::Mean => m,
                                SimStatKind::Variance => var,
                            };
                            cells[row] = Cell::Number(val);
                        }
                        new_vars.push((out_name, cells));
                    }
                }
            }

            (model.name.clone(), n_endog, begin_t, end_t, n_periods, tfmt, new_vars)
        };

        let _ = use_double;
        let store_type = VariableType::Double;
        if let Some(ds) = self.dataset.as_mut() {
            for (out_name, cells) in new_vars {
                ds.add_variable(out_name, store_type, cells)?;
            }
        }
        self.data_changed = true;

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("prefix".to_string(), Cell::String(prefix.clone()));
        self.r_results
            .insert("model".to_string(), Cell::String(model_name.clone()));
        self.r_results
            .insert("begin".to_string(), Cell::Number(begin_t));
        self.r_results
            .insert("end".to_string(), Cell::Number(end_t));
        self.r_results
            .insert("n_endog".to_string(), Cell::Number(n_endog as f64));
        self.r_results
            .insert("n_periods".to_string(), Cell::Number(n_periods as f64));

        if !quiet {
            let kind = if is_static { "static" } else { "dynamic" };
            let fmt_tv = |v: f64| -> String {
                if !tfmt.is_empty() && tfmt.starts_with('%') {
                    crate::expression::format_with_stata_fmt_in_dir(v, &tfmt, Some(&self.cwd))
                } else {
                    fmt_period(v)
                }
            };
            let var_word = if n_endog == 1 { "variable" } else { "variables" };
            println!("Computing {kind} forecasts for model {model_name}.");
            println!("Starting period:  {}", fmt_tv(begin_t));
            println!("Ending period:    {}", fmt_tv(end_t));
            println!("Forecast prefix:  {prefix}");
            println!("Forecast {n_endog} {var_word} spanning {n_periods} periods.");
        }
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
fn resolve_forecast_token<F>(
    token: &str,
    row: usize,
    is_static: bool,
    sim_vals: &[Vec<f64>],
    endog_map: &HashMap<String, usize>,
    col_map: &HashMap<String, usize>,
    ds: &Dataset,
    lookup_time_row: &F,
) -> f64
where
    F: Fn(usize, f64) -> Option<usize>,
{
    let lookup_val = |var_low: &str, target_row: usize, force_observed: bool| -> f64 {
        if !force_observed {
            if let Some(&eidx) = endog_map.get(var_low) {
                return sim_vals[eidx][target_row];
            }
        }
        if let Some(&col) = col_map.get(var_low) {
            ds.rows[target_row][col].as_number().unwrap_or(f64::NAN)
        } else {
            f64::NAN
        }
    };

    if let Some((op, order, base)) = parse_ts_op(token) {
        let base_low = base.to_ascii_lowercase();
        match op {
            'L' => match lookup_time_row(row, -(order as f64)) {
                Some(tr) => lookup_val(&base_low, tr, is_static),
                None => f64::NAN,
            },
            'F' => match lookup_time_row(row, order as f64) {
                Some(tr) => lookup_val(&base_low, tr, is_static),
                None => f64::NAN,
            },
            'S' => {
                let cur = lookup_val(&base_low, row, false);
                let prev = match lookup_time_row(row, -(order as f64)) {
                    Some(tr) => lookup_val(&base_low, tr, is_static),
                    None => f64::NAN,
                };
                if cur.is_finite() && prev.is_finite() {
                    cur - prev
                } else {
                    f64::NAN
                }
            }
            'D' => {
                let mut acc = 0.0_f64;
                for j in 0..=order {
                    let tr = match lookup_time_row(row, -(j as f64)) {
                        Some(r) => r,
                        None => return f64::NAN,
                    };
                    let v = lookup_val(&base_low, tr, j > 0 && is_static);
                    if !v.is_finite() {
                        return f64::NAN;
                    }
                    let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
                    acc += sign * binom_coeff(order, j) * v;
                }
                acc
            }
            _ => f64::NAN,
        }
    } else {
        lookup_val(&token.to_ascii_lowercase(), row, false)
    }
}
