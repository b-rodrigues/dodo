//! Pure-Rust engine for linear (`dsge`) and nonlinear (`dsgenl`) dynamic
//! stochastic general equilibrium models.
//!
//! Implements:
//! - Equation AST parsing with `{param}` / `{param=init}` and `F.` lead operator
//! - Forward-mode automatic differentiation for exact analytical Jacobians
//! - Steady-state Newton–Raphson solver for `dsgenl`
//! - Moler–Stewart real generalized Schur (QZ) decomposition with infinite-eigenvalue
//!   deflation and Kågström–Poromaa block reordering
//! - Klein (2000) rational expectations solver (`y_t = G x_t`, `x_{t+1} = H x_t + M e_{t+1}`)
//! - Stationary discrete Lyapunov solver (doubling + Kronecker fallback)
//! - Exact Gaussian Kalman filter log-likelihood, one-step/filtered/dynamic predictions, and RMSEs
//! - Theoretical control autocovariances and impulse–response functions
//! - Iskrev (2010) local identification diagnostic via SVD
//! - Constrained ML optimizer (`bfgs` -> modified `nr`) with OIM and robust sandwich VCE

#![allow(clippy::needless_range_loop)]
//! - Delta-method covariance propagation

use std::collections::HashMap;

use crate::mata::{svd_decomp, Mat};
use crate::output::println;
use crate::regression::{normal_cdf, normal_inv_cdf, solve_linear_system};

// ---------------------------------------------------------------------------
// AST & Forward-Mode Dual Numbers
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DsgeKind {
    Linear,
    Nonlinear,
}

#[derive(Debug, Clone)]
pub enum Expr {
    Const(f64),
    Param(usize),
    /// Variable reference: `slot` in `0..n_vars` (ordered `[states..., controls...]`).
    Var {
        slot: usize,
        lead: bool,
    },
    Neg(Box<Expr>),
    Add(Box<Expr>, Box<Expr>),
    Sub(Box<Expr>, Box<Expr>),
    Mul(Box<Expr>, Box<Expr>),
    Div(Box<Expr>, Box<Expr>),
    Pow(Box<Expr>, Box<Expr>),
    Func {
        name: String,
        arg: Box<Expr>,
    },
}

#[derive(Debug, Clone)]
struct RawExprParser<'a> {
    bytes: &'a [u8],
    pos: usize,
}

#[derive(Debug, Clone)]
enum RawExpr {
    Const(f64),
    Param { name: String, init: Option<f64> },
    Var { name: String, lead: bool },
    Neg(Box<RawExpr>),
    Add(Box<RawExpr>, Box<RawExpr>),
    Sub(Box<RawExpr>, Box<RawExpr>),
    Mul(Box<RawExpr>, Box<RawExpr>),
    Div(Box<RawExpr>, Box<RawExpr>),
    Pow(Box<RawExpr>, Box<RawExpr>),
    Func { name: String, arg: Box<RawExpr> },
}

impl<'a> RawExprParser<'a> {
    fn new(input: &'a str) -> Self {
        Self {
            bytes: input.as_bytes(),
            pos: 0,
        }
    }

    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip_ws();
        self.bytes.get(self.pos).copied()
    }

    fn parse_all(&mut self) -> Result<RawExpr, String> {
        let e = self.parse_add_sub()?;
        self.skip_ws();
        if self.pos < self.bytes.len() {
            let rem = String::from_utf8_lossy(&self.bytes[self.pos..]);
            return Err(format!("r(198): unexpected token in DSGE expression: '{rem}'"));
        }
        Ok(e)
    }

    fn parse_add_sub(&mut self) -> Result<RawExpr, String> {
        let mut left = self.parse_mul_div()?;
        loop {
            match self.peek() {
                Some(b'+') => {
                    self.pos += 1;
                    let right = self.parse_mul_div()?;
                    left = RawExpr::Add(Box::new(left), Box::new(right));
                }
                Some(b'-') => {
                    self.pos += 1;
                    let right = self.parse_mul_div()?;
                    left = RawExpr::Sub(Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_mul_div(&mut self) -> Result<RawExpr, String> {
        let mut left = self.parse_unary()?;
        loop {
            match self.peek() {
                Some(b'*') => {
                    self.pos += 1;
                    let right = self.parse_unary()?;
                    left = RawExpr::Mul(Box::new(left), Box::new(right));
                }
                Some(b'/') => {
                    self.pos += 1;
                    let right = self.parse_unary()?;
                    left = RawExpr::Div(Box::new(left), Box::new(right));
                }
                _ => break,
            }
        }
        Ok(left)
    }

    fn parse_unary(&mut self) -> Result<RawExpr, String> {
        match self.peek() {
            Some(b'+') => {
                self.pos += 1;
                self.parse_unary()
            }
            Some(b'-') => {
                self.pos += 1;
                let inner = self.parse_unary()?;
                Ok(RawExpr::Neg(Box::new(inner)))
            }
            _ => self.parse_pow(),
        }
    }

    fn parse_pow(&mut self) -> Result<RawExpr, String> {
        let base = self.parse_primary()?;
        if matches!(self.peek(), Some(b'^')) {
            self.pos += 1;
            let exp = self.parse_unary()?;
            return Ok(RawExpr::Pow(Box::new(base), Box::new(exp)));
        }
        Ok(base)
    }

    fn parse_primary(&mut self) -> Result<RawExpr, String> {
        match self.peek() {
            Some(b'(') => {
                self.pos += 1;
                let inner = self.parse_add_sub()?;
                if self.peek() != Some(b')') {
                    return Err("r(198): unmatched '(' in DSGE expression".to_string());
                }
                self.pos += 1;
                Ok(inner)
            }
            Some(b'{') => self.parse_param(),
            Some(c) if c.is_ascii_digit() || c == b'.' => self.parse_number(),
            Some(c) if c.is_ascii_alphabetic() || c == b'_' => self.parse_ident_or_func(),
            Some(c) => Err(format!(
                "r(198): unexpected character '{}' in DSGE expression",
                c as char
            )),
            None => Err("r(198): unexpected end of DSGE expression".to_string()),
        }
    }

    fn parse_param(&mut self) -> Result<RawExpr, String> {
        self.pos += 1; // skip '{'
        let start = self.pos;
        while self.pos < self.bytes.len() && self.bytes[self.pos] != b'}' {
            self.pos += 1;
        }
        if self.pos >= self.bytes.len() {
            return Err("r(198): unmatched '{' in DSGE parameter".to_string());
        }
        let body = String::from_utf8_lossy(&self.bytes[start..self.pos])
            .trim()
            .to_string();
        self.pos += 1; // skip '}'
        if body.is_empty() {
            return Err("r(198): empty parameter name '{}'".to_string());
        }
        if let Some((nm, iv)) = body.split_once('=') {
            let name = nm.trim().to_string();
            if !is_valid_ident(&name) {
                return Err(format!("r(198): invalid parameter name '{name}'"));
            }
            let init = iv
                .trim()
                .parse::<f64>()
                .map_err(|_| format!("r(198): invalid initial value '{}' for parameter {{{name}}}", iv.trim()))?;
            Ok(RawExpr::Param {
                name,
                init: Some(init),
            })
        } else {
            if !is_valid_ident(&body) {
                return Err(format!("r(198): invalid parameter name '{body}'"));
            }
            Ok(RawExpr::Param {
                name: body,
                init: None,
            })
        }
    }

    fn parse_number(&mut self) -> Result<RawExpr, String> {
        let start = self.pos;
        while self.pos < self.bytes.len()
            && (self.bytes[self.pos].is_ascii_digit() || self.bytes[self.pos] == b'.')
        {
            self.pos += 1;
        }
        if self.pos < self.bytes.len() && matches!(self.bytes[self.pos], b'e' | b'E') {
            self.pos += 1;
            if self.pos < self.bytes.len() && matches!(self.bytes[self.pos], b'+' | b'-') {
                self.pos += 1;
            }
            while self.pos < self.bytes.len() && self.bytes[self.pos].is_ascii_digit() {
                self.pos += 1;
            }
        }
        let s = std::str::from_utf8(&self.bytes[start..self.pos])
            .map_err(|_| "r(198): invalid number".to_string())?;
        let val = s
            .parse::<f64>()
            .map_err(|_| format!("r(198): invalid number '{s}'"))?;
        Ok(RawExpr::Const(val))
    }

    fn parse_ident_or_func(&mut self) -> Result<RawExpr, String> {
        let start = self.pos;
        while self.pos < self.bytes.len()
            && (self.bytes[self.pos].is_ascii_alphanumeric() || self.bytes[self.pos] == b'_')
        {
            self.pos += 1;
        }
        let first = String::from_utf8_lossy(&self.bytes[start..self.pos]).to_string();

        // Check time-series operator `op.var`
        if self.pos < self.bytes.len() && self.bytes[self.pos] == b'.' {
            let op_low = first.to_ascii_lowercase();
            if op_low != "f" && op_low != "f1" {
                return Err(format!(
                    "r(198): time-series operator '{first}.' is not allowed in DSGE equations"
                ));
            }
            self.pos += 1; // skip '.'
            let vstart = self.pos;
            while self.pos < self.bytes.len()
                && (self.bytes[self.pos].is_ascii_alphanumeric() || self.bytes[self.pos] == b'_')
            {
                self.pos += 1;
            }
            let vname = String::from_utf8_lossy(&self.bytes[vstart..self.pos]).to_string();
            if !is_valid_ident(&vname) {
                return Err(format!("r(198): invalid variable name after '{first}.'"));
            }
            return Ok(RawExpr::Var {
                name: vname,
                lead: true,
            });
        }

        // Check function call `fn(arg)`
        if self.peek() == Some(b'(') {
            let fn_low = first.to_ascii_lowercase();
            if !matches!(
                fn_low.as_str(),
                "ln" | "log"
                    | "exp"
                    | "sqrt"
                    | "abs"
                    | "log10"
                    | "sin"
                    | "cos"
                    | "tan"
                    | "invlogit"
                    | "logit"
            ) {
                return Err(format!(
                    "r(198): unsupported function '{first}()' in DSGE expression"
                ));
            }
            self.pos += 1;
            let arg = self.parse_add_sub()?;
            if self.peek() != Some(b')') {
                return Err(format!("r(198): unmatched '(' in call to {first}()"));
            }
            self.pos += 1;
            return Ok(RawExpr::Func {
                name: fn_low,
                arg: Box::new(arg),
            });
        }

        Ok(RawExpr::Var {
            name: first,
            lead: false,
        })
    }
}

fn is_valid_ident(s: &str) -> bool {
    let mut chars = s.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    (first.is_ascii_alphabetic() || first == '_')
        && chars.all(|c| c.is_ascii_alphanumeric() || c == '_')
}

fn collect_params(expr: &RawExpr, names: &mut Vec<String>, inits: &mut HashMap<String, f64>) {
    match expr {
        RawExpr::Const(_) | RawExpr::Var { .. } => {}
        RawExpr::Param { name, init } => {
            if !names.contains(name) {
                names.push(name.clone());
            }
            if let Some(v) = init {
                inits.entry(name.clone()).or_insert(*v);
            }
        }
        RawExpr::Neg(a) | RawExpr::Func { arg: a, .. } => collect_params(a, names, inits),
        RawExpr::Add(a, b)
        | RawExpr::Sub(a, b)
        | RawExpr::Mul(a, b)
        | RawExpr::Div(a, b)
        | RawExpr::Pow(a, b) => {
            collect_params(a, names, inits);
            collect_params(b, names, inits);
        }
    }
}

fn compile_expr(
    raw: &RawExpr,
    param_map: &HashMap<String, usize>,
    var_map: &HashMap<String, usize>,
) -> Result<Expr, String> {
    match raw {
        RawExpr::Const(v) => Ok(Expr::Const(*v)),
        RawExpr::Param { name, .. } => {
            let idx = *param_map
                .get(name)
                .ok_or_else(|| format!("r(198): unknown parameter {{{name}}}"))?;
            Ok(Expr::Param(idx))
        }
        RawExpr::Var { name, lead } => {
            let slot = *var_map
                .get(name)
                .ok_or_else(|| format!("r(198): variable '{name}' not declared in model"))?;
            Ok(Expr::Var { slot, lead: *lead })
        }
        RawExpr::Neg(a) => Ok(Expr::Neg(Box::new(compile_expr(a, param_map, var_map)?))),
        RawExpr::Add(a, b) => Ok(Expr::Add(
            Box::new(compile_expr(a, param_map, var_map)?),
            Box::new(compile_expr(b, param_map, var_map)?),
        )),
        RawExpr::Sub(a, b) => Ok(Expr::Sub(
            Box::new(compile_expr(a, param_map, var_map)?),
            Box::new(compile_expr(b, param_map, var_map)?),
        )),
        RawExpr::Mul(a, b) => Ok(Expr::Mul(
            Box::new(compile_expr(a, param_map, var_map)?),
            Box::new(compile_expr(b, param_map, var_map)?),
        )),
        RawExpr::Div(a, b) => Ok(Expr::Div(
            Box::new(compile_expr(a, param_map, var_map)?),
            Box::new(compile_expr(b, param_map, var_map)?),
        )),
        RawExpr::Pow(a, b) => Ok(Expr::Pow(
            Box::new(compile_expr(a, param_map, var_map)?),
            Box::new(compile_expr(b, param_map, var_map)?),
        )),
        RawExpr::Func { name, arg } => Ok(Expr::Func {
            name: name.clone(),
            arg: Box::new(compile_expr(arg, param_map, var_map)?),
        }),
    }
}

fn eval_dual(
    expr: &Expr,
    params: &[f64],
    cur: &[f64],
    lead: &[f64],
    diff_idx: Option<(usize, bool)>,
) -> (f64, f64) {
    match expr {
        Expr::Const(v) => (*v, 0.0),
        Expr::Param(idx) => (params[*idx], 0.0),
        Expr::Var { slot, lead: is_lead } => {
            let val = if *is_lead { lead[*slot] } else { cur[*slot] };
            let dv = if diff_idx == Some((*slot, *is_lead)) {
                1.0
            } else {
                0.0
            };
            (val, dv)
        }
        Expr::Neg(a) => {
            let (v, d) = eval_dual(a, params, cur, lead, diff_idx);
            (-v, -d)
        }
        Expr::Add(a, b) => {
            let (va, da) = eval_dual(a, params, cur, lead, diff_idx);
            let (vb, db) = eval_dual(b, params, cur, lead, diff_idx);
            (va + vb, da + db)
        }
        Expr::Sub(a, b) => {
            let (va, da) = eval_dual(a, params, cur, lead, diff_idx);
            let (vb, db) = eval_dual(b, params, cur, lead, diff_idx);
            (va - vb, da - db)
        }
        Expr::Mul(a, b) => {
            let (va, da) = eval_dual(a, params, cur, lead, diff_idx);
            let (vb, db) = eval_dual(b, params, cur, lead, diff_idx);
            (va * vb, da * vb + va * db)
        }
        Expr::Div(a, b) => {
            let (va, da) = eval_dual(a, params, cur, lead, diff_idx);
            let (vb, db) = eval_dual(b, params, cur, lead, diff_idx);
            if vb == 0.0 {
                (f64::NAN, f64::NAN)
            } else {
                (va / vb, (da * vb - va * db) / (vb * vb))
            }
        }
        Expr::Pow(a, b) => {
            let (va, da) = eval_dual(a, params, cur, lead, diff_idx);
            let (vb, db) = eval_dual(b, params, cur, lead, diff_idx);
            let val = va.powf(vb);
            if !val.is_finite() {
                return (f64::NAN, f64::NAN);
            }
            let dv = if da == 0.0 && db == 0.0 {
                0.0
            } else if db == 0.0 {
                if vb == 0.0 {
                    0.0
                } else {
                    vb * va.powf(vb - 1.0) * da
                }
            } else if va > 0.0 {
                val * (db * va.ln() + vb * da / va)
            } else {
                f64::NAN
            };
            (val, dv)
        }
        Expr::Func { name, arg } => {
            let (va, da) = eval_dual(arg, params, cur, lead, diff_idx);
            match name.as_str() {
                "ln" | "log" => {
                    if va <= 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        (va.ln(), da / va)
                    }
                }
                "log10" => {
                    if va <= 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        (va.log10(), da / (va * std::f64::consts::LN_10))
                    }
                }
                "exp" => {
                    let ev = va.exp();
                    (ev, ev * da)
                }
                "sqrt" => {
                    if va < 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        let sv = va.sqrt();
                        (sv, if sv == 0.0 { f64::NAN } else { da / (2.0 * sv) })
                    }
                }
                "abs" => (va.abs(), if va >= 0.0 { da } else { -da }),
                "sin" => (va.sin(), va.cos() * da),
                "cos" => (va.cos(), -va.sin() * da),
                "tan" => {
                    let c = va.cos();
                    (va.tan(), da / (c * c))
                }
                "invlogit" => {
                    let p = 1.0 / (1.0 + (-va).exp());
                    (p, p * (1.0 - p) * da)
                }
                "logit" => {
                    if va <= 0.0 || va >= 1.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        ((va / (1.0 - va)).ln(), da / (va * (1.0 - va)))
                    }
                }
                _ => (f64::NAN, f64::NAN),
            }
        }
    }
}

fn eval_ss_dual(expr: &Expr, params: &[f64], ss: &[f64], diff_slot: Option<usize>) -> (f64, f64) {
    match expr {
        Expr::Const(v) => (*v, 0.0),
        Expr::Param(idx) => (params[*idx], 0.0),
        Expr::Var { slot, .. } => (ss[*slot], if diff_slot == Some(*slot) { 1.0 } else { 0.0 }),
        Expr::Neg(a) => {
            let (v, d) = eval_ss_dual(a, params, ss, diff_slot);
            (-v, -d)
        }
        Expr::Add(a, b) => {
            let (va, da) = eval_ss_dual(a, params, ss, diff_slot);
            let (vb, db) = eval_ss_dual(b, params, ss, diff_slot);
            (va + vb, da + db)
        }
        Expr::Sub(a, b) => {
            let (va, da) = eval_ss_dual(a, params, ss, diff_slot);
            let (vb, db) = eval_ss_dual(b, params, ss, diff_slot);
            (va - vb, da - db)
        }
        Expr::Mul(a, b) => {
            let (va, da) = eval_ss_dual(a, params, ss, diff_slot);
            let (vb, db) = eval_ss_dual(b, params, ss, diff_slot);
            (va * vb, da * vb + va * db)
        }
        Expr::Div(a, b) => {
            let (va, da) = eval_ss_dual(a, params, ss, diff_slot);
            let (vb, db) = eval_ss_dual(b, params, ss, diff_slot);
            if vb == 0.0 {
                (f64::NAN, f64::NAN)
            } else {
                (va / vb, (da * vb - va * db) / (vb * vb))
            }
        }
        Expr::Pow(a, b) => {
            let (va, da) = eval_ss_dual(a, params, ss, diff_slot);
            let (vb, db) = eval_ss_dual(b, params, ss, diff_slot);
            let val = va.powf(vb);
            if !val.is_finite() {
                return (f64::NAN, f64::NAN);
            }
            let dv = if da == 0.0 && db == 0.0 {
                0.0
            } else if db == 0.0 {
                if vb == 0.0 {
                    0.0
                } else {
                    vb * va.powf(vb - 1.0) * da
                }
            } else if va > 0.0 {
                val * (db * va.ln() + vb * da / va)
            } else {
                f64::NAN
            };
            (val, dv)
        }
        Expr::Func { name, arg } => {
            let (va, da) = eval_ss_dual(arg, params, ss, diff_slot);
            match name.as_str() {
                "ln" | "log" => {
                    if va <= 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        (va.ln(), da / va)
                    }
                }
                "log10" => {
                    if va <= 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        (va.log10(), da / (va * std::f64::consts::LN_10))
                    }
                }
                "exp" => {
                    let ev = va.exp();
                    (ev, ev * da)
                }
                "sqrt" => {
                    if va < 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        let sv = va.sqrt();
                        (sv, if sv == 0.0 { f64::NAN } else { da / (2.0 * sv) })
                    }
                }
                "abs" => (va.abs(), if va >= 0.0 { da } else { -da }),
                "sin" => (va.sin(), va.cos() * da),
                "cos" => (va.cos(), -va.sin() * da),
                "tan" => {
                    let c = va.cos();
                    (va.tan(), da / (c * c))
                }
                "invlogit" => {
                    let p = 1.0 / (1.0 + (-va).exp());
                    (p, p * (1.0 - p) * da)
                }
                "logit" => {
                    if va <= 0.0 || va >= 1.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        ((va / (1.0 - va)).ln(), da / (va * (1.0 - va)))
                    }
                }
                _ => (f64::NAN, f64::NAN),
            }
        }
    }
}

fn uses_restricted_domain(expr: &Expr, slot: usize) -> (bool, bool) {
    // Returns (needs_positive, appears_in_one_minus_denom)
    match expr {
        Expr::Const(_) | Expr::Param(_) | Expr::Var { .. } => (false, false),
        Expr::Neg(a) => uses_restricted_domain(a, slot),
        Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) => {
            let (p1, o1) = uses_restricted_domain(a, slot);
            let (p2, o2) = uses_restricted_domain(b, slot);
            (p1 || p2, o1 || o2)
        }
        Expr::Div(a, b) => {
            let (p1, o1) = uses_restricted_domain(a, slot);
            let (p2, o2) = uses_restricted_domain(b, slot);
            let is_one_minus = matches!(
                b.as_ref(),
                Expr::Sub(l, r)
                    if matches!(l.as_ref(), Expr::Const(c) if (*c - 1.0).abs() < 1e-12)
                        && matches!(r.as_ref(), Expr::Var { slot: s, .. } if *s == slot)
            );
            (p1 || p2, o1 || o2 || is_one_minus)
        }
        Expr::Pow(a, b) => {
            let (p1, o1) = uses_restricted_domain(a, slot);
            let (p2, o2) = uses_restricted_domain(b, slot);
            let is_int_const = matches!(
                b.as_ref(),
                Expr::Const(c) if c.is_finite() && (c - c.round()).abs() < 1e-12
            );
            let base_is_var = matches!(a.as_ref(), Expr::Var { slot: s, .. } if *s == slot);
            (p1 || p2 || (base_is_var && !is_int_const), o1 || o2)
        }
        Expr::Func { name, arg } => {
            let (p, o) = uses_restricted_domain(arg, slot);
            let arg_is_var = matches!(arg.as_ref(), Expr::Var { slot: s, .. } if *s == slot);
            let fn_pos = matches!(name.as_str(), "ln" | "log" | "log10" | "sqrt") && arg_is_var;
            (p || fn_pos, o)
        }
    }
}

fn expr_has_lead_state(expr: &Expr, nx: usize) -> bool {
    match expr {
        Expr::Const(_) | Expr::Param(_) => false,
        Expr::Var { slot, lead } => *lead && *slot < nx,
        Expr::Neg(a) | Expr::Func { arg: a, .. } => expr_has_lead_state(a, nx),
        Expr::Add(a, b)
        | Expr::Sub(a, b)
        | Expr::Mul(a, b)
        | Expr::Div(a, b)
        | Expr::Pow(a, b) => expr_has_lead_state(a, nx) || expr_has_lead_state(b, nx),
    }
}

// ---------------------------------------------------------------------------
// Model Definition
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct DsgeModel {
    pub kind: DsgeKind,
    /// Ordered state variable names (`[endostate..., exostate...]` for `dsgenl`,
    /// state equation order for `dsge`).
    pub states: Vec<String>,
    pub n_endo_states: usize,
    /// Ordered control variable names (`[unobserved..., observed...]` for `dsgenl`,
    /// control equation order for `dsge`).
    pub controls: Vec<String>,
    /// Observed control names (also `e(depvar)` / `e(observed)`).
    pub observed: Vec<String>,
    /// Indices into `controls` for each observed control.
    pub observed_ctrl_idx: Vec<usize>,
    /// Shock state names (subset of `states` with shocks).
    pub shocks: Vec<String>,
    /// Indices into `states` for each shock.
    pub shock_state_idx: Vec<usize>,
    /// Structural parameter names in first-appearance order.
    pub param_names: Vec<String>,
    /// Inline `{param=init}` overrides.
    pub inline_inits: HashMap<String, f64>,
    /// Compiled residual expressions `lhs - rhs = 0` (length `n_x + n_y`).
    pub eqs: Vec<Expr>,
    /// For linear `dsge`, LHS expressions for extracting diagonal `B0` on state eqs.
    pub state_lhs: Vec<(usize, Expr)>,
    /// For `dsgenl`, whether to use linear approximation (false = log-linear).
    pub linear_approx: bool,
    /// Variables that must stay strictly positive during steady-state search.
    pub pos_vars: Vec<bool>,
    /// Variables that appear in `1/(1-v)` so must stay `< 1` during steady-state search.
    pub lt_one_vars: Vec<bool>,
}

impl DsgeModel {
    pub fn n_state(&self) -> usize {
        self.states.len()
    }

    pub fn n_control(&self) -> usize {
        self.controls.len()
    }

    pub fn n_var(&self) -> usize {
        self.states.len() + self.controls.len()
    }

    pub fn n_shock(&self) -> usize {
        self.shocks.len()
    }

    pub fn n_param(&self) -> usize {
        self.param_names.len()
    }

    pub fn n_total_param(&self) -> usize {
        self.param_names.len() + self.shocks.len()
    }

    /// Full Stata parameter stripes: `(eq, name)` pairs.
    pub fn param_stripes(&self) -> Vec<(String, String)> {
        let mut out = Vec::with_capacity(self.n_total_param());
        for p in &self.param_names {
            out.push(("/structural".to_string(), p.clone()));
        }
        for s in &self.shocks {
            out.push(("/".to_string(), format!("sd(e.{s})")));
        }
        out
    }

    pub fn default_theta(&self) -> Vec<f64> {
        let mut th = Vec::with_capacity(self.n_total_param());
        for (j, nm) in self.param_names.iter().enumerate() {
            let v = self
                .inline_inits
                .get(nm)
                .copied()
                .unwrap_or(0.21 + 0.01 * (j as f64));
            th.push(v);
        }
        th.extend(std::iter::repeat_n(1.0, self.shocks.len()));
        th
    }
}

/// Split top-level parenthesized equations `(eq1) (eq2) ...` from a DSGE command body.
pub fn split_parenthesized_eqs(input: &str) -> Result<Vec<String>, String> {
    let mut eqs = Vec::new();
    let chars: Vec<char> = input.chars().collect();
    let mut i = 0usize;
    while i < chars.len() {
        while i < chars.len() && chars[i].is_ascii_whitespace() {
            i += 1;
        }
        if i >= chars.len() {
            break;
        }
        if chars[i] != '(' {
            let rem: String = chars[i..].iter().collect();
            return Err(format!("r(198): expected '(' to start DSGE equation, got '{rem}'"));
        }
        let start = i + 1;
        let mut depth = 0usize;
        let mut found = false;
        while i < chars.len() {
            match chars[i] {
                '(' => depth += 1,
                ')' => {
                    depth -= 1;
                    if depth == 0 {
                        let body: String = chars[start..i].iter().collect();
                        eqs.push(body.trim().to_string());
                        i += 1;
                        found = true;
                        break;
                    }
                }
                _ => {}
            }
            i += 1;
        }
        if !found {
            return Err("r(198): unmatched '(' in DSGE equation list".to_string());
        }
    }
    if eqs.is_empty() {
        return Err("r(198): DSGE requires at least one equation".to_string());
    }
    Ok(eqs)
}

fn split_eq_top_comma(s: &str) -> (&str, &str) {
    let mut depth = 0usize;
    let mut bdepth = 0usize;
    for (idx, ch) in s.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            '{' => bdepth += 1,
            '}' => bdepth = bdepth.saturating_sub(1),
            ',' if depth == 0 && bdepth == 0 => return (&s[..idx], &s[idx + 1..]),
            _ => {}
        }
    }
    (s, "")
}

fn split_top_equals(s: &str) -> Result<(&str, &str), String> {
    let mut depth = 0usize;
    let mut bdepth = 0usize;
    for (idx, ch) in s.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            '{' => bdepth += 1,
            '}' => bdepth = bdepth.saturating_sub(1),
            '=' if depth == 0 && bdepth == 0 => return Ok((s[..idx].trim(), s[idx + 1..].trim())),
            _ => {}
        }
    }
    Err(format!("r(198): '=' required in DSGE equation '({s})'"))
}

fn raw_expr_has_var(raw: &RawExpr) -> bool {
    match raw {
        RawExpr::Const(_) | RawExpr::Param { .. } => false,
        RawExpr::Var { .. } => true,
        RawExpr::Neg(a) | RawExpr::Func { arg: a, .. } => raw_expr_has_var(a),
        RawExpr::Add(a, b)
        | RawExpr::Sub(a, b)
        | RawExpr::Mul(a, b)
        | RawExpr::Div(a, b)
        | RawExpr::Pow(a, b) => raw_expr_has_var(a) || raw_expr_has_var(b),
    }
}

fn extract_lhs_var(raw: &RawExpr) -> Option<(String, bool)> {
    match raw {
        RawExpr::Var { name, lead } => Some((name.clone(), *lead)),
        RawExpr::Neg(a) => extract_lhs_var(a),
        RawExpr::Mul(a, b) => match (raw_expr_has_var(a), raw_expr_has_var(b)) {
            (true, false) => extract_lhs_var(a),
            (false, true) => extract_lhs_var(b),
            _ => None,
        },
        RawExpr::Div(a, b) => {
            if !raw_expr_has_var(b) {
                extract_lhs_var(a)
            } else {
                None
            }
        }
        _ => None,
    }
}

pub fn parse_linear_dsge(eq_strs: &[String]) -> Result<DsgeModel, String> {
    struct ParsedLinEq {
        lhs: RawExpr,
        rhs: RawExpr,
        lhs_var: String,
        lhs_lead: bool,
        is_state: bool,
        is_unobserved: bool,
        noshock: bool,
    }
    let mut parsed = Vec::with_capacity(eq_strs.len());
    let mut param_names = Vec::new();
    let mut inline_inits = HashMap::new();

    for eq in eq_strs {
        let (main, opts_str) = split_eq_top_comma(eq);
        let (lhs_s, rhs_s) = split_top_equals(main)?;
        let mut is_state = false;
        let mut is_unobserved = false;
        let mut noshock = false;
        for tok in opts_str.split_whitespace() {
            let low = tok.to_ascii_lowercase();
            if matches!(low.as_str(), "state" | "stat" | "sta" | "st") {
                is_state = true;
            } else if low.starts_with("unobs") {
                is_unobserved = true;
            } else if matches!(low.as_str(), "noshock" | "noshoc" | "nosho" | "nosh") {
                noshock = true;
            } else if !low.is_empty() {
                return Err(format!("r(198): unknown DSGE equation option '{tok}'"));
            }
        }
        if is_state && is_unobserved {
            return Err("r(198): options state and unobserved may not be combined".to_string());
        }
        if noshock && !is_state {
            return Err("r(198): option noshock requires option state".to_string());
        }
        let lhs = RawExprParser::new(lhs_s).parse_all()?;
        let rhs = if rhs_s.is_empty() {
            if !is_state {
                return Err(format!("r(198): empty right-hand side in control equation '({eq})'"));
            }
            RawExpr::Const(0.0)
        } else {
            RawExprParser::new(rhs_s).parse_all()?
        };
        collect_params(&lhs, &mut param_names, &mut inline_inits);
        collect_params(&rhs, &mut param_names, &mut inline_inits);
        let (lhs_var, lhs_lead) = extract_lhs_var(&lhs)
            .ok_or_else(|| format!("r(198): could not determine LHS variable in '({eq})'"))?;
        if is_state && !lhs_lead {
            return Err(format!(
                "r(198): state equation '({eq})' must have F.{lhs_var} on the left-hand side"
            ));
        }
        if !is_state && lhs_lead {
            return Err(format!(
                "r(198): control equation '({eq})' may not have F. on the left-hand side"
            ));
        }
        parsed.push(ParsedLinEq {
            lhs,
            rhs,
            lhs_var,
            lhs_lead,
            is_state,
            is_unobserved,
            noshock,
        });
    }

    let mut states = Vec::new();
    let mut controls = Vec::new();
    let mut observed = Vec::new();
    let mut observed_ctrl_idx = Vec::new();
    let mut shocks = Vec::new();
    let mut shock_state_idx = Vec::new();

    for p in &parsed {
        if p.is_state {
            if states.contains(&p.lhs_var) {
                return Err(format!("r(198): duplicate state variable '{}'", p.lhs_var));
            }
            let si = states.len();
            states.push(p.lhs_var.clone());
            if !p.noshock {
                shocks.push(p.lhs_var.clone());
                shock_state_idx.push(si);
            }
        } else {
            if controls.contains(&p.lhs_var) {
                return Err(format!("r(198): duplicate control variable '{}'", p.lhs_var));
            }
            let ci = controls.len();
            controls.push(p.lhs_var.clone());
            if !p.is_unobserved {
                observed.push(p.lhs_var.clone());
                observed_ctrl_idx.push(ci);
            }
        }
    }

    let mut var_map = HashMap::new();
    for (i, s) in states.iter().enumerate() {
        var_map.insert(s.clone(), i);
    }
    let nx = states.len();
    for (i, c) in controls.iter().enumerate() {
        if var_map.contains_key(c) {
            return Err(format!("r(198): variable '{c}' cannot be both state and control"));
        }
        var_map.insert(c.clone(), nx + i);
    }
    let param_map: HashMap<String, usize> = param_names
        .iter()
        .enumerate()
        .map(|(i, nm)| (nm.clone(), i))
        .collect();

    let mut eqs = Vec::with_capacity(parsed.len());
    let mut state_lhs = Vec::new();
    for p in parsed {
        let lhs_e = compile_expr(&p.lhs, &param_map, &var_map)?;
        let rhs_e = compile_expr(&p.rhs, &param_map, &var_map)?;
        if expr_has_lead_state(&rhs_e, nx) {
            return Err(crate::errors::rc_err(
                198,
                "lead of state variable not allowed on right-hand side of equation",
            ));
        }
        if !p.is_state && expr_has_lead_state(&lhs_e, nx) {
            return Err(crate::errors::rc_err(
                198,
                "lead of state variable not allowed in control equation",
            ));
        }
        if p.is_state {
            let si = states.iter().position(|s| s == &p.lhs_var).unwrap();
            let _ = p.lhs_lead;
            state_lhs.push((si, lhs_e.clone()));
        }
        eqs.push(Expr::Sub(Box::new(lhs_e), Box::new(rhs_e)));
    }
    let n_var = nx + controls.len();
    Ok(DsgeModel {
        kind: DsgeKind::Linear,
        states,
        n_endo_states: 0,
        controls,
        observed,
        observed_ctrl_idx,
        shocks,
        shock_state_idx,
        param_names,
        inline_inits,
        eqs,
        state_lhs,
        linear_approx: true,
        pos_vars: vec![false; n_var],
        lt_one_vars: vec![false; n_var],
    })
}

pub fn parse_nonlinear_dsge(
    eq_strs: &[String],
    observed: &[String],
    unobserved: &[String],
    exostate: &[String],
    endostate: &[String],
    linear_approx: bool,
) -> Result<DsgeModel, String> {
    if observed.is_empty() {
        return Err("r(198): option observed() required".to_string());
    }
    if exostate.is_empty() {
        return Err("r(198): option exostate() required".to_string());
    }
    let mut states = Vec::with_capacity(endostate.len() + exostate.len());
    states.extend(endostate.iter().cloned());
    let n_endo_states = endostate.len();
    let mut shock_state_idx = Vec::with_capacity(exostate.len());
    for s in exostate {
        shock_state_idx.push(states.len());
        states.push(s.clone());
    }
    let shocks = exostate.to_vec();

    let mut controls = Vec::with_capacity(unobserved.len() + observed.len());
    controls.extend(unobserved.iter().cloned());
    let mut observed_ctrl_idx = Vec::with_capacity(observed.len());
    for o in observed {
        observed_ctrl_idx.push(controls.len());
        controls.push(o.clone());
    }

    let n_var = states.len() + controls.len();
    if eq_strs.len() != n_var {
        return Err(crate::errors::rc_err(498, format!(
            "number of equations ({}) must equal number of state and control variables ({})",
            eq_strs.len(),
            n_var
        )));
    }

    let mut var_map = HashMap::new();
    for (i, s) in states.iter().enumerate() {
        if var_map.insert(s.clone(), i).is_some() {
            return Err(format!("r(198): duplicate variable '{s}' in DSGE role options"));
        }
    }
    let nx = states.len();
    for (i, c) in controls.iter().enumerate() {
        if var_map.insert(c.clone(), nx + i).is_some() {
            return Err(format!("r(198): duplicate variable '{c}' in DSGE role options"));
        }
    }

    let mut param_names = Vec::new();
    let mut inline_inits = HashMap::new();
    let mut raw_eqs = Vec::with_capacity(eq_strs.len());
    for eq in eq_strs {
        let (main, _) = split_eq_top_comma(eq);
        let (lhs_s, rhs_s) = split_top_equals(main)?;
        let lhs = RawExprParser::new(lhs_s).parse_all()?;
        let rhs = RawExprParser::new(rhs_s).parse_all()?;
        collect_params(&lhs, &mut param_names, &mut inline_inits);
        collect_params(&rhs, &mut param_names, &mut inline_inits);
        raw_eqs.push((lhs, rhs));
    }
    let param_map: HashMap<String, usize> = param_names
        .iter()
        .enumerate()
        .map(|(i, nm)| (nm.clone(), i))
        .collect();

    let mut eqs = Vec::with_capacity(raw_eqs.len());
    for (lhs, rhs) in raw_eqs {
        let l = compile_expr(&lhs, &param_map, &var_map)?;
        let r = compile_expr(&rhs, &param_map, &var_map)?;
        eqs.push(Expr::Sub(Box::new(l), Box::new(r)));
    }
    let mut pos_vars = vec![false; n_var];
    let mut lt_one_vars = vec![false; n_var];
    for slot in 0..n_var {
        for eq in &eqs {
            let (p, o) = uses_restricted_domain(eq, slot);
            pos_vars[slot] |= p;
            lt_one_vars[slot] |= o;
        }
    }

    Ok(DsgeModel {
        kind: DsgeKind::Nonlinear,
        states,
        n_endo_states,
        controls,
        observed: observed.to_vec(),
        observed_ctrl_idx,
        shocks,
        shock_state_idx,
        param_names,
        inline_inits,
        eqs,
        state_lhs: Vec::new(),
        linear_approx,
        pos_vars,
        lt_one_vars,
    })
}

// ---------------------------------------------------------------------------
// Linear Algebra Utilities (row-major `Vec<Vec<f64>>`)
// ---------------------------------------------------------------------------

pub fn mat_zeros(r: usize, c: usize) -> Vec<Vec<f64>> {
    vec![vec![0.0; c]; r]
}

pub fn mat_eye(n: usize) -> Vec<Vec<f64>> {
    let mut m = mat_zeros(n, n);
    for (i, row) in m.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    m
}

pub fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let r = a.len();
    let k = if r == 0 { 0 } else { a[0].len() };
    let c = if b.is_empty() { 0 } else { b[0].len() };
    let mut out = mat_zeros(r, c);
    for i in 0..r {
        for p in 0..k {
            let aip = a[i][p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..c {
                out[i][j] += aip * b[p][j];
            }
        }
    }
    out
}

pub fn mat_t(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let r = a.len();
    let c = if r == 0 { 0 } else { a[0].len() };
    let mut out = mat_zeros(c, r);
    for i in 0..r {
        for j in 0..c {
            out[j][i] = a[i][j];
        }
    }
    out
}

pub fn mat_add(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    a.iter()
        .zip(b.iter())
        .map(|(ra, rb)| ra.iter().zip(rb.iter()).map(|(x, y)| x + y).collect())
        .collect()
}

fn mat_inf_norm(a: &[Vec<f64>]) -> f64 {
    a.iter()
        .flat_map(|r| r.iter())
        .fold(0.0_f64, |acc, &v| acc.max(v.abs()))
}

fn solve_mat(a: &[Vec<f64>], b: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = a.len();
    let m = if b.is_empty() { 0 } else { b[0].len() };
    let mut out = mat_zeros(n, m);
    for col in 0..m {
        let rhs: Vec<f64> = (0..n).map(|i| b[i][col]).collect();
        let sol = solve_linear_system(a, &rhs)?;
        for i in 0..n {
            out[i][col] = sol[i];
        }
    }
    Ok(out)
}

fn log_det_cholesky(a: &[Vec<f64>]) -> Option<(f64, Vec<Vec<f64>>)> {
    let n = a.len();
    let mut l = mat_zeros(n, n);
    let mut ld = 0.0;
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if !s.is_finite() || s <= 1e-18 {
                    return None;
                }
                let d = s.sqrt();
                l[i][i] = d;
                ld += 2.0 * d.ln();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some((ld, l))
}

fn chol_solve_vec(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = l.len();
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i][k] * y[k];
        }
        y[i] = s / l[i][i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for k in (i + 1)..n {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

fn chol_invert(l: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = l.len();
    let mut inv = mat_zeros(n, n);
    for j in 0..n {
        let mut e = vec![0.0; n];
        e[j] = 1.0;
        let col = chol_solve_vec(l, &e);
        for i in 0..n {
            inv[i][j] = col[i];
        }
    }
    inv
}

/// Givens rotation `(c, s)` such that `[c, s; -s, c] * [a; b] = [r; 0]`.
#[inline]
fn givens(a: f64, b: f64) -> (f64, f64) {
    if b == 0.0 {
        (1.0, 0.0)
    } else if a == 0.0 {
        (0.0, if b >= 0.0 { 1.0 } else { -1.0 })
    } else if b.abs() > a.abs() {
        let t = a / b;
        let u = (1.0 + t * t).sqrt().copysign(b);
        let s = 1.0 / u;
        (s * t, s)
    } else {
        let t = b / a;
        let u = (1.0 + t * t).sqrt().copysign(a);
        let c = 1.0 / u;
        (c, c * t)
    }
}

/// Apply left Givens rotation `G = [c, s; -s, c]` to rows `(r1, r2)` of `m`, cols `c0..c1`.
#[inline]
fn rot_rows(m: &mut [Vec<f64>], r1: usize, r2: usize, c0: usize, c1: usize, c: f64, s: f64) {
    for j in c0..c1 {
        let t1 = m[r1][j];
        let t2 = m[r2][j];
        m[r1][j] = c * t1 + s * t2;
        m[r2][j] = -s * t1 + c * t2;
    }
}

/// Apply right Givens rotation `G^T = [c, -s; s, c]` to cols `(k1, k2)` of `m`, rows `r0..r1`.
#[inline]
fn rot_cols(m: &mut [Vec<f64>], k1: usize, k2: usize, r0: usize, r1: usize, c: f64, s: f64) {
    for row in m.iter_mut().take(r1).skip(r0) {
        let t1 = row[k1];
        let t2 = row[k2];
        row[k1] = c * t1 + s * t2;
        row[k2] = -s * t1 + c * t2;
    }
}

/// Householder vector `(v, beta)` so `H = I - beta v v^T` zeroes `x[1..]`.
fn householder(x: &[f64]) -> (Vec<f64>, f64) {
    let n = x.len();
    let mut v = vec![1.0; n];
    let mut sigma = 0.0;
    for i in 1..n {
        v[i] = x[i];
        sigma += x[i] * x[i];
    }
    if sigma == 0.0 {
        return (v, 0.0);
    }
    let mu = (x[0] * x[0] + sigma).sqrt();
    let v0 = if x[0] <= 0.0 {
        x[0] - mu
    } else {
        -sigma / (x[0] + mu)
    };
    let beta = 2.0 * v0 * v0 / (sigma + v0 * v0);
    for vi in v.iter_mut().skip(1) {
        *vi /= v0;
    }
    (v, beta)
}

/// Real eigenvalues of 2x2 pencil `(T, S)` with `S` upper triangular.
/// Returns `None` if complex conjugate pair, or `Some((l1, l2))` if real.
fn eig2x2_real(t: [[f64; 2]; 2], s: [[f64; 2]; 2]) -> Option<(f64, f64)> {
    // Generalized eigenvalues solve det(T - lam S) = 0:
    // (t00 - lam s00)(t11 - lam s11) - t10 (t01 - lam s01) = 0
    let a = s[0][0] * s[1][1];
    let b = -(t[0][0] * s[1][1] + t[1][1] * s[0][0] - t[1][0] * s[0][1]);
    let c = t[0][0] * t[1][1] - t[1][0] * t[0][1];
    if a.abs() < 1e-30 {
        return None;
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return None;
    }
    let sd = disc.sqrt();
    let l1 = (-b - sd.copysign(b)) / (2.0 * a);
    let l2 = if l1.abs() > 1e-30 {
        c / (a * l1)
    } else {
        (-b + sd.copysign(b)) / (2.0 * a)
    };
    Some((l1, l2))
}

/// Exact magnitude of complex conjugate pair (or single real eig) for a 2x2 block `(T, S)`.
/// Returns `(real_part, imag_part)` pairs or `f64::INFINITY` when `S` is singular.
fn eig2x2_pair(t: [[f64; 2]; 2], s: [[f64; 2]; 2]) -> [(f64, f64); 2] {
    let a = s[0][0] * s[1][1];
    let b = -(t[0][0] * s[1][1] + t[1][1] * s[0][0] - t[1][0] * s[0][1]);
    let c = t[0][0] * t[1][1] - t[1][0] * t[0][1];
    if a.abs() < 1e-30 {
        return [(f64::INFINITY, 0.0), (f64::INFINITY, 0.0)];
    }
    let disc = b * b - 4.0 * a * c;
    if disc >= 0.0 {
        let sd = disc.sqrt();
        let l1 = (-b + sd) / (2.0 * a);
        let l2 = (-b - sd) / (2.0 * a);
        [(l1, 0.0), (l2, 0.0)]
    } else {
        let re = -b / (2.0 * a);
        let im = (-disc).sqrt() / (2.0 * a).abs();
        [(re, im), (re, -im)]
    }
}

/// Orthonormal basis `U` (`m x m`) whose first `k` columns span the column space of `x` (`m x k`).
fn full_qr_basis(x: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = x.len();
    let k = if m == 0 { 0 } else { x[0].len() };
    let mut a = x.to_vec();
    let mut q = mat_eye(m);
    for j in 0..k.min(m) {
        let col: Vec<f64> = (j..m).map(|i| a[i][j]).collect();
        let (v, beta) = householder(&col);
        if beta == 0.0 {
            continue;
        }
        // Apply H = I - beta v v^T from left to a[j..m, j..k]
        for col_idx in j..k {
            let mut dot = 0.0;
            for (ii, &vi) in v.iter().enumerate() {
                dot += vi * a[j + ii][col_idx];
            }
            for (ii, &vi) in v.iter().enumerate() {
                a[j + ii][col_idx] -= beta * dot * vi;
            }
        }
        // Accumulate Q = Q * H
        for row in q.iter_mut().take(m) {
            let mut dot = 0.0;
            for (ii, &vi) in v.iter().enumerate() {
                dot += row[j + ii] * vi;
            }
            for (ii, &vi) in v.iter().enumerate() {
                row[j + ii] -= beta * dot * vi;
            }
        }
    }
    q
}

// ---------------------------------------------------------------------------
// Moler–Stewart Real QZ Decomposition & Kågström–Poromaa Reordering
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct QzResult {
    /// Quasi-upper-triangular `T = Q^T B Z`.
    pub t: Vec<Vec<f64>>,
    /// Upper-triangular `S = Q^T A Z`.
    pub s: Vec<Vec<f64>>,
    pub z: Vec<Vec<f64>>,
    /// Generalized eigenvalues `(re, im)` (with `re = inf` for infinite eigenvalues).
    pub eigs: Vec<(f64, f64)>,
    pub k_stable: usize,
}

fn block_sizes(t: &[Vec<f64>], tol: f64) -> Vec<(usize, usize)> {
    let n = t.len();
    let mut blocks = Vec::new();
    let mut i = 0;
    while i < n {
        if i + 1 < n && t[i + 1][i].abs() > tol {
            blocks.push((i, 2));
            i += 2;
        } else {
            blocks.push((i, 1));
            i += 1;
        }
    }
    blocks
}

fn is_block_stable(t: &[Vec<f64>], s: &[Vec<f64>], start: usize, size: usize, norm_s: f64) -> bool {
    if size == 1 {
        let sii = s[start][start];
        let tii = t[start][start];
        sii.abs() > 1e-13 * norm_s.max(1.0) && tii.abs() < sii.abs() * (1.0 - 1e-12)
    } else {
        let t2 = [
            [t[start][start], t[start][start + 1]],
            [t[start + 1][start], t[start + 1][start + 1]],
        ];
        let s2 = [
            [s[start][start], s[start][start + 1]],
            [0.0, s[start + 1][start + 1]],
        ];
        let pair = eig2x2_pair(t2, s2);
        pair.iter().all(|&(re, im)| {
            let mag = (re * re + im * im).sqrt();
            mag.is_finite() && mag < 1.0 - 1e-12
        })
    }
}

/// Swap adjacent diagonal blocks starting at `p` with sizes `n1` and `n2` (each 1 or 2).
fn swap_qz_blocks(
    t: &mut [Vec<f64>],
    s: &mut [Vec<f64>],
    z: &mut [Vec<f64>],
    p: usize,
    n1: usize,
    n2: usize,
) -> Result<(), String> {
    let n = t.len();
    let m = n1 + n2;
    let dim = 2 * n1 * n2;
    // Unknown vector: [vec(R) (n1*n2); vec(L) (n1*n2)] in row-major `(i, j)`.
    let mut sys = mat_zeros(dim, dim);
    let mut rhs = vec![0.0; dim];

    let mut max_c = 0.0_f64;
    for i in 0..n1 {
        for j in 0..n2 {
            max_c = max_c.max(t[p + i][p + n1 + j].abs());
            max_c = max_c.max(s[p + i][p + n1 + j].abs());
        }
    }
    let scale = if max_c > 0.0 { 1.0 / max_c } else { 1.0 };

    let off_l = n1 * n2;
    for i in 0..n1 {
        for j in 0..n2 {
            let eq_t = i * n2 + j;
            let eq_s = off_l + eq_t;
            rhs[eq_t] = -scale * t[p + i][p + n1 + j];
            rhs[eq_s] = -scale * s[p + i][p + n1 + j];
            // T11 * R - L * T22 = -scale * T12
            for k in 0..n1 {
                sys[eq_t][k * n2 + j] += t[p + i][p + k];
                sys[eq_s][k * n2 + j] += s[p + i][p + k];
            }
            for k in 0..n2 {
                sys[eq_t][off_l + i * n2 + k] -= t[p + n1 + k][p + n1 + j];
                sys[eq_s][off_l + i * n2 + k] -= s[p + n1 + k][p + n1 + j];
            }
        }
    }
    let sol = solve_linear_system(&sys, &rhs)?;
    let mut r_blk = mat_zeros(m, n2);
    let mut l_blk = mat_zeros(m, n2);
    for i in 0..n1 {
        for j in 0..n2 {
            r_blk[i][j] = sol[i * n2 + j];
            l_blk[i][j] = sol[off_l + i * n2 + j];
        }
    }
    for j in 0..n2 {
        r_blk[n1 + j][j] = scale;
        l_blk[n1 + j][j] = scale;
    }

    let z_loc = full_qr_basis(&r_blk);
    let q_loc = full_qr_basis(&l_blk);
    let q_loc_t = mat_t(&q_loc);

    // Update T[p..p+m, p..n] = Q_loc^T * T[p..p+m, p..n]
    let mut tmp = mat_zeros(m, n - p);
    for i in 0..m {
        for j in p..n {
            let mut acc = 0.0;
            for k in 0..m {
                acc += q_loc_t[i][k] * t[p + k][j];
            }
            tmp[i][j - p] = acc;
        }
    }
    for i in 0..m {
        for j in p..n {
            t[p + i][j] = tmp[i][j - p];
        }
    }
    for i in 0..m {
        for j in p..n {
            let mut acc = 0.0;
            for k in 0..m {
                acc += q_loc_t[i][k] * s[p + k][j];
            }
            tmp[i][j - p] = acc;
        }
    }
    for i in 0..m {
        for j in p..n {
            s[p + i][j] = tmp[i][j - p];
        }
    }

    // Update T[0..p+m, p..p+m] = T * Z_loc
    let mut tmp_r = mat_zeros(p + m, m);
    for i in 0..(p + m) {
        for j in 0..m {
            let mut acc = 0.0;
            for k in 0..m {
                acc += t[i][p + k] * z_loc[k][j];
            }
            tmp_r[i][j] = acc;
        }
    }
    for i in 0..(p + m) {
        for j in 0..m {
            t[i][p + j] = tmp_r[i][j];
        }
    }
    for i in 0..(p + m) {
        for j in 0..m {
            let mut acc = 0.0;
            for k in 0..m {
                acc += s[i][p + k] * z_loc[k][j];
            }
            tmp_r[i][j] = acc;
        }
    }
    for i in 0..(p + m) {
        for j in 0..m {
            s[i][p + j] = tmp_r[i][j];
        }
    }

    // Accumulate Z[:, p..p+m] = Z[:, p..p+m] * Z_loc
    let mut tmp_z = mat_zeros(n, m);
    for i in 0..n {
        for j in 0..m {
            let mut acc = 0.0;
            for k in 0..m {
                acc += z[i][p + k] * z_loc[k][j];
            }
            tmp_z[i][j] = acc;
        }
    }
    for i in 0..n {
        for j in 0..m {
            z[i][p + j] = tmp_z[i][j];
        }
    }

    // Zero out numerical noise below swapped block
    for i in 0..n1 {
        for j in 0..n2 {
            t[p + n2 + i][p + j] = 0.0;
            s[p + n2 + i][p + j] = 0.0;
        }
    }
    // Re-triangularize any 2x2 diagonal block in S via right Givens rotation
    if n2 == 2 && s[p + 1][p].abs() > 0.0 {
        let r = s[p + 1][p + 1].hypot(s[p + 1][p]);
        if r > 0.0 {
            let cg = s[p + 1][p + 1] / r;
            let sg = -s[p + 1][p] / r;
            rot_cols(s, p, p + 1, 0, p + 2, cg, sg);
            rot_cols(t, p, p + 1, 0, p + 2, cg, sg);
            rot_cols(z, p, p + 1, 0, n, cg, sg);
            s[p + 1][p] = 0.0;
        }
    }
    if n1 == 2 && s[p + n2 + 1][p + n2].abs() > 0.0 {
        let k0 = p + n2;
        let r = (s[k0 + 1][k0 + 1] * s[k0 + 1][k0 + 1] + s[k0 + 1][k0] * s[k0 + 1][k0]).sqrt();
        if r > 0.0 {
            let cg = s[k0 + 1][k0 + 1] / r;
            let sg = -s[k0 + 1][k0] / r;
            rot_cols(s, k0, k0 + 1, 0, k0 + 2, cg, sg);
            rot_cols(t, k0, k0 + 1, 0, k0 + 2, cg, sg);
            rot_cols(z, k0, k0 + 1, 0, n, cg, sg);
            s[k0 + 1][k0] = 0.0;
        }
    }
    Ok(())
}

/// Real generalized Schur decomposition of pencil `(B, A)` with stable generalized
/// eigenvalues (`|lambda| < 1`) ordered into the top-left `k_stable x k_stable` block.
pub fn real_qz_ordered(b_in: &[Vec<f64>], a_in: &[Vec<f64>]) -> Result<QzResult, String> {
    let n = a_in.len();
    let mut a = a_in.to_vec();
    let mut b = b_in.to_vec();
    let mut z = mat_eye(n);
    if n == 0 {
        return Ok(QzResult {
            t: b,
            s: a,
            z,
            eigs: Vec::new(),
            k_stable: 0,
        });
    }

    let eps = f64::EPSILON;
    let norm_a = mat_inf_norm(&a).max(1.0);
    let norm_b = mat_inf_norm(&b).max(1.0);
    let tol_a = (n as f64) * eps * norm_a * 4.0;
    let tol_b = (n as f64) * eps * norm_b * 4.0;

    // 1. Householder QR of A -> A upper triangular, apply to B.
    for j in 0..n {
        let col: Vec<f64> = (j..n).map(|i| a[i][j]).collect();
        let (v, beta) = householder(&col);
        if beta == 0.0 {
            continue;
        }
        for c in j..n {
            let mut dot = 0.0;
            for (ii, &vi) in v.iter().enumerate() {
                dot += vi * a[j + ii][c];
            }
            for (ii, &vi) in v.iter().enumerate() {
                a[j + ii][c] -= beta * dot * vi;
            }
        }
        for i in (j + 1)..n {
            a[i][j] = 0.0;
        }
        for c in 0..n {
            let mut dot = 0.0;
            for (ii, &vi) in v.iter().enumerate() {
                dot += vi * b[j + ii][c];
            }
            for (ii, &vi) in v.iter().enumerate() {
                b[j + ii][c] -= beta * dot * vi;
            }
        }
    }

    // 2. Hessenberg-triangular reduction: B upper Hessenberg, A upper triangular.
    for j in 0..n.saturating_sub(2) {
        for i in ((j + 2)..n).rev() {
            if b[i][j].abs() > 0.0 {
                let (c, s) = givens(b[i - 1][j], b[i][j]);
                rot_rows(&mut b, i - 1, i, j, n, c, s);
                b[i][j] = 0.0;
                rot_rows(&mut a, i - 1, i, i - 1, n, c, s);
            }
            if a[i][i - 1].abs() > 0.0 {
                let r = a[i][i].hypot(a[i][i - 1]);
                let cg = a[i][i] / r;
                let sg = -a[i][i - 1] / r;
                rot_cols(&mut a, i - 1, i, 0, i + 1, cg, sg);
                a[i][i - 1] = 0.0;
                rot_cols(&mut b, i - 1, i, 0, n, cg, sg);
                rot_cols(&mut z, i - 1, i, 0, n, cg, sg);
            }
        }
    }

    // 3. Implicit QZ iteration (real single-shift & Francis double-shift)
    let mut hi = n;
    let mut iter = 0usize;
    let max_iter = 60 * n.max(1);
    while hi > 0 {
        iter += 1;
        if iter > max_iter {
            return Err(crate::errors::rc_err(498, "QZ decomposition failed to converge"));
        }
        // Deflate trailing subdiagonal zeros in B
        for i in 1..hi {
            if b[i][i - 1].abs() <= eps * (b[i - 1][i - 1].abs() + b[i][i].abs()) + tol_b * 1e-3 {
                b[i][i - 1] = 0.0;
            }
        }
        if hi == 1 || b[hi - 1][hi - 2] == 0.0 {
            if a[hi - 1][hi - 1].abs() <= tol_a {
                a[hi - 1][hi - 1] = 0.0;
            }
            hi -= 1;
            iter = 0;
            continue;
        }
        // Find start `lo` of active unreduced block ending at `hi - 1`
        let mut lo = hi - 1;
        while lo > 0 && b[lo][lo - 1] != 0.0 {
            lo -= 1;
        }
        let bsize = hi - lo;

        // Check for a zero diagonal entry in A inside [lo, hi) -> deflate infinite eigenvalue!
        let mut zero_a = None;
        for k in lo..hi {
            if a[k][k].abs() <= tol_a {
                a[k][k] = 0.0;
                zero_a = Some(k);
                break;
            }
        }
        if let Some(k) = zero_a {
            // Chase zero in A down to hi - 1
            for j in k..(hi - 1) {
                let (c, s) = givens(a[j][j + 1], a[j + 1][j + 1]);
                rot_rows(&mut a, j, j + 1, j + 1, n, c, s);
                a[j + 1][j + 1] = 0.0;
                rot_rows(&mut b, j, j + 1, lo.min(j.saturating_sub(1)), n, c, s);
                if j > lo {
                    let r = (b[j + 1][j] * b[j + 1][j] + b[j + 1][j - 1] * b[j + 1][j - 1]).sqrt();
                    if r > 0.0 {
                        let cg = b[j + 1][j] / r;
                        let sg = -b[j + 1][j - 1] / r;
                        rot_cols(&mut b, j - 1, j, 0, hi, cg, sg);
                        b[j + 1][j - 1] = 0.0;
                        rot_cols(&mut a, j - 1, j, 0, (j + 2).min(hi), cg, sg);
                        rot_cols(&mut z, j - 1, j, 0, n, cg, sg);
                    }
                }
            }
            // Zero B[hi-1, hi-2] via right Givens on cols (hi-2, hi-1)
            if hi >= 2 {
                let r = (b[hi - 1][hi - 1] * b[hi - 1][hi - 1]
                    + b[hi - 1][hi - 2] * b[hi - 1][hi - 2])
                    .sqrt();
                if r > 0.0 {
                    let cg = b[hi - 1][hi - 1] / r;
                    let sg = -b[hi - 1][hi - 2] / r;
                    rot_cols(&mut b, hi - 2, hi - 1, 0, hi, cg, sg);
                    b[hi - 1][hi - 2] = 0.0;
                    rot_cols(&mut a, hi - 2, hi - 1, 0, hi, cg, sg);
                    rot_cols(&mut z, hi - 2, hi - 1, 0, n, cg, sg);
                }
                a[hi - 1][hi - 1] = 0.0;
            }
            hi -= 1;
            iter = 0;
            continue;
        }

        // If active block is 2x2: check if eigenvalues are complex conjugates (done!)
        if bsize == 2 {
            let t2 = [[b[lo][lo], b[lo][lo + 1]], [b[lo + 1][lo], b[lo + 1][lo + 1]]];
            let s2 = [[a[lo][lo], a[lo][lo + 1]], [0.0, a[lo + 1][lo + 1]]];
            if let Some((l1, l2)) = eig2x2_real(t2, s2) {
                // 1-step orthogonal dlagv2-style 2x2 generalized Schur split
                let approx = b[lo + 1][lo + 1] / a[lo + 1][lo + 1];
                let lam = if iter > 1 {
                    l2
                } else if (l1 - approx).abs() <= (l2 - approx).abs() {
                    l1
                } else {
                    l2
                };
                let m00 = t2[0][0] - lam * s2[0][0];
                let m01 = t2[0][1] - lam * s2[0][1];
                let m10 = t2[1][0];
                let m11 = t2[1][1] - lam * s2[1][1];
                let (r0, r1) = if m00.hypot(m01) >= m10.hypot(m11) {
                    (m00, m01)
                } else {
                    (m10, m11)
                };
                let rn = r0.hypot(r1);
                if rn > 0.0 {
                    // Right Givens puts nullvector [r1, -r0]/rn in column `lo`
                    let cg = r1 / rn;
                    let sg = -r0 / rn;
                    rot_cols(&mut b, lo, lo + 1, 0, hi, cg, sg);
                    rot_cols(&mut a, lo, lo + 1, 0, hi, cg, sg);
                    rot_cols(&mut z, lo, lo + 1, 0, n, cg, sg);
                }
                // Left Givens zeroes both b[lo+1][lo] and a[lo+1][lo] using larger-norm column
                let (u0, u1) = if b[lo][lo].hypot(b[lo + 1][lo]) >= a[lo][lo].hypot(a[lo + 1][lo])
                {
                    (b[lo][lo], b[lo + 1][lo])
                } else {
                    (a[lo][lo], a[lo + 1][lo])
                };
                let (cl, sl) = givens(u0, u1);
                rot_rows(&mut b, lo, lo + 1, lo, n, cl, sl);
                rot_rows(&mut a, lo, lo + 1, lo, n, cl, sl);
                if a[lo + 1][lo].abs() > eps * norm_a * 4.0 {
                    let r = a[lo + 1][lo + 1].hypot(a[lo + 1][lo]);
                    if r > 0.0 {
                        let cg = a[lo + 1][lo + 1] / r;
                        let sg = -a[lo + 1][lo] / r;
                        rot_cols(&mut a, lo, lo + 1, 0, lo + 2, cg, sg);
                        rot_cols(&mut b, lo, lo + 1, 0, hi, cg, sg);
                        rot_cols(&mut z, lo, lo + 1, 0, n, cg, sg);
                    }
                }
                a[lo + 1][lo] = 0.0;
                if b[lo + 1][lo].abs()
                    <= eps * (b[lo][lo].abs() + b[lo + 1][lo + 1].abs()) * 16.0 + tol_b * 1e-2
                {
                    b[lo + 1][lo] = 0.0;
                    hi -= 2;
                    iter = 0;
                } else if iter > 12 {
                    // Near-defective real 2x2 block: keep intact to preserve orthogonality.
                    hi -= 2;
                    iter = 0;
                }
            } else {
                // Complex conjugate 2x2 block — keep intact
                hi -= 2;
                iter = 0;
            }
            continue;
        }

        // Active block >= 3x3: choose single or Francis double shift
        let m = hi - 1;
        let t2 = [[b[m - 1][m - 1], b[m - 1][m]], [b[m][m - 1], b[m][m]]];
        let s2 = [[a[m - 1][m - 1], a[m - 1][m]], [0.0, a[m][m]]];
        let exceptional = iter.is_multiple_of(10);
        let use_single = !exceptional && eig2x2_real(t2, s2).is_some();

        if use_single || exceptional {
            let shift = if exceptional {
                let c_val = b[m][m - 1] / a[m - 1][m - 1];
                let d_val = b[m - 1][m - 2] / a[m - 2][m - 2];
                0.75 * (c_val.abs() + d_val.abs())
            } else {
                let (l1, l2) = eig2x2_real(t2, s2).unwrap();
                let approx = b[m][m] / a[m][m];
                if (l1 - approx).abs() <= (l2 - approx).abs() {
                    l1
                } else {
                    l2
                }
            };
            let v0 = b[lo][lo] - shift * a[lo][lo];
            let v1 = b[lo + 1][lo];
            let (c0, s0) = givens(v0, v1);
            rot_rows(&mut b, lo, lo + 1, lo, n, c0, s0);
            rot_rows(&mut a, lo, lo + 1, lo, n, c0, s0);

            for k in lo..(hi - 1) {
                // Zero a[k+1][k] via right Givens on cols (k, k+1)
                let r = (a[k + 1][k + 1] * a[k + 1][k + 1] + a[k + 1][k] * a[k + 1][k]).sqrt();
                if r > 0.0 {
                    let cg = a[k + 1][k + 1] / r;
                    let sg = -a[k + 1][k] / r;
                    rot_cols(&mut a, k, k + 1, 0, k + 2, cg, sg);
                    a[k + 1][k] = 0.0;
                    rot_cols(&mut b, k, k + 1, 0, hi.min(k + 3), cg, sg);
                    rot_cols(&mut z, k, k + 1, 0, n, cg, sg);
                }
                if k + 2 < hi {
                    // Zero bulge b[k+2][k] via left Givens on rows (k+1, k+2)
                    let (cl, sl) = givens(b[k + 1][k], b[k + 2][k]);
                    rot_rows(&mut b, k + 1, k + 2, k, n, cl, sl);
                    b[k + 2][k] = 0.0;
                    rot_rows(&mut a, k + 1, k + 2, k + 1, n, cl, sl);
                }
            }
        } else {
            // Francis implicit double-shift QZ step (GVL 7.7.3)
            let p_tr = t2[0][0] / s2[0][0] + t2[1][1] / s2[1][1]
                - (t2[1][0] * s2[0][1]) / (s2[0][0] * s2[1][1]);
            let p_det =
                (t2[0][0] * t2[1][1] - t2[1][0] * t2[0][1]) / (s2[0][0] * s2[1][1]);
            let h00 = b[lo][lo] / a[lo][lo];
            let h01 = (b[lo][lo + 1] - h00 * a[lo][lo + 1]) / a[lo + 1][lo + 1];
            let h10 = b[lo + 1][lo] / a[lo][lo];
            let h11 = (b[lo + 1][lo + 1] - h10 * a[lo][lo + 1]) / a[lo + 1][lo + 1];
            let h21 = b[lo + 2][lo + 1] / a[lo + 1][lo + 1];

            let mut x = h00 * (h00 - p_tr) + h01 * h10 + p_det;
            let mut y = h10 * (h00 + h11 - p_tr);
            let mut w = h10 * h21;
            let sc = x.abs() + y.abs() + w.abs();
            if sc > 0.0 {
                x /= sc;
                y /= sc;
                w /= sc;
            }
            for k in lo..(hi - 2) {
                let (v, beta) = householder(&[x, y, w]);
                if beta != 0.0 {
                    let c0 = k.saturating_sub(if k == lo { 0 } else { 1 });
                    for col in c0..n {
                        let dot = v[0] * b[k][col] + v[1] * b[k + 1][col] + v[2] * b[k + 2][col];
                        b[k][col] -= beta * dot * v[0];
                        b[k + 1][col] -= beta * dot * v[1];
                        b[k + 2][col] -= beta * dot * v[2];
                    }
                    for col in k..n {
                        let dot = v[0] * a[k][col] + v[1] * a[k + 1][col] + v[2] * a[k + 2][col];
                        a[k][col] -= beta * dot * v[0];
                        a[k + 1][col] -= beta * dot * v[1];
                        a[k + 2][col] -= beta * dot * v[2];
                    }
                }
                // Restore upper-triangular A on (k..k+3) using right Givens rotations
                {
                    let r = (a[k + 2][k + 2] * a[k + 2][k + 2]
                        + a[k + 2][k + 1] * a[k + 2][k + 1])
                        .sqrt();
                    if r > 0.0 {
                        let cg = a[k + 2][k + 2] / r;
                        let sg = -a[k + 2][k + 1] / r;
                        rot_cols(&mut a, k + 1, k + 2, 0, k + 3, cg, sg);
                        a[k + 2][k + 1] = 0.0;
                        rot_cols(&mut b, k + 1, k + 2, 0, hi.min(k + 4), cg, sg);
                        rot_cols(&mut z, k + 1, k + 2, 0, n, cg, sg);
                    }
                }
                {
                    let r = (a[k + 2][k + 2] * a[k + 2][k + 2] + a[k + 2][k] * a[k + 2][k]).sqrt();
                    if r > 0.0 {
                        let cg = a[k + 2][k + 2] / r;
                        let sg = -a[k + 2][k] / r;
                        rot_cols(&mut a, k, k + 2, 0, k + 3, cg, sg);
                        a[k + 2][k] = 0.0;
                        rot_cols(&mut b, k, k + 2, 0, hi.min(k + 4), cg, sg);
                        rot_cols(&mut z, k, k + 2, 0, n, cg, sg);
                    }
                }
                {
                    let r = (a[k + 1][k + 1] * a[k + 1][k + 1] + a[k + 1][k] * a[k + 1][k]).sqrt();
                    if r > 0.0 {
                        let cg = a[k + 1][k + 1] / r;
                        let sg = -a[k + 1][k] / r;
                        rot_cols(&mut a, k, k + 1, 0, k + 2, cg, sg);
                        a[k + 1][k] = 0.0;
                        rot_cols(&mut b, k, k + 1, 0, hi.min(k + 4), cg, sg);
                        rot_cols(&mut z, k, k + 1, 0, n, cg, sg);
                    }
                }
                if k > lo {
                    b[k + 1][k - 1] = 0.0;
                    b[k + 2][k - 1] = 0.0;
                }
                x = b[k + 1][k];
                y = b[k + 2][k];
                w = if k + 3 < hi { b[k + 3][k] } else { 0.0 };
            }
            // Final 2x2 cleanup on (hi-2, hi-1)
            let k = hi - 2;
            let (cl, sl) = givens(x, y);
            rot_rows(&mut b, k, k + 1, k.saturating_sub(1), n, cl, sl);
            b[k + 1][k - 1] = 0.0;
            rot_rows(&mut a, k, k + 1, k, n, cl, sl);
            let r = (a[k + 1][k + 1] * a[k + 1][k + 1] + a[k + 1][k] * a[k + 1][k]).sqrt();
            if r > 0.0 {
                let cg = a[k + 1][k + 1] / r;
                let sg = -a[k + 1][k] / r;
                rot_cols(&mut a, k, k + 1, 0, k + 2, cg, sg);
                a[k + 1][k] = 0.0;
                rot_cols(&mut b, k, k + 1, 0, hi, cg, sg);
                rot_cols(&mut z, k, k + 1, 0, n, cg, sg);
            }
            // Clean tiny subdiagonal entries created by rounding
            for r_i in (lo + 2)..hi {
                for c_j in lo..(r_i - 1) {
                    if b[r_i][c_j].abs() <= eps * norm_b * 100.0 {
                        b[r_i][c_j] = 0.0;
                    }
                }
            }
        }
    }

    // 4. Reorder all stable blocks to top-left via adjacent block swaps
    let sub_tol = eps * mat_inf_norm(&b).max(1.0) * 16.0 + tol_b * 1e-3;
    let norm_s = mat_inf_norm(&a).max(1.0);
    let max_swaps = (n * n).max(1);
    let mut n_swaps = 0usize;
    loop {
        let blks = block_sizes(&b, sub_tol);
        let mut swapped = false;
        for idx in 0..blks.len().saturating_sub(1) {
            let (p1, n1) = blks[idx];
            let (p2, n2) = blks[idx + 1];
            let st1 = is_block_stable(&b, &a, p1, n1, norm_s);
            let st2 = is_block_stable(&b, &a, p2, n2, norm_s);
            if !st1 && st2 {
                n_swaps += 1;
                if n_swaps > max_swaps {
                    return Err(crate::errors::rc_err(
                        498,
                        "QZ block reordering did not converge",
                    ));
                }
                swap_qz_blocks(&mut b, &mut a, &mut z, p1, n1, n2)?;
                swapped = true;
                break;
            }
        }
        if !swapped {
            break;
        }
    }

    // Clean any tiny 2x2 real blocks and extract eigenvalues + k_stable
    let blks = block_sizes(&b, sub_tol);
    let mut eigs = Vec::with_capacity(n);
    let mut k_stable = 0usize;
    for (p, sz) in blks {
        if sz == 1 {
            let sii = a[p][p];
            let tii = b[p][p];
            if sii.abs() <= 1e-13 * norm_s {
                eigs.push((f64::INFINITY, 0.0));
            } else {
                let lam = tii / sii;
                if lam.abs() < 1.0 - 1e-12 {
                    k_stable += 1;
                }
                eigs.push((lam, 0.0));
            }
        } else {
            let t2 = [[b[p][p], b[p][p + 1]], [b[p + 1][p], b[p + 1][p + 1]]];
            let s2 = [[a[p][p], a[p][p + 1]], [0.0, a[p + 1][p + 1]]];
            let pair = eig2x2_pair(t2, s2);
            for &(re, im) in &pair {
                let mag = (re * re + im * im).sqrt();
                if mag.is_finite() && mag < 1.0 - 1e-12 {
                    k_stable += 1;
                }
                eigs.push((re, im));
            }
        }
    }

    Ok(QzResult {
        t: b,
        s: a,
        z,
        eigs,
        k_stable,
    })
}

// ---------------------------------------------------------------------------
// Perturbation / Linearization, Steady State, and Klein (2000) Solver
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct SolvedDsge {
    pub g: Vec<Vec<f64>>,
    pub h: Vec<Vec<f64>>,
    pub m: Vec<Vec<f64>>,
    pub sigma_x: Vec<Vec<f64>>,
    pub steady: Vec<f64>,
    pub eigs: Vec<(f64, f64)>,
    pub k_stable: usize,
    pub stable: bool,
    pub stability_msg: Option<String>,
}

/// Evaluate steady-state residual vector and optional Jacobian `df/dv` (`n x n`).
fn eval_steady_system(
    model: &DsgeModel,
    params: &[f64],
    ss: &[f64],
    with_jac: bool,
) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = model.n_var();
    let mut f = vec![0.0; n];
    let mut jac = if with_jac {
        mat_zeros(n, n)
    } else {
        Vec::new()
    };
    for i in 0..n {
        if with_jac {
            for j in 0..n {
                let (v, d) = eval_ss_dual(&model.eqs[i], params, ss, Some(j));
                if j == 0 {
                    f[i] = v;
                }
                jac[i][j] = d;
            }
        } else {
            f[i] = eval_ss_dual(&model.eqs[i], params, ss, None).0;
        }
    }
    (f, jac)
}

fn vec_inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0_f64, |a, &x| a.max(x.abs()))
}

fn solve_steady_from(
    model: &DsgeModel,
    params: &[f64],
    init: &[f64],
    tol: f64,
) -> Option<Vec<f64>> {
    let n = model.n_var();
    let mut x = init.to_vec();
    let target = tol.max(1e-13);

    for _iter in 0..80 {
        let (f, j) = eval_steady_system(model, params, &x, true);
        if f.iter().any(|v| !v.is_finite())
            || j.iter().flat_map(|r| r.iter()).any(|v| !v.is_finite())
        {
            return None;
        }
        let fnrm = vec_inf_norm(&f);
        if fnrm <= target {
            return Some(x);
        }
        let neg_f: Vec<f64> = f.iter().map(|v| -v).collect();
        let step = match solve_linear_system(&j, &neg_f) {
            Ok(s) if s.iter().all(|v| v.is_finite()) => s,
            _ => {
                // Damped normal equations (Levenberg-Marquardt fallback)
                let jt = mat_t(&j);
                let mut jtj = mat_mul(&jt, &j);
                for (d, row) in jtj.iter_mut().enumerate() {
                    row[d] += 1e-6 * (1.0 + row[d].abs());
                }
                let mut g = vec![0.0; n];
                for i in 0..n {
                    for k in 0..n {
                        g[i] += jt[i][k] * neg_f[k];
                    }
                }
                solve_linear_system(&jtj, &g).ok()?
            }
        };
        if vec_inf_norm(&step) < 1e-15 * (1.0 + vec_inf_norm(&x)) && fnrm < 1e-9 {
            return Some(x);
        }
        let merit0 = 0.5 * f.iter().map(|v| v * v).sum::<f64>();
        let mut alpha = 1.0_f64;
        let mut accepted = false;
        let mut cand = vec![0.0; n];
        for _ in 0..24 {
            let mut ok_dom = true;
            for k in 0..n {
                let nv = x[k] + alpha * step[k];
                if !nv.is_finite()
                    || (model.pos_vars[k] && nv <= 1e-9)
                    || (model.lt_one_vars[k] && nv >= 1.0 - 1e-9)
                {
                    ok_dom = false;
                    break;
                }
                cand[k] = nv;
            }
            if ok_dom {
                let (fc, _) = eval_steady_system(model, params, &cand, false);
                if fc.iter().all(|v| v.is_finite()) {
                    let merit = 0.5 * fc.iter().map(|v| v * v).sum::<f64>();
                    if merit < merit0 * (1.0 - 1e-4 * alpha) || merit <= target * target {
                        x = cand.clone();
                        accepted = true;
                        break;
                    }
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Accept tiny residual plateau
            if fnrm < 1e-10 {
                return Some(x);
            }
            return None;
        }
    }
    let (f, _) = eval_steady_system(model, params, &x, false);
    if vec_inf_norm(&f) < 1e-9 {
        Some(x)
    } else {
        None
    }
}

pub fn solve_steady_state(
    model: &DsgeModel,
    params: &[f64],
    steady_init: Option<&[f64]>,
    warm: Option<&[f64]>,
    tol: f64,
) -> Result<Vec<f64>, String> {
    let n = model.n_var();
    if model.kind == DsgeKind::Linear {
        return Ok(vec![0.0; n]);
    }
    if let Some(init) = steady_init {
        if init.len() == n {
            if let Some(sol) = solve_steady_from(model, params, init, tol) {
                return Ok(sol);
            }
        }
    }
    if let Some(w) = warm {
        if w.len() == n {
            if let Some(sol) = solve_steady_from(model, params, w, tol) {
                return Ok(sol);
            }
        }
    }
    let mut starts: Vec<Vec<f64>> = Vec::new();
    let make_start = |endo_v: f64, exo_v: f64, ctrl_v: f64| -> Vec<f64> {
        let mut s = vec![ctrl_v; n];
        for v in s.iter_mut().take(model.n_endo_states) {
            *v = endo_v;
        }
        for v in s.iter_mut().take(model.n_state()).skip(model.n_endo_states) {
            *v = exo_v;
        }
        for k in 0..n {
            if model.lt_one_vars[k] && s[k] >= 0.99 {
                s[k] = 0.5;
            }
        }
        s
    };
    starts.push(make_start(10.0, 1.0, 0.5));
    starts.push(make_start(15.0, 1.0, 0.5));
    starts.push(make_start(5.0, 1.0, 0.5));
    starts.push(make_start(1.0, 1.0, 1.0));
    starts.push(make_start(1.0, 1.0, 0.5));
    starts.push(make_start(2.0, 1.0, 0.5));
    starts.push(make_start(0.5, 1.0, 0.5));
    starts.push(make_start(20.0, 1.0, 1.0));
    starts.push(make_start(1.0, 1.0, 0.2));
    // Zero-centered start for models with zero or negative steady states (e.g. net inflation)
    starts.push(
        (0..n)
            .map(|k| if model.pos_vars[k] { 0.5 } else { 0.0 })
            .collect(),
    );
    for st in starts {
        if let Some(sol) = solve_steady_from(model, params, &st, tol) {
            return Ok(sol);
        }
    }
    Err(crate::errors::rc_err(498, "could not compute steady state"))
}

type LinearizedMatrices = (
    Vec<Vec<f64>>,
    Vec<Vec<f64>>,
    Vec<Vec<f64>>,
    Vec<Vec<f64>>,
    Vec<f64>,
);

/// Linearize model around steady state into `F1 x_{t+1} + F2 y_{t+1} + F3 x_t + F4 y_t = 0`.
fn linearize_model(
    model: &DsgeModel,
    params: &[f64],
    ss: &[f64],
    lintol: f64,
) -> Result<LinearizedMatrices, String> {
    let nx = model.n_state();
    let ny = model.n_control();
    let n = nx + ny;
    let mut f1 = mat_zeros(n, nx);
    let mut f2 = mat_zeros(n, ny);
    let mut f3 = mat_zeros(n, nx);
    let mut f4 = mat_zeros(n, ny);

    for i in 0..n {
        for j in 0..nx {
            let d_lead = eval_dual(&model.eqs[i], params, ss, ss, Some((j, true))).1;
            let d_cur = eval_dual(&model.eqs[i], params, ss, ss, Some((j, false))).1;
            let scale = if model.kind == DsgeKind::Nonlinear && !model.linear_approx {
                ss[j]
            } else {
                1.0
            };
            f1[i][j] = d_lead * scale;
            f3[i][j] = d_cur * scale;
        }
        for j in 0..ny {
            let slot = nx + j;
            let d_lead = eval_dual(&model.eqs[i], params, ss, ss, Some((slot, true))).1;
            let d_cur = eval_dual(&model.eqs[i], params, ss, ss, Some((slot, false))).1;
            let scale = if model.kind == DsgeKind::Nonlinear && !model.linear_approx {
                ss[slot]
            } else {
                1.0
            };
            f2[i][j] = d_lead * scale;
            f4[i][j] = d_cur * scale;
        }
    }

    // Check linearity for `dsge`
    let mut b0 = vec![1.0; nx];
    if model.kind == DsgeKind::Linear {
        let zero = vec![0.0; n];
        let mut test_c = vec![0.0; n];
        let mut test_l = vec![0.0; n];
        for j in 0..n {
            test_c[j] = 1.37 + 0.19 * (j as f64) * if j % 2 == 0 { 1.0 } else { -1.0 };
            test_l[j] = -0.83 + 0.23 * (j as f64) * if j % 2 == 0 { 1.0 } else { -1.0 };
        }
        let neg_c: Vec<f64> = test_c.iter().map(|v| -v).collect();
        let neg_l: Vec<f64> = test_l.iter().map(|v| -v).collect();
        for i in 0..n {
            let f0 = eval_dual(&model.eqs[i], params, &zero, &zero, None).0;
            let mut nonlin = !f0.is_finite() || f0.abs() > lintol;
            for (tc, tl) in [(&test_c, &test_l), (&neg_c, &neg_l)] {
                if nonlin {
                    break;
                }
                let ft = eval_dual(&model.eqs[i], params, tc, tl, None).0;
                let mut lin_pred = 0.0;
                for j in 0..nx {
                    let dl = eval_dual(&model.eqs[i], params, tc, tl, Some((j, true))).1;
                    let dc = eval_dual(&model.eqs[i], params, tc, tl, Some((j, false))).1;
                    if !dl.is_finite()
                        || !dc.is_finite()
                        || (dl - f1[i][j]).abs() > lintol * (1.0 + f1[i][j].abs())
                        || (dc - f3[i][j]).abs() > lintol * (1.0 + f3[i][j].abs())
                    {
                        nonlin = true;
                        break;
                    }
                    lin_pred += f1[i][j] * tl[j] + f3[i][j] * tc[j];
                }
                for j in 0..ny {
                    if nonlin {
                        break;
                    }
                    let slot = nx + j;
                    let dl = eval_dual(&model.eqs[i], params, tc, tl, Some((slot, true))).1;
                    let dc = eval_dual(&model.eqs[i], params, tc, tl, Some((slot, false))).1;
                    if !dl.is_finite()
                        || !dc.is_finite()
                        || (dl - f2[i][j]).abs() > lintol * (1.0 + f2[i][j].abs())
                        || (dc - f4[i][j]).abs() > lintol * (1.0 + f4[i][j].abs())
                    {
                        nonlin = true;
                        break;
                    }
                    lin_pred += f2[i][j] * tl[slot] + f4[i][j] * tc[slot];
                }
                if !ft.is_finite() || (ft - lin_pred).abs() > lintol * (1.0 + ft.abs()) {
                    nonlin = true;
                }
            }
            if nonlin {
                return Err(crate::errors::rc_err(
                    498,
                    format!(
                        "model equation {} is not linear in variables",
                        i + 1
                    ),
                ));
            }
        }
        for (si, lhs_e) in &model.state_lhs {
            let d = eval_dual(lhs_e, params, &zero, &zero, Some((*si, true))).1;
            if !d.is_finite() || d.abs() < 1e-14 {
                return Err(crate::errors::rc_err(
                    498,
                    format!(
                        "state variable '{}' has zero coefficient on left-hand side",
                        model.states[*si]
                    ),
                ));
            }
            b0[*si] = d;
        }
    }

    if f1.iter().flat_map(|r| r.iter()).any(|v| !v.is_finite())
        || f2.iter().flat_map(|r| r.iter()).any(|v| !v.is_finite())
        || f3.iter().flat_map(|r| r.iter()).any(|v| !v.is_finite())
        || f4.iter().flat_map(|r| r.iter()).any(|v| !v.is_finite())
    {
        return Err(crate::errors::rc_err(498, "non-finite Jacobian entries during linearization"));
    }

    Ok((f1, f2, f3, f4, b0))
}

/// Solve discrete Lyapunov equation `Sigma = H Sigma H^T + Q`.
pub fn solve_lyapunov(h: &[Vec<f64>], q: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = h.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut a = h.to_vec();
    let mut p = q.to_vec();
    for _ in 0..64 {
        let ap = mat_mul(&a, &p);
        let at = mat_t(&a);
        let apat = mat_mul(&ap, &at);
        let p_new = mat_add(&p, &apat);
        let a_new = mat_mul(&a, &a);
        let diff = p_new
            .iter()
            .zip(p.iter())
            .flat_map(|(r1, r2)| r1.iter().zip(r2.iter()).map(|(x, y)| (x - y).abs()))
            .fold(0.0_f64, f64::max);
        let pnorm = mat_inf_norm(&p_new).max(1.0);
        let anorm = mat_inf_norm(&a_new);
        p = p_new;
        a = a_new;
        if !pnorm.is_finite() || pnorm > 1e18 {
            break;
        }
        if anorm < 1e-13 && diff < 1e-13 * pnorm {
            for i in 0..n {
                for j in (i + 1)..n {
                    let sym = 0.5 * (p[i][j] + p[j][i]);
                    p[i][j] = sym;
                    p[j][i] = sym;
                }
            }
            return Ok(p);
        }
    }
    // Kronecker fallback: (I - H ⊗ H) vec(Sigma) = vec(Q)
    if n <= 12 {
        let m = n * n;
        let mut sys = mat_eye(m);
        let mut rhs = vec![0.0; m];
        for i in 0..n {
            for j in 0..n {
                let row = i * n + j;
                rhs[row] = q[i][j];
                for k in 0..n {
                    for l in 0..n {
                        sys[row][k * n + l] -= h[i][k] * h[j][l];
                    }
                }
            }
        }
        let vec_p = solve_linear_system(&sys, &rhs)?;
        let mut out = mat_zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                out[i][j] = vec_p[i * n + j];
            }
        }
        for i in 0..n {
            for j in (i + 1)..n {
                let sym = 0.5 * (out[i][j] + out[j][i]);
                out[i][j] = sym;
                out[j][i] = sym;
            }
        }
        if out.iter().flat_map(|r| r.iter()).all(|v| v.is_finite()) {
            return Ok(out);
        }
    }
    Err(crate::errors::rc_err(498, "could not compute stationary state covariance"))
}

pub fn solve_dsge(
    model: &DsgeModel,
    theta: &[f64],
    steady_init: Option<&[f64]>,
    warm_ss: Option<&[f64]>,
    steady_tol: f64,
    lintol: f64,
) -> Result<SolvedDsge, String> {
    let np = model.n_param();
    let nx = model.n_state();
    let ny = model.n_control();
    let ns = model.n_shock();
    let params = &theta[..np];
    let sigmas = &theta[np..];

    let steady = solve_steady_state(model, params, steady_init, warm_ss, steady_tol)?;
    let (f1, f2, f3, f4, b0) = linearize_model(model, params, &steady, lintol)?;

    // Build A = [F1 F2], B = [-F3 -F4]
    let n = nx + ny;
    let mut a = mat_zeros(n, n);
    let mut b = mat_zeros(n, n);
    for i in 0..n {
        for j in 0..nx {
            a[i][j] = f1[i][j];
            b[i][j] = -f3[i][j];
        }
        for j in 0..ny {
            a[i][nx + j] = f2[i][j];
            b[i][nx + j] = -f4[i][j];
        }
    }

    let qz = real_qz_ordered(&b, &a)?;
    if qz.k_stable != nx {
        let msg = if qz.k_stable > nx {
            "The number of stable eigenvalues is greater than the number of state variables."
        } else {
            "The number of stable eigenvalues is less than the number of state variables."
        };
        return Ok(SolvedDsge {
            g: mat_zeros(ny, nx),
            h: mat_zeros(nx, nx),
            m: mat_zeros(nx, ns),
            sigma_x: mat_zeros(nx, nx),
            steady,
            eigs: qz.eigs,
            k_stable: qz.k_stable,
            stable: false,
            stability_msg: Some(msg.to_string()),
        });
    }

    let mut z11 = mat_zeros(nx, nx);
    let mut z21 = mat_zeros(ny, nx);
    let mut s11 = mat_zeros(nx, nx);
    let mut t11 = mat_zeros(nx, nx);
    for i in 0..nx {
        for j in 0..nx {
            z11[i][j] = qz.z[i][j];
            s11[i][j] = qz.s[i][j];
            t11[i][j] = qz.t[i][j];
        }
    }
    for i in 0..ny {
        for j in 0..nx {
            z21[i][j] = qz.z[nx + i][j];
        }
    }

    // G = Z21 * Z11^{-1}, H = Z11 * S11^{-1} * T11 * Z11^{-1}
    let z11_inv = solve_mat(&z11, &mat_eye(nx))
        .map_err(|_| crate::errors::rc_err(498, "model solution matrix Z11 is singular"))?;
    let s11_inv = solve_mat(&s11, &mat_eye(nx))
        .map_err(|_| crate::errors::rc_err(498, "model solution matrix S11 is singular"))?;
    let g = mat_mul(&z21, &z11_inv);
    let h = mat_mul(&mat_mul(&z11, &mat_mul(&s11_inv, &t11)), &z11_inv);

    let mut m = mat_zeros(nx, ns);
    for (j, &si) in model.shock_state_idx.iter().enumerate() {
        m[si][j] = sigmas[j] / b0[si];
    }
    let q_x = mat_mul(&m, &mat_t(&m));
    let sigma_x = solve_lyapunov(&h, &q_x)?;

    Ok(SolvedDsge {
        g,
        h,
        m,
        sigma_x,
        steady,
        eigs: qz.eigs,
        k_stable: qz.k_stable,
        stable: true,
        stability_msg: None,
    })
}

// ---------------------------------------------------------------------------
// Kalman Filter, Predictions, Autocovariances, and IRFs
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct KalmanResult {
    pub ll: f64,
    pub ll_t: Vec<f64>,
    pub x_pred: Vec<Vec<f64>>,
    pub x_filt: Vec<Vec<f64>>,
    pub y_pred: Vec<Vec<f64>>,
    pub y_rmse: Vec<Vec<f64>>,
    pub x_pred_rmse: Vec<Vec<f64>>,
    pub x_filt_rmse: Vec<Vec<f64>>,
}

pub fn kalman_filter(
    model: &DsgeModel,
    sol: &SolvedDsge,
    y_data: &[Vec<Option<f64>>],
    means: &[f64],
    dynamic_from: Option<usize>,
    store_series: bool,
) -> Result<KalmanResult, String> {
    let t_len = y_data.len();
    let nx = model.n_state();
    let nobs = model.observed.len();

    let mut z_obs = mat_zeros(nobs, nx);
    for (r, &ci) in model.observed_ctrl_idx.iter().enumerate() {
        z_obs[r].copy_from_slice(&sol.g[ci]);
    }
    let q_x = mat_mul(&sol.m, &mat_t(&sol.m));
    let h_t = mat_t(&sol.h);

    let mut x = vec![0.0; nx];
    let mut p = sol.sigma_x.clone();
    let mut ll = 0.0;
    let mut ll_t = if store_series {
        Vec::with_capacity(t_len)
    } else {
        Vec::new()
    };
    let mut x_pred = if store_series { Vec::with_capacity(t_len) } else { Vec::new() };
    let mut x_filt = if store_series { Vec::with_capacity(t_len) } else { Vec::new() };
    let mut y_pred = if store_series { Vec::with_capacity(t_len) } else { Vec::new() };
    let mut y_rmse = if store_series { Vec::with_capacity(t_len) } else { Vec::new() };
    let mut x_pred_rmse = if store_series { Vec::with_capacity(t_len) } else { Vec::new() };
    let mut x_filt_rmse = if store_series { Vec::with_capacity(t_len) } else { Vec::new() };

    let ln2pi = (2.0 * std::f64::consts::PI).ln();

    for (t, y_row) in y_data.iter().enumerate() {
        if store_series {
            x_pred.push(x.clone());
            x_pred_rmse.push((0..nx).map(|i| p[i][i].max(0.0).sqrt()).collect());
            let mut yp = vec![0.0; nobs];
            let mut yr = vec![0.0; nobs];
            for i in 0..nobs {
                let mut mu = means[i];
                for j in 0..nx {
                    mu += z_obs[i][j] * x[j];
                }
                yp[i] = mu;
                let mut var = 0.0;
                for j in 0..nx {
                    for k in 0..nx {
                        var += z_obs[i][j] * p[j][k] * z_obs[i][k];
                    }
                }
                yr[i] = var.max(0.0).sqrt();
            }
            y_pred.push(yp);
            y_rmse.push(yr);
        }

        let in_dynamic = dynamic_from.is_some_and(|d0| t >= d0);
        let obs_idx: Vec<usize> = if in_dynamic {
            Vec::new()
        } else {
            (0..nobs)
                .filter(|&i| y_row[i].is_some_and(f64::is_finite))
                .collect()
        };

        if obs_idx.is_empty() {
            if store_series {
                ll_t.push(0.0);
                x_filt.push(x.clone());
                x_filt_rmse.push((0..nx).map(|i| p[i][i].max(0.0).sqrt()).collect());
            }
            let mut x_next = vec![0.0; nx];
            for i in 0..nx {
                for j in 0..nx {
                    x_next[i] += sol.h[i][j] * x[j];
                }
            }
            p = mat_add(&mat_mul(&mat_mul(&sol.h, &p), &h_t), &q_x);
            for i in 0..nx {
                for j in (i + 1)..nx {
                    let sym = 0.5 * (p[i][j] + p[j][i]);
                    p[i][j] = sym;
                    p[j][i] = sym;
                }
            }
            x = x_next;
            continue;
        }

        let d = obs_idx.len();
        let mut v = vec![0.0; d];
        for (a, &oi) in obs_idx.iter().enumerate() {
            let mut yhat = 0.0;
            for j in 0..nx {
                yhat += z_obs[oi][j] * x[j];
            }
            v[a] = (y_row[oi].unwrap() - means[oi]) - yhat;
        }

        let mut f_mat = mat_zeros(d, d);
        let mut pz_t = mat_zeros(nx, d);
        for i in 0..nx {
            for (b, &oj) in obs_idx.iter().enumerate() {
                let mut acc = 0.0;
                for k in 0..nx {
                    acc += p[i][k] * z_obs[oj][k];
                }
                pz_t[i][b] = acc;
            }
        }
        for (a, &oi) in obs_idx.iter().enumerate() {
            for b in 0..=a {
                let mut acc = 0.0;
                for k in 0..nx {
                    acc += z_obs[oi][k] * pz_t[k][b];
                }
                f_mat[a][b] = acc;
                f_mat[b][a] = acc;
            }
        }

        let Some((log_det, chol_l)) = log_det_cholesky(&f_mat) else {
            return Err(crate::errors::rc_err(498, "singular innovation covariance in Kalman filter"));
        };
        let f_inv_v = chol_solve_vec(&chol_l, &v);
        let quad: f64 = v.iter().zip(f_inv_v.iter()).map(|(a, b)| a * b).sum();
        let contrib = -0.5 * ((d as f64) * ln2pi + log_det + quad);
        if !contrib.is_finite() {
            return Err(crate::errors::rc_err(498, "non-finite log likelihood contribution"));
        }
        ll += contrib;
        if store_series {
            ll_t.push(contrib);
        }

        // Update state: x_{t|t} = x + P Z' F^{-1} v
        let mut xf = x.clone();
        for i in 0..nx {
            let mut acc = 0.0;
            for a in 0..d {
                acc += pz_t[i][a] * f_inv_v[a];
            }
            xf[i] += acc;
        }
        // K = P Z' F^{-1}, P_{t|t} = (I - K Z) P (I - K Z)^T (Joseph form)
        let f_inv = chol_invert(&chol_l);
        let k_gain = mat_mul(&pz_t, &f_inv);
        let mut ikz = mat_eye(nx);
        for i in 0..nx {
            for j in 0..nx {
                let mut acc = 0.0;
                for (a, &oi) in obs_idx.iter().enumerate() {
                    acc += k_gain[i][a] * z_obs[oi][j];
                }
                ikz[i][j] -= acc;
            }
        }
        let mut pf = mat_mul(&mat_mul(&ikz, &p), &mat_t(&ikz));
        for i in 0..nx {
            for j in (i + 1)..nx {
                let sym = 0.5 * (pf[i][j] + pf[j][i]);
                pf[i][j] = sym;
                pf[j][i] = sym;
            }
        }
        if store_series {
            x_filt.push(xf.clone());
            x_filt_rmse.push((0..nx).map(|i| pf[i][i].max(0.0).sqrt()).collect());
        }

        let mut x_next = vec![0.0; nx];
        for i in 0..nx {
            for j in 0..nx {
                x_next[i] += sol.h[i][j] * xf[j];
            }
        }
        p = mat_add(&mat_mul(&mat_mul(&sol.h, &pf), &h_t), &q_x);
        for i in 0..nx {
            for j in (i + 1)..nx {
                let sym = 0.5 * (p[i][j] + p[j][i]);
                p[i][j] = sym;
                p[j][i] = sym;
            }
        }
        x = x_next;
    }

    Ok(KalmanResult {
        ll,
        ll_t,
        x_pred,
        x_filt,
        y_pred,
        y_rmse,
        x_pred_rmse,
        x_filt_rmse,
    })
}

/// Theoretical covariance `Cov(L^lag1 y_{ctrl1}, L^lag2 y_{ctrl2})`.
pub fn control_autocov(sol: &SolvedDsge, ctrl1: usize, lag1: usize, ctrl2: usize, lag2: usize) -> f64 {
    let nx = sol.h.len();
    let g1 = &sol.g[ctrl1];
    let g2 = &sol.g[ctrl2];
    let (a, b, d) = if lag2 >= lag1 {
        (g1, g2, lag2 - lag1)
    } else {
        (g2, g1, lag1 - lag2)
    };
    // Compute v = H^d * Sigma_x * b
    let mut sb = vec![0.0; nx];
    for i in 0..nx {
        for j in 0..nx {
            sb[i] += sol.sigma_x[i][j] * b[j];
        }
    }
    let mut v = sb;
    for _ in 0..d {
        let mut nv = vec![0.0; nx];
        for i in 0..nx {
            for j in 0..nx {
                nv[i] += sol.h[i][j] * v[j];
            }
        }
        v = nv;
    }
    a.iter().zip(v.iter()).map(|(x, y)| x * y).sum()
}

/// Observed-control autocovariance matrices `Gamma_0 .. Gamma_max_lag`.
fn observed_autocovs(model: &DsgeModel, sol: &SolvedDsge, max_lag: usize) -> Vec<Vec<Vec<f64>>> {
    let nobs = model.observed.len();
    let nx = model.n_state();
    let mut z_obs = mat_zeros(nobs, nx);
    for (r, &ci) in model.observed_ctrl_idx.iter().enumerate() {
        z_obs[r].copy_from_slice(&sol.g[ci]);
    }
    let z_t = mat_t(&z_obs);
    let mut h_pow_sig = sol.sigma_x.clone();
    let mut out = Vec::with_capacity(max_lag + 1);
    for lag in 0..=max_lag {
        if lag > 0 {
            h_pow_sig = mat_mul(&sol.h, &h_pow_sig);
        }
        out.push(mat_mul(&mat_mul(&z_obs, &h_pow_sig), &z_t));
    }
    out
}

/// Compute IRFs for all shocks (`n_shock`) and all variables (`[controls..., states...]`).
/// Layout: `irfs[shock_idx][var_idx][step]` for `step = 0..=steps`.
pub fn compute_irfs(model: &DsgeModel, sol: &SolvedDsge, steps: usize) -> Vec<Vec<Vec<f64>>> {
    let nx = model.n_state();
    let ny = model.n_control();
    let ns = model.n_shock();
    let mut out = vec![vec![vec![0.0; steps + 1]; ny + nx]; ns];
    for j in 0..ns {
        let mut x: Vec<f64> = (0..nx).map(|r| sol.m[r][j]).collect();
        for s in 0..=steps {
            for ci in 0..ny {
                let mut yv = 0.0;
                for k in 0..nx {
                    yv += sol.g[ci][k] * x[k];
                }
                out[j][ci][s] = yv;
            }
            for xi in 0..nx {
                out[j][ny + xi][s] = x[xi];
            }
            let mut xn = vec![0.0; nx];
            for r in 0..nx {
                for k in 0..nx {
                    xn[r] += sol.h[r][k] * x[k];
                }
            }
            x = xn;
        }
    }
    out
}

// ---------------------------------------------------------------------------
// Linear Constraints Projection (`theta = theta0 + T * psi`)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ConstraintSystem {
    /// `k x (p + 1)` Stata `e(Cns)` matrix: each row `[a_0 .. a_{p-1}, r]` means `sum a_j theta_j = r`.
    pub cns_mat: Vec<Vec<f64>>,
    /// Human-readable constraint descriptions.
    pub descriptions: Vec<String>,
    /// Feasible point satisfying `A * theta0 = r`.
    pub theta0: Vec<f64>,
    /// Orthonormal null-space basis `T` (`p x d_free`).
    pub null_basis: Vec<Vec<f64>>,
    /// Which individual parameters are strictly fixed (`||row_j(T)|| == 0`).
    pub is_fixed: Vec<bool>,
}

impl ConstraintSystem {
    pub fn unconstrained(theta: &[f64]) -> Self {
        let p = theta.len();
        Self {
            cns_mat: Vec::new(),
            descriptions: Vec::new(),
            theta0: theta.to_vec(),
            null_basis: mat_eye(p),
            is_fixed: vec![false; p],
        }
    }

    pub fn d_free(&self) -> usize {
        if self.null_basis.is_empty() {
            0
        } else {
            self.null_basis[0].len()
        }
    }

    pub fn project_to_theta(&self, psi: &[f64]) -> Vec<f64> {
        let p = self.theta0.len();
        let d = psi.len();
        let mut th = self.theta0.clone();
        for i in 0..p {
            for j in 0..d {
                th[i] += self.null_basis[i][j] * psi[j];
            }
        }
        th
    }

    pub fn project_to_psi(&self, theta: &[f64]) -> Vec<f64> {
        let p = self.theta0.len();
        let d = self.d_free();
        let mut psi = vec![0.0; d];
        for j in 0..d {
            let mut acc = 0.0;
            for i in 0..p {
                acc += self.null_basis[i][j] * (theta[i] - self.theta0[i]);
            }
            psi[j] = acc;
        }
        psi
    }

    pub fn from_equations(
        init_theta: &[f64],
        rows: &[(Vec<f64>, f64, String)],
    ) -> Result<Self, String> {
        let p = init_theta.len();
        if rows.is_empty() {
            return Ok(Self::unconstrained(init_theta));
        }
        let mut a = mat_zeros(rows.len(), p);
        let mut r = vec![0.0; rows.len()];
        let mut cns_mat = Vec::with_capacity(rows.len());
        let mut descriptions = Vec::with_capacity(rows.len());
        for (i, (coeffs, rhs, desc)) in rows.iter().enumerate() {
            a[i].copy_from_slice(coeffs);
            r[i] = *rhs;
            let mut cm = coeffs.clone();
            cm.push(*rhs);
            cns_mat.push(cm);
            descriptions.push(desc.clone());
        }

        // Compute SVD of A (`m x p`) to get particular solution and orthonormal null space
        let mut flat = Vec::with_capacity(rows.len() * p);
        for row in &a {
            flat.extend_from_slice(row);
        }
        let am = Mat {
            r: rows.len(),
            c: p,
            d: flat,
        };
        let (u, s, vt) = svd_decomp(&am)?;
        let s0 = s.d.first().copied().unwrap_or(0.0).max(1.0);
        let mut rank = 0usize;
        for &sv in &s.d {
            if sv > 1e-12 * s0 {
                rank += 1;
            }
        }
        // Particular shift: theta0 = init_theta + A^+ (r - A init_theta)
        let mut res = r.clone();
        for i in 0..rows.len() {
            for j in 0..p {
                res[i] -= a[i][j] * init_theta[j];
            }
        }
        let mut theta0 = init_theta.to_vec();
        for k in 0..rank {
            let mut ut_res = 0.0;
            for (i, &ri) in res.iter().enumerate() {
                ut_res += u.d[i * u.c + k] * ri;
            }
            let coeff = ut_res / s.d[k];
            for (j, thj) in theta0.iter_mut().enumerate() {
                *thj += coeff * vt.d[k * vt.c + j];
            }
        }
        // Verify consistency of all constraint rows: ||A * theta0 - r|| <= tol
        for i in 0..rows.len() {
            let lhs_i: f64 = a[i]
                .iter()
                .zip(theta0.iter())
                .map(|(aij, thj)| aij * thj)
                .sum();
            if (lhs_i - r[i]).abs() > 1e-7 * (1.0 + r[i].abs()) {
                return Err(crate::errors::rc_err(
                    412,
                    format!("inconsistent constraints: {}", descriptions[i]),
                ));
            }
        }

        // Null space basis: orthogonal complement of row basis via Gram-Schmidt
        let mut row_basis: Vec<Vec<f64>> = Vec::with_capacity(rank);
        for k in 0..rank {
            let mut v = vec![0.0; p];
            for (j, vj) in v.iter_mut().enumerate() {
                *vj = vt.d[k * vt.c + j];
            }
            row_basis.push(v);
        }
        let mut null_cols: Vec<Vec<f64>> = Vec::new();
        for j in 0..p {
            let mut e = vec![0.0; p];
            e[j] = 1.0;
            for b in &row_basis {
                let dot: f64 = e.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
                for i in 0..p {
                    e[i] -= dot * b[i];
                }
            }
            for b in &null_cols {
                let dot: f64 = e.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
                for i in 0..p {
                    e[i] -= dot * b[i];
                }
            }
            let nrm = e.iter().map(|x| x * x).sum::<f64>().sqrt();
            if nrm > 1e-10 {
                for ei in &mut e {
                    *ei /= nrm;
                }
                null_cols.push(e);
            }
        }

        let d_free = null_cols.len();
        let mut null_basis = mat_zeros(p, d_free);
        let mut is_fixed = vec![false; p];
        for i in 0..p {
            let mut sq = 0.0;
            for (j, col) in null_cols.iter().enumerate() {
                null_basis[i][j] = col[i];
                sq += col[i] * col[i];
            }
            is_fixed[i] = sq.sqrt() < 1e-10;
        }

        Ok(Self {
            cns_mat,
            descriptions,
            theta0,
            null_basis,
            is_fixed,
        })
    }
}

// ---------------------------------------------------------------------------
// Iskrev (2010) Local Identification Check
// ---------------------------------------------------------------------------

pub fn check_identification(
    model: &DsgeModel,
    theta: &[f64],
    cns: &ConstraintSystem,
    steady_init: Option<&[f64]>,
    steady_tol: f64,
    lintol: f64,
    idtol: f64,
) -> Result<(), Vec<String>> {
    let d_free = cns.d_free();
    if d_free == 0 {
        return Ok(());
    }
    let psi0 = cns.project_to_psi(theta);
    let nobs = model.observed.len();
    let max_lag = 20usize;

    let moments = |psi: &[f64]| -> Option<Vec<f64>> {
        let th = cns.project_to_theta(psi);
        // Ensure shock SDs stay positive
        for &s in &th[model.n_param()..] {
            if s <= 1e-12 {
                return None;
            }
        }
        let sol = solve_dsge(model, &th, steady_init, None, steady_tol, lintol).ok()?;
        if !sol.stable {
            return None;
        }
        let gammas = observed_autocovs(model, &sol, max_lag);
        let mut v = Vec::new();
        // vech(Gamma_0)
        for i in 0..nobs {
            for j in i..nobs {
                v.push(gammas[0][i][j]);
            }
        }
        // vec(Gamma_1 .. Gamma_max_lag)
        for g in gammas.iter().skip(1) {
            for row in g {
                v.extend_from_slice(row);
            }
        }
        Some(v)
    };

    let Some(m0) = moments(&psi0) else {
        return Ok(());
    };
    let nm = m0.len();
    let np = model.n_param();
    // Extract diagonal variances Gamma_0(a, a) from vech(Gamma_0) to normalize
    // each autocovariance row by sqrt(Gamma_0(a, a) * Gamma_0(b, b)).
    let mut diag = vec![0.0; nobs];
    let mut idx = 0usize;
    for (a, da) in diag.iter_mut().enumerate() {
        for b in a..nobs {
            if a == b {
                *da = m0[idx];
            }
            idx += 1;
        }
    }
    let sd_obs: Vec<f64> = diag
        .iter()
        .map(|&v| if v > 1e-300 { v.sqrt() } else { 1.0 })
        .collect();
    let mut row_scales = Vec::with_capacity(nm);
    for a in 0..nobs {
        for b in a..nobs {
            let s = sd_obs[a] * sd_obs[b];
            row_scales.push(if s > 1e-300 { s } else { 1.0 });
        }
    }
    for _lag in 1..=max_lag {
        for a in 0..nobs {
            for b in 0..nobs {
                let s = sd_obs[a] * sd_obs[b];
                row_scales.push(if s > 1e-300 { s } else { 1.0 });
            }
        }
    }
    let th_scale: Vec<f64> = theta
        .iter()
        .enumerate()
        .map(|(i, &v)| {
            if i >= np {
                v.abs().max(1e-30)
            } else {
                v.abs().max(1.0)
            }
        })
        .collect();
    let psi_scale: Vec<f64> = (0..d_free)
        .map(|j| {
            let s = cns
                .null_basis
                .iter()
                .enumerate()
                .map(|(i, row)| (row[j] * th_scale[i]).powi(2))
                .sum::<f64>()
                .sqrt();
            if s > 1e-30 { s } else { 1.0 }
        })
        .collect();
    let step_caps = safe_psi_step_caps(cns, &psi0, np);
    let mut jac_flat = vec![0.0; nm * d_free];
    let mut col_norms = vec![0.0; d_free];
    for j in 0..d_free {
        let h = (1e-6 * (1.0 + psi0[j].abs())).max(1e-12).min(step_caps[j]);
        let mut pp = psi0.clone();
        let mut pm = psi0.clone();
        pp[j] += h;
        pm[j] -= h;
        let mut col = match (moments(&pp), moments(&pm)) {
            (Some(mp), Some(mm)) => (0..nm).map(|i| (mp[i] - mm[i]) / (2.0 * h)).collect::<Vec<_>>(),
            (Some(mp), None) => (0..nm).map(|i| (mp[i] - m0[i]) / h).collect::<Vec<_>>(),
            (None, Some(mm)) => (0..nm).map(|i| (m0[i] - mm[i]) / h).collect::<Vec<_>>(),
            (None, None) => vec![0.0; nm],
        };
        for i in 0..nm {
            col[i] *= psi_scale[j] / row_scales[i];
        }
        let nrm = col.iter().map(|v| v * v).sum::<f64>().sqrt();
        col_norms[j] = nrm;
        for i in 0..nm {
            jac_flat[i * d_free + j] = col[i];
        }
    }

    // Check scale-normalized SVD rank and zero-norm columns.
    let mut bad_psi = vec![false; d_free];
    for (j, &cn) in col_norms.iter().enumerate() {
        if cn <= idtol {
            bad_psi[j] = true;
        }
    }

    let jm = Mat {
        r: nm,
        c: d_free,
        d: jac_flat,
    };
    if let Ok((_u, s, vt)) = svd_decomp(&jm) {
        let s0 = s.d.first().copied().unwrap_or(0.0).max(1e-12);
        for (k, &sv) in s.d.iter().enumerate() {
            if sv <= idtol * s0 {
                for j in 0..d_free {
                    if vt.d[k * vt.c + j].abs() > 0.05 {
                        bad_psi[j] = true;
                    }
                }
            }
        }
    }

    if !bad_psi.iter().any(|&b| b) {
        return Ok(());
    }

    // Map bad psi directions back to original parameter names
    let stripes = model.param_stripes();
    let mut bad_names = Vec::new();
    for (i, (_, nm)) in stripes.iter().enumerate() {
        let mut loading = 0.0_f64;
        for (j, &is_bad) in bad_psi.iter().enumerate() {
            if is_bad {
                loading = loading.max(cns.null_basis[i][j].abs());
            }
        }
        if loading > 0.05 {
            bad_names.push(nm.clone());
        }
    }
    Err(bad_names)
}

// ---------------------------------------------------------------------------
// Estimation Engine (BFGS -> Modified NR + OIM / Robust VCE)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct DsgeConfig {
    pub solve_only: bool,
    pub noidencheck: bool,
    #[allow(dead_code)]
    pub nodemean: bool,
    pub post_on_err: bool,
    pub robust: bool,
    pub max_iter: usize,
    pub bfgs_iters: usize,
    pub tol: f64,
    pub ltol: f64,
    pub nrtol: f64,
    pub idtol: f64,
    pub lintol: f64,
    pub steady_tol: f64,
    pub steady_init: Option<Vec<f64>>,
    pub nolog: bool,
    pub technique: String,
    pub quiet: bool,
}

impl Default for DsgeConfig {
    fn default() -> Self {
        Self {
            solve_only: false,
            noidencheck: false,
            nodemean: false,
            post_on_err: false,
            robust: false,
            max_iter: 300,
            bfgs_iters: 5,
            tol: 1e-6,
            ltol: 1e-7,
            nrtol: 1e-5,
            idtol: 1e-6,
            lintol: 1e-12,
            steady_tol: 1e-17,
            steady_init: None,
            nolog: false,
            technique: "bfgs 5 nr".to_string(),
            quiet: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct DsgeEstimation {
    pub model: DsgeModel,
    pub theta: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub vcov_modelbased: Vec<Vec<f64>>,
    pub gradient: Vec<f64>,
    pub cns: ConstraintSystem,
    pub sol: SolvedDsge,
    pub ll: f64,
    pub ilog: Vec<f64>,
    pub converged: bool,
    pub ic: usize,
    pub rc: i32,
    pub rank: usize,
    pub idencheck: String,
    pub vce: String,
    pub means: Vec<f64>,
    pub y_data: Vec<Vec<Option<f64>>>,
    #[allow(dead_code)]
    pub t_vals: Vec<f64>,
    pub sample_mask: Vec<bool>,
    pub t_var: String,
    pub t_min: f64,
    pub t_max: f64,
    pub t_mins: String,
    pub t_maxs: String,
    pub tsfmt: String,
    pub cmdline: String,
    pub solve_only: bool,
    #[allow(dead_code)]
    pub nodemean: bool,
    pub steady_tol: f64,
    pub lintol: f64,
    pub steady_init: Option<Vec<f64>>,
    pub technique: String,
}

fn safe_psi_step_caps(cns: &ConstraintSystem, psi: &[f64], np: usize) -> Vec<f64> {
    let th = cns.project_to_theta(psi);
    let d = psi.len();
    let mut caps = vec![f64::INFINITY; d];
    for j in 0..d {
        for (k, row) in cns.null_basis.iter().enumerate().skip(np) {
            let tkj = row[j].abs();
            if tkj > 1e-12 {
                let cap = 0.25 * th[k].abs() / tkj;
                if cap < caps[j] {
                    caps[j] = cap;
                }
            }
        }
    }
    caps
}

/// Central-difference Hessian of `f` at `x` (`d x d`).
fn numeric_hessian<F>(f: &mut F, x: &[f64], f0: f64, step_caps: &[f64]) -> Option<Vec<Vec<f64>>>
where
    F: FnMut(&[f64]) -> Option<f64>,
{
    let d = x.len();
    let mut h_step = vec![0.0; d];
    for j in 0..d {
        let raw = 1e-4 * (0.1 + x[j].abs());
        let cap = step_caps.get(j).copied().unwrap_or(f64::INFINITY);
        h_step[j] = if cap.is_finite() {
            let sd_scale = 4.0 * cap;
            (1e-3 * sd_scale).min(raw).max(1e-12).min(cap)
        } else {
            raw
        };
    }
    let mut hess = mat_zeros(d, d);
    for i in 0..d {
        let hi = h_step[i];
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        xp[i] += hi;
        xm[i] -= hi;
        let fp = f(&xp)?;
        let fm = f(&xm)?;
        hess[i][i] = (fp - 2.0 * f0 + fm) / (hi * hi);
        for j in (i + 1)..d {
            let hj = h_step[j];
            let mut xpp = x.to_vec();
            let mut xpm = x.to_vec();
            let mut xmp = x.to_vec();
            let mut xmm = x.to_vec();
            xpp[i] += hi;
            xpp[j] += hj;
            xpm[i] += hi;
            xpm[j] -= hj;
            xmp[i] -= hi;
            xmp[j] += hj;
            xmm[i] -= hi;
            xmm[j] -= hj;
            let val = match (f(&xpp), f(&xpm), f(&xmp), f(&xmm)) {
                (Some(a), Some(b), Some(c), Some(d_v)) => (a - b - c + d_v) / (4.0 * hi * hj),
                _ => 0.0,
            };
            hess[i][j] = val;
            hess[j][i] = val;
        }
    }
    Some(hess)
}

fn numeric_grad<F>(f: &mut F, x: &[f64], f0: f64, step_caps: &[f64]) -> Option<Vec<f64>>
where
    F: FnMut(&[f64]) -> Option<f64>,
{
    let d = x.len();
    let mut g = vec![0.0; d];
    for j in 0..d {
        let raw = 1e-6 * (1.0 + x[j].abs());
        let cap = step_caps.get(j).copied().unwrap_or(f64::INFINITY);
        let h = if cap.is_finite() {
            (1e-5 * (4.0 * cap)).min(raw).max(1e-12).min(cap)
        } else {
            raw
        };
        let mut xp = x.to_vec();
        let mut xm = x.to_vec();
        xp[j] += h;
        xm[j] -= h;
        match (f(&xp), f(&xm)) {
            (Some(fp), Some(fm)) => g[j] = (fp - fm) / (2.0 * h),
            (Some(fp), None) => g[j] = (fp - f0) / h,
            (None, Some(fm)) => g[j] = (f0 - fm) / h,
            (None, None) => return None,
        }
    }
    Some(g)
}

/// Invert negative Hessian with diagonal scaling + modified-NR positive-definite damping.
fn damped_nr_step(neg_hess: &[Vec<f64>], grad: &[f64]) -> (Vec<f64>, bool) {
    let d = grad.len();
    let diag_scale: Vec<f64> = (0..d)
        .map(|i| 1.0 / neg_hess[i][i].abs().max(1e-12).sqrt())
        .collect();
    let mut scaled_h = mat_zeros(d, d);
    let mut scaled_g = vec![0.0; d];
    for i in 0..d {
        scaled_g[i] = diag_scale[i] * grad[i];
        for j in 0..d {
            scaled_h[i][j] = diag_scale[i] * neg_hess[i][j] * diag_scale[j];
        }
    }
    let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(&scaled_h);
    let min_ev = evals.iter().copied().fold(f64::INFINITY, f64::min);
    let not_concave = min_ev <= 1e-8;
    let max_ev = evals.iter().copied().fold(1e-6_f64, f64::max);
    let mut u = vec![0.0; d];
    for k in 0..d {
        let mut ev = evals[k];
        if ev <= 1e-10 * max_ev {
            ev = if ev < 0.0 {
                ev.abs().max(1e-4 * max_ev)
            } else {
                1e-4 * max_ev
            };
        }
        let mut vt_g = 0.0;
        for (i, &gi) in scaled_g.iter().enumerate() {
            vt_g += evecs[i][k] * gi;
        }
        let coeff = vt_g / ev;
        for (i, ui) in u.iter_mut().enumerate() {
            *ui += evecs[i][k] * coeff;
        }
    }
    let step: Vec<f64> = (0..d).map(|i| diag_scale[i] * u[i]).collect();
    (step, not_concave)
}

pub fn format_ll_stata(ll: f64) -> String {
    if !ll.is_finite() {
        ".".to_string()
    } else {
        let abs = ll.abs();
        let prec = if abs >= 1e7 {
            0
        } else if abs >= 1e6 {
            1
        } else if abs >= 1e5 {
            2
        } else if abs >= 1e4 {
            3
        } else if abs >= 1e3 {
            4
        } else {
            5
        };
        let s = format!("{ll:.prec$}");
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    }
}

/// Evaluate DSGE log-likelihood at parameter vector `theta`, taking absolute value of shock SDs
/// only outside the domain (returning `None` for non-positive shock SDs, instability, or failed steady state).
#[allow(clippy::too_many_arguments)]
pub fn eval_dsge_ll(
    model: &DsgeModel,
    theta: &[f64],
    y_data: &[Vec<Option<f64>>],
    means: &[f64],
    steady_init: Option<&[f64]>,
    warm_ss: &mut Option<Vec<f64>>,
    steady_tol: f64,
    lintol: f64,
) -> Option<(f64, SolvedDsge)> {
    for &sd in &theta[model.n_param()..] {
        if !sd.is_finite() || sd <= 1e-12 {
            return None;
        }
    }
    let sol = solve_dsge(
        model,
        theta,
        steady_init,
        warm_ss.as_deref(),
        steady_tol,
        lintol,
    )
    .ok()?;
    if !sol.stable {
        return None;
    }
    if model.kind == DsgeKind::Nonlinear {
        *warm_ss = Some(sol.steady.clone());
    }
    let kf = kalman_filter(model, &sol, y_data, means, None, false).ok()?;
    if !kf.ll.is_finite() {
        return None;
    }
    Some((kf.ll, sol))
}

#[allow(clippy::too_many_arguments)]
pub fn estimate_dsge(
    model: DsgeModel,
    init_theta: Vec<f64>,
    cns: ConstraintSystem,
    y_data: Vec<Vec<Option<f64>>>,
    t_vals: Vec<f64>,
    sample_mask: Vec<bool>,
    t_var: String,
    t_min: f64,
    t_max: f64,
    t_mins: String,
    t_maxs: String,
    tsfmt: String,
    cmdline: String,
    cfg: &DsgeConfig,
) -> Result<DsgeEstimation, String> {
    let p = model.n_total_param();
    let nobs = model.observed.len();
    if !cfg.solve_only && model.shocks.len() != nobs {
        let msg = if model.kind == DsgeKind::Nonlinear {
            crate::errors::rc_err(
                498,
                format!(
                    "number of exogenous states ({}) must equal number of observed controls ({})",
                    model.shocks.len(),
                    nobs
                ),
            )
        } else {
            crate::errors::rc_err(
                498,
                format!(
                    "number of shocks ({}) must equal number of observed control variables ({})",
                    model.shocks.len(),
                    nobs
                ),
            )
        };
        return Err(msg);
    }
    let mut means = vec![0.0; nobs];
    if !cfg.nodemean && !y_data.is_empty() {
        for j in 0..nobs {
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for row in &y_data {
                if let Some(v) = row[j] {
                    if v.is_finite() {
                        sum += v;
                        cnt += 1;
                    }
                }
            }
            if cnt > 0 {
                means[j] = sum / (cnt as f64);
            }
        }
    }

    let theta_start = cns.project_to_theta(&cns.project_to_psi(&init_theta));
    let mut warm_ss: Option<Vec<f64>> = None;

    if cfg.solve_only && !cfg.quiet {
        if model.kind == DsgeKind::Nonlinear {
            println!("Solving at initial parameter vector ...");
        }
    } else if !cfg.quiet && model.kind == DsgeKind::Nonlinear {
        println!("Solving at initial parameter vector ...");
    }

    let sol0 = solve_dsge(
        &model,
        &theta_start,
        cfg.steady_init.as_deref(),
        warm_ss.as_deref(),
        cfg.steady_tol,
        cfg.lintol,
    )?;
    if model.kind == DsgeKind::Nonlinear {
        warm_ss = Some(sol0.steady.clone());
    }

    if !sol0.stable {
        if cfg.solve_only || cfg.post_on_err {
            return Ok(DsgeEstimation {
                model,
                theta: theta_start,
                vcov: mat_zeros(p, p),
                vcov_modelbased: mat_zeros(p, p),
                gradient: vec![0.0; p],
                cns,
                sol: sol0,
                ll: f64::NAN,
                ilog: Vec::new(),
                converged: false,
                ic: 0,
                rc: 498,
                rank: 0,
                idencheck: if cfg.noidencheck {
                    "skipped".to_string()
                } else {
                    "failed".to_string()
                },
                vce: if cfg.robust { "robust" } else { "oim" }.to_string(),
                means,
                y_data,
                t_vals,
                sample_mask,
                t_var,
                t_min,
                t_max,
                t_mins,
                t_maxs,
                tsfmt,
                cmdline,
                solve_only: cfg.solve_only,
                nodemean: cfg.nodemean,
                steady_tol: cfg.steady_tol,
                lintol: cfg.lintol,
                steady_init: cfg.steady_init.clone(),
                technique: cfg.technique.clone(),
            });
        }
        let reason = sol0
            .stability_msg
            .as_deref()
            .unwrap_or("Model is not saddle-path stable.");
        return Err(crate::errors::rc_err(
            498,
            format!("model is not saddle-path stable at current parameter values\n    {reason}"),
        ));
    }

    let idencheck = if cfg.noidencheck {
        "skipped".to_string()
    } else {
        if !cfg.quiet && model.kind == DsgeKind::Nonlinear {
            println!("Checking identification ...");
        }
        match check_identification(
            &model,
            &theta_start,
            &cns,
            cfg.steady_init.as_deref(),
            cfg.steady_tol,
            cfg.lintol,
            cfg.idtol,
        ) {
            Ok(()) => "passed".to_string(),
            Err(bad) => {
                if !cfg.post_on_err {
                    let list = bad
                        .iter()
                        .map(|nm| format!("{{{nm}}}"))
                        .collect::<Vec<_>>()
                        .join(" ");
                    return Err(crate::errors::rc_err(
                        498,
                        format!(
                            "identification failure at starting values\n    Constrain some parameters or specify option noidencheck.  Likely source of\n    identification failure: {list}"
                        ),
                    ));
                }
                "failed".to_string()
            }
        }
    };

    if cfg.solve_only {
        let ll0 = if !y_data.is_empty() {
            kalman_filter(&model, &sol0, &y_data, &means, None, false)
                .map(|k| k.ll)
                .unwrap_or(f64::NAN)
        } else {
            f64::NAN
        };
        return Ok(DsgeEstimation {
            model,
            theta: theta_start,
            vcov: mat_zeros(p, p),
            vcov_modelbased: mat_zeros(p, p),
            gradient: vec![0.0; p],
            cns,
            sol: sol0,
            ll: ll0,
            ilog: Vec::new(),
            converged: true,
            ic: 0,
            rc: 0,
            rank: 0,
            idencheck,
            vce: if cfg.robust { "robust" } else { "oim" }.to_string(),
            means,
            y_data,
            t_vals,
            sample_mask,
            t_var,
            t_min,
            t_max,
            t_mins,
            t_maxs,
            tsfmt,
            cmdline,
            solve_only: true,
            nodemean: cfg.nodemean,
            steady_tol: cfg.steady_tol,
            lintol: cfg.lintol,
            steady_init: cfg.steady_init.clone(),
            technique: cfg.technique.clone(),
        });
    }

    // Optimize in reduced unconstrained coordinates `psi` (with log-free shock SDs handled cleanly via bounds)
    let d_free = cns.d_free();
    let mut psi = cns.project_to_psi(&theta_start);
    let mut ll = kalman_filter(&model, &sol0, &y_data, &means, None, false)?.ll;
    let mut ilog = vec![ll];
    let mut converged = d_free == 0;
    let mut ic = 0usize;

    // Objective closure: `obj(psi) -> Option<ll>`
    let steady_init_ref = cfg.steady_init.as_deref();
    let mut obj = |pv: &[f64]| -> Option<f64> {
        let th = cns.project_to_theta(pv);
        eval_dsge_ll(
            &model,
            &th,
            &y_data,
            &means,
            steady_init_ref,
            &mut warm_ss,
            cfg.steady_tol,
            cfg.lintol,
        )
        .map(|(v, _)| v)
    };

    let show_log = !cfg.nolog && !cfg.quiet;
    let np = model.n_param();
    if d_free > 0 {
        let mut h_inv = mat_eye(d_free);
        let init_caps = safe_psi_step_caps(&cns, &psi, np);
        let mut grad = numeric_grad(&mut obj, &psi, ll, &init_caps)
            .ok_or_else(|| crate::errors::rc_err(498, "could not compute initial gradient"))?;
        let mut in_bfgs = cfg.bfgs_iters > 0;
        if show_log && in_bfgs {
            println!("(setting technique to bfgs)");
        }
        if show_log {
            println!("Iteration 0:  Log likelihood = {}", format_ll_stata(ll));
        }
        let mut prev_grad = grad.clone();
        let mut prev_psi = psi.clone();

        for iter in 1..=cfg.max_iter {
            ic = iter;
            if in_bfgs && iter > cfg.bfgs_iters {
                in_bfgs = false;
                if show_log {
                    println!("(switching technique to nr)");
                }
            }

            let mut backed_up = false;
            let mut not_concave = false;
            let step: Vec<f64> = if in_bfgs {
                let mut dir = vec![0.0; d_free];
                for i in 0..d_free {
                    for j in 0..d_free {
                        dir[i] += h_inv[i][j] * grad[j];
                    }
                }
                let dg: f64 = dir.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
                if dg <= 0.0 || !dg.is_finite() {
                    h_inv = mat_eye(d_free);
                    grad.clone()
                } else {
                    dir
                }
            } else {
                let caps = safe_psi_step_caps(&cns, &psi, np);
                let h_mat = numeric_hessian(&mut obj, &psi, ll, &caps);
                match h_mat {
                    Some(hm) => {
                        let neg_h: Vec<Vec<f64>> = hm
                            .iter()
                            .map(|r| r.iter().map(|&v| -v).collect())
                            .collect();
                        let (s, nc) = damped_nr_step(&neg_h, &grad);
                        not_concave = nc;
                        s
                    }
                    None => {
                        not_concave = true;
                        grad.clone()
                    }
                }
            };

            let g_dot_s: f64 = grad.iter().zip(step.iter()).map(|(a, b)| a * b).sum();
            let mut alpha = 1.0_f64;
            let mut best_psi = psi.clone();
            let mut best_ll = ll;
            let mut improved = false;
            for ls in 0..32 {
                let mut cand = vec![0.0; d_free];
                for i in 0..d_free {
                    cand[i] = psi[i] + alpha * step[i];
                }
                if let Some(cll) = obj(&cand) {
                    if cll > best_ll {
                        best_ll = cll;
                        best_psi = cand;
                        improved = true;
                        if cll >= ll + 1e-4 * alpha * g_dot_s.max(0.0) || ls >= 2 {
                            break;
                        }
                    }
                }
                alpha *= 0.5;
                backed_up = true;
            }
            if !improved {
                // Try steepest ascent fallback
                let gnorm = vec_inf_norm(&grad).max(1.0);
                let mut sa = 0.05 / gnorm;
                for _ in 0..20 {
                    let cand: Vec<f64> =
                        (0..d_free).map(|i| psi[i] + sa * grad[i]).collect();
                    if let Some(cll) = obj(&cand) {
                        if cll > best_ll {
                            best_ll = cll;
                            best_psi = cand;
                            improved = true;
                            break;
                        }
                    }
                    sa *= 0.5;
                }
            }

            let d_ll = (best_ll - ll).abs();
            let rel_ll = d_ll / (1.0 + ll.abs());
            let max_dp = psi
                .iter()
                .zip(best_psi.iter())
                .map(|(a, b)| (b - a).abs() / (1.0 + a.abs()))
                .fold(0.0_f64, f64::max);

            prev_psi.copy_from_slice(&psi);
            prev_grad.copy_from_slice(&grad);
            psi = best_psi;
            ll = best_ll;
            if ilog.len() < 20 {
                ilog.push(ll);
            }

            if show_log {
                let tag = if not_concave {
                    "  (not concave)"
                } else if backed_up && improved {
                    "  (backed up)"
                } else {
                    ""
                };
                println!(
                    "Iteration {iter}:  Log likelihood = {}{tag}",
                    format_ll_stata(ll)
                );
            }

            let new_caps = safe_psi_step_caps(&cns, &psi, np);
            let Some(new_grad) = numeric_grad(&mut obj, &psi, ll, &new_caps) else {
                break;
            };
            grad = new_grad;

            if in_bfgs {
                // BFGS inverse-Hessian update for maximization (y = prev_grad - grad, s = psi - prev_psi)
                let s_vec: Vec<f64> = (0..d_free).map(|i| psi[i] - prev_psi[i]).collect();
                let y_vec: Vec<f64> = (0..d_free).map(|i| prev_grad[i] - grad[i]).collect();
                let sy: f64 = s_vec.iter().zip(y_vec.iter()).map(|(a, b)| a * b).sum();
                if sy > 1e-12 {
                    let rho = 1.0 / sy;
                    let mut h_next = mat_zeros(d_free, d_free);
                    let mut hy = vec![0.0; d_free];
                    for i in 0..d_free {
                        for j in 0..d_free {
                            hy[i] += h_inv[i][j] * y_vec[j];
                        }
                    }
                    let yhy: f64 = y_vec.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
                    for i in 0..d_free {
                        for j in 0..d_free {
                            h_next[i][j] = h_inv[i][j]
                                + (sy + yhy) * rho * rho * s_vec[i] * s_vec[j]
                                - rho * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                        }
                    }
                    h_inv = h_next;
                } else {
                    h_inv = mat_eye(d_free);
                }
            }

            let gnorm = vec_inf_norm(&grad);
            if (!improved && gnorm < 1e-4 && !not_concave)
                || (gnorm < cfg.nrtol && !not_concave)
                || (max_dp <= cfg.tol && rel_ll <= cfg.ltol && gnorm < 1e-2)
                || (d_ll < 1e-10 && !in_bfgs && !not_concave)
            {
                converged = true;
                break;
            }
        }
    }

    // Ensure shock SDs are stored positively (by symmetry of variance in Kalman filter)
    let mut theta_hat = cns.project_to_theta(&psi);
    for sd in theta_hat.iter_mut().skip(model.n_param()) {
        if *sd < 0.0 {
            *sd = sd.abs();
        }
    }
    let sol_hat = solve_dsge(
        &model,
        &theta_hat,
        cfg.steady_init.as_deref(),
        warm_ss.as_deref(),
        cfg.steady_tol,
        cfg.lintol,
    )?;

    // Compute gradient & OIM VCE in reduced coordinates
    let mut grad_psi = vec![0.0; d_free];
    let mut vcov_model = mat_zeros(p, p);
    let mut vcov = mat_zeros(p, p);
    let mut rank = 0usize;
    if d_free > 0 {
        let mut obj_final = |pv: &[f64]| -> Option<f64> {
            let th = cns.project_to_theta(pv);
            eval_dsge_ll(
                &model,
                &th,
                &y_data,
                &means,
                cfg.steady_init.as_deref(),
                &mut warm_ss,
                cfg.steady_tol,
                cfg.lintol,
            )
            .map(|(v, _)| v)
        };
        let final_caps = safe_psi_step_caps(&cns, &psi, np);
        if let Some(g) = numeric_grad(&mut obj_final, &psi, ll, &final_caps) {
            grad_psi = g;
        }
        if let Some(hm) = numeric_hessian(&mut obj_final, &psi, ll, &final_caps) {
            let neg_h: Vec<Vec<f64>> = hm
                .iter()
                .map(|r| r.iter().map(|&v| -v).collect())
                .collect();
            let (evals, evecs) = crate::regression::jacobi_eigen_symmetric(&neg_h);
            let max_ev = evals.iter().copied().fold(0.0_f64, f64::max).max(1.0);
            let mut v_psi = mat_zeros(d_free, d_free);
            for k in 0..d_free {
                if evals[k] > 1e-10 * max_ev {
                    rank += 1;
                    let inv_ev = 1.0 / evals[k];
                    for i in 0..d_free {
                        for j in 0..d_free {
                            v_psi[i][j] += evecs[i][k] * inv_ev * evecs[j][k];
                        }
                    }
                }
            }
            let t_mat = &cns.null_basis;
            vcov_model = mat_mul(&mat_mul(t_mat, &v_psi), &mat_t(t_mat));
            if cfg.robust {
                // OPG sandwich using per-observation scores in psi coordinates
                let n_t = y_data.len();
                let mut scores = mat_zeros(n_t, d_free);
                for j in 0..d_free {
                    let raw = 1e-6 * (1.0 + psi[j].abs());
                    let cap = final_caps[j];
                    let h = if cap.is_finite() {
                        (1e-5 * (4.0 * cap)).min(raw).max(1e-12).min(cap)
                    } else {
                        raw
                    };
                    let mut pp = psi.clone();
                    let mut pm = psi.clone();
                    pp[j] += h;
                    pm[j] -= h;
                    let thp = cns.project_to_theta(&pp);
                    let thm = cns.project_to_theta(&pm);
                    if let (Ok(sp), Ok(sm)) = (
                        solve_dsge(&model, &thp, cfg.steady_init.as_deref(), warm_ss.as_deref(), cfg.steady_tol, cfg.lintol),
                        solve_dsge(&model, &thm, cfg.steady_init.as_deref(), warm_ss.as_deref(), cfg.steady_tol, cfg.lintol),
                    ) {
                        if let (Ok(kp), Ok(km)) = (
                            kalman_filter(&model, &sp, &y_data, &means, None, true),
                            kalman_filter(&model, &sm, &y_data, &means, None, true),
                        ) {
                            for t in 0..n_t {
                                scores[t][j] = (kp.ll_t[t] - km.ll_t[t]) / (2.0 * h);
                            }
                        }
                    }
                }
                let n_obs = y_data.iter().filter(|r| r.iter().any(|o| o.is_some())).count();
                let mult = if n_obs > 1 {
                    n_obs as f64 / (n_obs - 1) as f64
                } else {
                    1.0
                };
                let mut meat = mat_zeros(d_free, d_free);
                for row in &scores {
                    for i in 0..d_free {
                        for j in 0..d_free {
                            meat[i][j] += mult * row[i] * row[j];
                        }
                    }
                }
                let v_rob_psi = mat_mul(&mat_mul(&v_psi, &meat), &v_psi);
                vcov = mat_mul(&mat_mul(t_mat, &v_rob_psi), &mat_t(t_mat));
            } else {
                vcov = vcov_model.clone();
            }
        }
    }

    // Symmetrize VCE matrices
    for m in [&mut vcov_model, &mut vcov] {
        for i in 0..p {
            for j in (i + 1)..p {
                let sym = 0.5 * (m[i][j] + m[j][i]);
                m[i][j] = sym;
                m[j][i] = sym;
            }
        }
    }

    let mut full_grad = vec![0.0; p];
    for i in 0..p {
        for (j, &gj) in grad_psi.iter().enumerate() {
            full_grad[i] += cns.null_basis[i][j] * gj;
        }
    }

    Ok(DsgeEstimation {
        model,
        theta: theta_hat,
        vcov,
        vcov_modelbased: vcov_model,
        gradient: full_grad,
        cns,
        sol: sol_hat,
        ll,
        ilog,
        converged,
        ic,
        rc: if converged { 0 } else { 430 },
        rank,
        idencheck,
        vce: if cfg.robust { "robust" } else { "oim" }.to_string(),
        means,
        y_data,
        t_vals,
        sample_mask,
        t_var,
        t_min,
        t_max,
        t_mins,
        t_maxs,
        tsfmt,
        cmdline,
        solve_only: false,
        nodemean: cfg.nodemean,
        steady_tol: cfg.steady_tol,
        lintol: cfg.lintol,
        steady_init: cfg.steady_init.clone(),
        technique: cfg.technique.clone(),
    })
}

/// Delta-method covariance of a vector-valued function `f(theta)` (`m`-vector).
pub fn delta_method_vcov<F>(est: &DsgeEstimation, mut f: F) -> Result<(Vec<f64>, Vec<Vec<f64>>), String>
where
    F: FnMut(&[f64], &SolvedDsge) -> Vec<f64>,
{
    let val0 = f(&est.theta, &est.sol);
    let m = val0.len();
    let p = est.theta.len();
    if est.solve_only || est.vcov.is_empty() {
        return Ok((val0, mat_zeros(m, m)));
    }
    let mut jac = mat_zeros(m, p);
    for j in 0..p {
        if est.cns.is_fixed[j] || est.vcov[j][j] <= 0.0 {
            continue;
        }
        let h = if j >= est.model.n_param() {
            (1e-6 * est.theta[j].abs())
                .max(1e-12)
                .min(0.25 * est.theta[j].abs())
        } else {
            1e-6 * (1.0 + est.theta[j].abs())
        };
        let mut tp = est.theta.clone();
        let mut tm = est.theta.clone();
        tp[j] += h;
        tm[j] -= h;
        let warm = Some(est.sol.steady.as_slice());
        let sp = solve_dsge(
            &est.model,
            &tp,
            est.steady_init.as_deref(),
            warm,
            est.steady_tol,
            est.lintol,
        );
        let sm = solve_dsge(
            &est.model,
            &tm,
            est.steady_init.as_deref(),
            warm,
            est.steady_tol,
            est.lintol,
        );
        match (sp, sm) {
            (Ok(sp), Ok(sm)) if sp.stable && sm.stable => {
                let vp = f(&tp, &sp);
                let vm = f(&tm, &sm);
                for i in 0..m {
                    jac[i][j] = (vp[i] - vm[i]) / (2.0 * h);
                }
            }
            (Ok(sp), _) if sp.stable => {
                let vp = f(&tp, &sp);
                for i in 0..m {
                    jac[i][j] = (vp[i] - val0[i]) / h;
                }
            }
            (_, Ok(sm)) if sm.stable => {
                let vm = f(&tm, &sm);
                for i in 0..m {
                    jac[i][j] = (val0[i] - vm[i]) / h;
                }
            }
            _ => {}
        }
    }
    let v_out = mat_mul(&mat_mul(&jac, &est.vcov), &mat_t(&jac));
    Ok((val0, v_out))
}

/// Build standard Stata `r(table)` (9 x k) from `(b, V, level)`.
pub fn build_r_table(b: &[f64], v: &[Vec<f64>], level: f64, is_sd_mask: &[bool]) -> Vec<f64> {
    let k = b.len();
    let alpha = (1.0 - level / 100.0) / 2.0;
    let z_crit = -normal_inv_cdf(alpha);
    let mut data = vec![f64::NAN; 9 * k];
    for j in 0..k {
        let bj = b[j];
        let vj = v.get(j).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
        let se = if vj > 1e-24 { vj.sqrt() } else { f64::NAN };
        data[j] = bj;
        data[k + j] = se;
        if se.is_finite() && se > 0.0 && !is_sd_mask.get(j).copied().unwrap_or(false) {
            let z = bj / se;
            let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
            data[2 * k + j] = z;
            data[3 * k + j] = pv;
        }
        if se.is_finite() {
            data[4 * k + j] = bj - z_crit * se;
            data[5 * k + j] = bj + z_crit * se;
        }
        data[6 * k + j] = f64::INFINITY;
        data[7 * k + j] = z_crit;
        data[8 * k + j] = 0.0;
    }
    data
}

/// Stored DSGE context for `bayesirf create` after `bayes: dsge` / `bayes: dsgenl`.
#[derive(Debug, Clone)]
pub struct DsgeBayesState {
    pub model: DsgeModel,
    pub steady_tol: f64,
    pub lintol: f64,
    pub var_names: Vec<String>,
    pub shock_names: Vec<String>,
}

// ---------------------------------------------------------------------------
// Unit Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_klein_residual(model: &DsgeModel, theta: &[f64], sol: &SolvedDsge, tol: f64) {
        let nx = model.n_state();
        let ny = model.n_control();
        let (f1, f2, f3, f4, _) =
            linearize_model(model, &theta[..model.n_param()], &sol.steady, 1e-12).unwrap();
        let gh = mat_mul(&sol.g, &sol.h);
        let mut max_res = 0.0_f64;
        for i in 0..(nx + ny) {
            for j in 0..nx {
                let mut val = f3[i][j];
                for k in 0..nx {
                    val += f1[i][k] * sol.h[k][j];
                }
                for k in 0..ny {
                    val += f2[i][k] * gh[k][j] + f4[i][k] * sol.g[k][j];
                }
                max_res = max_res.max(val.abs());
            }
        }
        assert!(
            max_res < tol,
            "Klein residual too large: {max_res} (tol {tol})"
        );
    }

    #[test]
    fn linear_nk_klein_exact() {
        let eqs = vec![
            "p = {beta}*F.p + {kappa}*x".to_string(),
            "x = F.x - (r - F.p - g), unobserved".to_string(),
            "r = (1/{beta})*p + u".to_string(),
            "F.u = {rhou}*u, state".to_string(),
            "F.g = {rhog}*g, state".to_string(),
        ];
        let model = parse_linear_dsge(&eqs).unwrap();
        let theta = vec![0.5112878, 0.1696301, 0.6989185, 0.9556407, 2.31759, 0.614735];
        let sol = solve_dsge(&model, &theta, None, None, 1e-17, 1e-12).unwrap();
        assert!(sol.stable, "expected stable NK model");
        assert_klein_residual(&model, &theta, &sol, 1e-10);
        // Check Intro 1 policy matrix values: p on u ~ -0.4170858, g ~ 0.8818832
        assert!((sol.g[0][0] - (-0.4170858)).abs() < 1e-5, "got {}", sol.g[0][0]);
        assert!((sol.g[0][1] - 0.8818832).abs() < 1e-5, "got {}", sol.g[0][1]);
        assert!((sol.h[0][0] - 0.6989185).abs() < 1e-6);
        assert!((sol.h[1][1] - 0.9556407).abs() < 1e-6);
    }

    #[test]
    fn rbc_9eq_linear_intro3b() {
        let eqs = vec![
            "c = F.c - (1-{beta}+{beta}*{delta})*F.r, unobserved".to_string(),
            "{eta}*h = w - c, unobserved".to_string(),
            "{phi1}*x = y - {phi2}*c - g, unobserved".to_string(),
            "y = (1-{alpha})*(z+h) + {alpha}*k".to_string(),
            "w = y - h, unobserved".to_string(),
            "r = y - k, unobserved".to_string(),
            "F.k = {delta}*x+ (1-{delta})*k, state noshock".to_string(),
            "F.z = {rhoz}*z, state".to_string(),
            "F.g = {rhog}*g, state".to_string(),
        ];
        let model = parse_linear_dsge(&eqs).unwrap();
        // Order: beta, delta, eta, phi1, phi2, alpha, rhoz, rhog, sd(e.z), sd(e.g)
        let theta = vec![0.96, 0.025, 1.0, 0.2, 0.6, 0.3, 0.8, 0.3, 1.0, 1.0];
        let sol = solve_dsge(&model, &theta, None, None, 1e-17, 1e-12).unwrap();
        assert!(sol.stable, "expected stable 9-eq RBC");
        assert_klein_residual(&model, &theta, &sol, 1e-10);
        assert!((sol.h[0][0] - 0.9256785).abs() < 1e-5, "got {}", sol.h[0][0]);
        assert!((sol.h[0][1] - 0.1078282).abs() < 1e-5, "got {}", sol.h[0][1]);
        assert!((sol.h[0][2] - (-0.1070547)).abs() < 1e-5, "got {}", sol.h[0][2]);
    }

    #[test]
    fn intro5_stability_and_ar2_complex() {
        let eqs = vec![
            "p    = (1/{gamma})*F.p + {kappa}*y".to_string(),
            "y    = F.y - (r - F.p - z), unobserved".to_string(),
            "r    = {gamma}*p + u".to_string(),
            "F.u = {rho_u}*u, state".to_string(),
            "F.z = {rho_z1}*z + {rho_z2}*Lz, state".to_string(),
            "F.Lz = z, state noshock".to_string(),
        ];
        let model = parse_linear_dsge(&eqs).unwrap();
        // Default initials: gamma=.21, kappa=.22, rho_u=.23, rho_z1=.24, rho_z2=.25 -> unstable (4 stable)
        let theta_bad = model.default_theta();
        let sol_bad = solve_dsge(&model, &theta_bad, None, None, 1e-17, 1e-12).unwrap();
        assert!(!sol_bad.stable);
        assert_eq!(sol_bad.k_stable, 4);

        // gamma=1.2 -> stable (3 stable)
        let mut theta_ok = theta_bad.clone();
        theta_ok[0] = 1.2;
        let sol_ok = solve_dsge(&model, &theta_ok, None, None, 1e-17, 1e-12).unwrap();
        assert!(sol_ok.stable);
        assert_eq!(sol_ok.k_stable, 3);
        assert_klein_residual(&model, &theta_ok, &sol_ok, 1e-10);
    }

    #[test]
    fn nonlinear_stochastic_growth_intro3f() {
        let eqs = vec![
            "1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})".to_string(),
            "r = {alpha}*z*k^({alpha}-1)".to_string(),
            "y = z*k^{alpha}".to_string(),
            "F.k = y - c + (1-{delta})*k".to_string(),
            "ln(F.z) = {rho}*ln(z)".to_string(),
        ];
        let model_ll = parse_nonlinear_dsge(
            &eqs,
            &["y".to_string()],
            &["c".to_string(), "r".to_string()],
            &["z".to_string()],
            &["k".to_string()],
            false,
        )
        .unwrap();
        let theta = vec![0.96, 0.025, 0.33, 0.9, 1.0];
        let sol_ll = solve_dsge(&model_ll, &theta, None, None, 1e-17, 1e-12).unwrap();
        assert!(sol_ll.stable);
        assert_klein_residual(&model_ll, &theta, &sol_ll, 1e-10);
        // Steady state: k=10.88, z=1, c=1.93, r=0.07, y=2.20
        assert!((sol_ll.steady[0] - 10.88).abs() < 0.02, "k*={}", sol_ll.steady[0]);
        assert!((sol_ll.steady[1] - 1.0).abs() < 1e-6);
        assert!((sol_ll.steady[4] - 2.20).abs() < 0.02, "y*={}", sol_ll.steady[4]);
        // Log-linear policy: c on k=.6077069, z=.3431366; F.k on k=.9340903, z=.1412781
        assert!((sol_ll.g[0][0] - 0.6077069).abs() < 1e-5, "g00={}", sol_ll.g[0][0]);
        assert!((sol_ll.g[0][1] - 0.3431366).abs() < 1e-5, "g01={}", sol_ll.g[0][1]);
        assert!((sol_ll.h[0][0] - 0.9340903).abs() < 1e-5, "h00={}", sol_ll.h[0][0]);
        assert!((sol_ll.h[0][1] - 0.1412781).abs() < 1e-5, "h01={}", sol_ll.h[0][1]);

        let model_lin = parse_nonlinear_dsge(
            &eqs,
            &["y".to_string()],
            &["c".to_string(), "r".to_string()],
            &["z".to_string()],
            &["k".to_string()],
            true,
        )
        .unwrap();
        let sol_lin = solve_dsge(&model_lin, &theta, None, None, 1e-17, 1e-12).unwrap();
        assert!(sol_lin.stable);
        assert_klein_residual(&model_lin, &theta, &sol_lin, 1e-10);
        assert!((sol_lin.g[0][0] - 0.1075764).abs() < 1e-5, "lin g00={}", sol_lin.g[0][0]);
        assert!((sol_lin.g[0][1] - 0.6610193).abs() < 1e-5, "lin g01={}", sol_lin.g[0][1]);
        assert!((sol_lin.h[0][1] - 1.537443).abs() < 1e-4, "lin h01={}", sol_lin.h[0][1]);
    }

    #[test]
    fn qz_2x2_real_split_preserves_orthogonality_and_handles_close_roots() {
        // Pencil with close real roots (0.5 and 0.5 + 1e-6) plus an unstable root (1.4)
        let a = vec![
            vec![1.0, 0.2, 0.0],
            vec![0.0, 1.0, 0.1],
            vec![0.0, 0.0, 1.0],
        ];
        let b = vec![
            vec![0.5, 0.3, 0.1],
            vec![1e-4, 0.5 + 1e-6, 0.2],
            vec![0.0, 0.0, 1.4],
        ];
        let qz = real_qz_ordered(&b, &a).unwrap();
        assert_eq!(qz.k_stable, 2);
        // Check Z is orthogonal: Z^T Z = I
        let ztz = mat_mul(&mat_t(&qz.z), &qz.z);
        for (i, row) in ztz.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((v - want).abs() < 1e-12, "Z^T Z[{i},{j}] = {v}");
            }
        }
        // Check singular values / Frobenius norm preserved: ||T||_F == ||B||_F, ||S||_F == ||A||_F
        let frob = |m: &[Vec<f64>]| -> f64 {
            m.iter().flat_map(|r| r.iter()).map(|x| x * x).sum::<f64>().sqrt()
        };
        assert!((frob(&qz.t) - frob(&b)).abs() < 1e-11);
        assert!((frob(&qz.s) - frob(&a)).abs() < 1e-11);
    }

    #[test]
    fn nonlinear_zero_and_negative_steady_state_with_compound_pow() {
        // Zero steady state pi* = 0 with pi^2 and ln(1 + pi)
        let eqs_zero = vec![
            "pi = {beta}*F.pi + {kappa}*ln(z) + 0.5*pi^2 + ln(1 + pi)".to_string(),
            "ln(F.z) = {rho}*ln(z)".to_string(),
        ];
        let model_zero = parse_nonlinear_dsge(
            &eqs_zero,
            &["pi".to_string()],
            &[],
            &["z".to_string()],
            &[],
            true,
        )
        .unwrap();
        // pi is NOT forced positive; z IS forced positive (appears directly inside ln(z))
        assert!(model_zero.pos_vars[0]); // z
        assert!(!model_zero.pos_vars[1]); // pi
        let theta = vec![0.96, 0.2, 0.7, 1.0];
        let sol_zero = solve_dsge(&model_zero, &theta, None, None, 1e-17, 1e-12).unwrap();
        assert!((sol_zero.steady[0] - 1.0).abs() < 1e-10, "z*={}", sol_zero.steady[0]);
        assert!(sol_zero.steady[1].abs() < 1e-10, "pi*={}", sol_zero.steady[1]);

        // Negative steady state pi* < 0 with pi^2 and ln(1 + pi)
        let eqs_neg = vec![
            "pi = {beta}*F.pi + {kappa}*z + 0.5*pi^2 + ln(1 + pi)".to_string(),
            "ln(F.z) = {rho}*ln(z)".to_string(),
        ];
        let model_neg = parse_nonlinear_dsge(
            &eqs_neg,
            &["pi".to_string()],
            &[],
            &["z".to_string()],
            &[],
            true,
        )
        .unwrap();
        assert!(model_neg.pos_vars[0]); // z
        assert!(!model_neg.pos_vars[1]); // pi
        let sol_neg = solve_dsge(&model_neg, &theta, None, None, 1e-17, 1e-12).unwrap();
        let pi_s = sol_neg.steady[1];
        assert!(pi_s < -0.1, "expected negative steady state, got pi*={pi_s}");
        let resid = -0.04 * pi_s + 0.2 + 0.5 * pi_s * pi_s + (1.0 + pi_s).ln();
        assert!(resid.abs() < 1e-10, "pi*={pi_s}, resid={resid}");

        // Also test eval_dual/eval_ss_dual on x^0 at x=0 produces 0 (not NaN)
        let e0 = Expr::Pow(
            Box::new(Expr::Var { slot: 0, lead: false }),
            Box::new(Expr::Const(0.0)),
        );
        let (v1, d1) = eval_dual(&e0, &[], &[0.0], &[0.0], Some((0, false)));
        let (v2, d2) = eval_ss_dual(&e0, &[], &[0.0], Some(0));
        assert_eq!((v1, d1), (1.0, 0.0));
        assert_eq!((v2, d2), (1.0, 0.0));
    }

    #[test]
    fn decimal_scaled_dsge_hessian_and_se_invariance() {
        // AR(1) series scaled by 1e-4 so shock SD ~ 3e-4 (far below 1e-2)
        let raw = [
            0.0, 1.0, -0.5, 0.8, 0.2, -1.1, 0.4, 0.9, -0.3, 0.6,
            -0.7, 0.1, 0.5, -0.2, 0.3, 0.7, -0.4, 0.2, -0.6, 0.1,
            0.8, -0.9, 0.3, -0.1, 0.4, -0.2, 0.6, -0.5, 0.2, 0.3,
        ];
        let eqs = vec!["y = z".to_string(), "F.z = {rho}*z, state".to_string()];
        let m1 = parse_linear_dsge(&eqs).unwrap();
        let m2 = parse_linear_dsge(&eqs).unwrap();
        let y1: Vec<Vec<Option<f64>>> = raw.iter().map(|&v| vec![Some(v)]).collect();
        let y2: Vec<Vec<Option<f64>>> = raw.iter().map(|&v| vec![Some(v * 1e-4)]).collect();
        let tv: Vec<f64> = (0..raw.len()).map(|i| i as f64).collect();
        let sm = vec![true; raw.len()];
        let cfg = DsgeConfig {
            nolog: true,
            quiet: true,
            ..DsgeConfig::default()
        };
        let e1 = estimate_dsge(
            m1,
            vec![0.2, 1.0],
            ConstraintSystem::unconstrained(&[0.2, 1.0]),
            y1,
            tv.clone(),
            sm.clone(),
            "t".into(),
            0.0,
            29.0,
            "0".into(),
            "29".into(),
            "%9.0g".into(),
            "dsge".into(),
            &cfg,
        )
        .unwrap();
        let e2 = estimate_dsge(
            m2,
            vec![0.2, 1e-4],
            ConstraintSystem::unconstrained(&[0.2, 1e-4]),
            y2,
            tv,
            sm,
            "t".into(),
            0.0,
            29.0,
            "0".into(),
            "29".into(),
            "%9.0g".into(),
            "dsge".into(),
            &cfg,
        )
        .unwrap();
        assert_eq!(e2.rank, 2);
        assert!((e1.theta[0] - e2.theta[0]).abs() < 1e-4);
        assert!((e1.theta[1] * 1e-4 - e2.theta[1]).abs() < 1e-7);
        let se1_rho = e1.vcov[0][0].sqrt();
        let se2_rho = e2.vcov[0][0].sqrt();
        let se1_sd = e1.vcov[1][1].sqrt();
        let se2_sd = e2.vcov[1][1].sqrt();
        assert!((se1_rho - se2_rho).abs() < 1e-3, "{se1_rho} vs {se2_rho}");
        assert!((se1_sd * 1e-4 - se2_sd).abs() < 1e-6, "{se1_sd} vs {se2_sd}");
    }

    #[test]
    fn linearity_check_rejects_abs_and_bad_lhs_rhs() {
        // Reject abs(z)
        let m_abs = parse_linear_dsge(&[
            "y = abs(z)".to_string(),
            "F.z = {rho}*z, state".to_string(),
        ])
        .unwrap();
        let err = solve_dsge(&m_abs, &[0.5, 1.0], None, None, 1e-17, 1e-12).unwrap_err();
        assert!(err.contains("not linear"), "unexpected err: {err}");

        // Reject multi-variable LHS {a}*y*p = z
        let err_lhs = parse_linear_dsge(&[
            "{a}*y*p = z".to_string(),
            "p = z".to_string(),
            "F.z = {rho}*z, state".to_string(),
        ])
        .unwrap_err();
        assert!(err_lhs.contains("LHS"), "unexpected err: {err_lhs}");

        // Reject F.<state> on RHS
        let err_rhs = parse_linear_dsge(&[
            "y = F.z".to_string(),
            "F.z = {rho}*z, state".to_string(),
        ])
        .unwrap_err();
        assert!(err_rhs.contains("right-hand side"), "unexpected err: {err_rhs}");
    }

    #[test]
    fn constraint_system_multi_param_and_inconsistent_error() {
        // alpha + beta = 1, alpha - beta = 0 => alpha = 0.5, beta = 0.5
        let rows = vec![
            (vec![1.0, 1.0, 0.0], 1.0, "a+b=1".to_string()),
            (vec![1.0, -1.0, 0.0], 0.0, "a-b=0".to_string()),
        ];
        let cns = ConstraintSystem::from_equations(&[0.2, 0.3, 1.0], &rows).unwrap();
        assert!((cns.theta0[0] - 0.5).abs() < 1e-12);
        assert!((cns.theta0[1] - 0.5).abs() < 1e-12);
        assert_eq!(cns.d_free(), 1);

        // Inconsistent: alpha = 0.3 and alpha = 0.5
        let bad = vec![
            (vec![1.0, 0.0], 0.3, "a=0.3".to_string()),
            (vec![1.0, 0.0], 0.5, "a=0.5".to_string()),
        ];
        let err = ConstraintSystem::from_equations(&[0.2, 1.0], &bad).unwrap_err();
        assert!(err.contains("inconsistent"), "unexpected err: {err}");
    }

    #[test]
    fn check_identification_mixed_scale_multi_observable_and_tiny_step_caps() {
        // Mixed-scale 2-observable identified model (variance ratio 4e8)
        let eqs_id = vec![
            "y1 = z1".to_string(),
            "y2 = z2".to_string(),
            "F.z1 = {rho1}*z1, state".to_string(),
            "F.z2 = {rho2}*z2, state".to_string(),
        ];
        let m_id = parse_linear_dsge(&eqs_id).unwrap();
        let th_id = [0.5, 0.7, 1e-4, 2.0];
        let cns_id = ConstraintSystem::unconstrained(&th_id);
        check_identification(&m_id, &th_id, &cns_id, None, 1e-17, 1e-12, 1e-6).unwrap();

        // Mixed-scale 2-observable unidentified model: {a} and {b} only enter via {a}*{b}
        let eqs_bad = vec![
            "y1 = {a}*{b}*z1".to_string(),
            "y2 = z2".to_string(),
            "F.z1 = {rho1}*z1, state".to_string(),
            "F.z2 = {rho2}*z2, state".to_string(),
        ];
        let m_bad = parse_linear_dsge(&eqs_bad).unwrap();
        let th_bad = [0.4, 0.6, 0.5, 0.7, 1e-4, 2.0];
        let cns_bad = ConstraintSystem::unconstrained(&th_bad);
        let bad = check_identification(&m_bad, &th_bad, &cns_bad, None, 1e-17, 1e-12, 1e-6)
            .unwrap_err();
        assert!(bad.iter().any(|n| n.contains("a")), "expected a in {bad:?}");
        assert!(bad.iter().any(|n| n.contains("b")), "expected b in {bad:?}");

        // Tiny shock-SD step cap (cap = 2.5e-12 < 1e-11) must remain a hard upper bound
        let x = [1e-11_f64];
        let caps = [2.5e-12_f64];
        let mut obj = |v: &[f64]| -> Option<f64> {
            if v[0] <= 1e-12 {
                None
            } else {
                Some(-(v[0] * v[0]) * 1e20)
            }
        };
        let f0 = obj(&x).unwrap();
        let g = numeric_grad(&mut obj, &x, f0, &caps).unwrap();
        let h = numeric_hessian(&mut obj, &x, f0, &caps).unwrap();
        let want_g = -2.0 * x[0] * 1e20;
        let want_h = -2.0 * 1e20;
        assert!((g[0] - want_g).abs() < 1e-3 * want_g.abs(), "g={} vs {want_g}", g[0]);
        assert!((h[0][0] - want_h).abs() < 1e-2 * want_h.abs(), "h={} vs {want_h}", h[0][0]);
    }
}
