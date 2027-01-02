//! Mata evaluator: frames, classes, assignment targets, subscripting, calls.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use super::ops::{self, Idx};
use super::parser::{parse_program, BinOp, ClassDef, Expr, FuncDef, Stmt, Sub, TopItem, TypeSpec};
use super::value::{Mat, Object, SMat, Value, MISSING};
use crate::errors::rc_err;
use crate::matrix::StataMatrix;
use crate::output::{print, println};

/// Bridge from the Mata engine to the surrounding Stata interpreter.
pub trait Host {
    fn quiet(&self) -> bool;
    fn write_output(&mut self, text: &str) {
        if !self.quiet() {
            print!("{text}");
        }
    }
    fn matrix(&self, name: &str) -> Option<StataMatrix>;
    fn set_matrix(&mut self, name: &str, m: StataMatrix);
    fn remove_matrix(&mut self, _name: &str) {}
    fn clear_results(&mut self, _class: char) {}
    fn c_value(&self, name: &str) -> Result<Value, String> {
        Err(rc_err(3499, format!("c({name}): not supported")))
    }
    fn frame_exists(&self, name: &str) -> bool {
        name == "default"
    }
    fn frame_current(&self) -> String {
        "default".to_string()
    }
    fn frame_change(&mut self, _name: &str) -> Result<(), String> {
        Err(rc_err(111, "frame change not supported"))
    }
    fn frame_create(&mut self, _name: &str) -> Result<(), String> {
        Err(rc_err(111, "frame create not supported"))
    }
    fn frame_drop(&mut self, _name: &str) -> Result<(), String> {
        Err(rc_err(111, "frame drop not supported"))
    }
    fn drop_obs_in(&mut self, _rows_1based: &[usize]) -> Result<(), String> {
        Ok(())
    }
    fn value_label_entries(&self, _name: &str) -> Vec<(f64, String)> {
        Vec::new()
    }
    fn scalar(&self, name: &str) -> Option<f64>;
    fn set_scalar(&mut self, name: &str, v: f64);
    fn local(&self, name: &str) -> Option<String>;
    fn set_local(&mut self, name: &str, v: &str);
    fn global_macro(&self, name: &str) -> Option<String>;
    fn set_global_macro(&mut self, _name: &str, _v: &str) {}
    fn temp_filename(&mut self) -> String {
        std::env::temp_dir()
            .join(format!("dodo-mtmp-{}.tmp", std::process::id()))
            .display()
            .to_string()
    }
    fn temp_name(&mut self) -> String {
        "__m00001".to_string()
    }
    fn resolve_path(&self, raw: &str) -> Result<std::path::PathBuf, String> {
        Ok(std::path::PathBuf::from(raw))
    }
    fn chdir(&mut self, _raw: &str) -> Result<(), String> {
        Err(rc_err(601, "chdir not supported"))
    }
    fn find_file(&self, name: &str) -> Option<String> {
        let p = std::path::Path::new(name);
        if p.is_file() {
            Some(p.display().to_string())
        } else {
            None
        }
    }
    fn run_stata(&mut self, cmd: &str, engine: &mut Mata) -> Result<(), String>;
    fn uniform(&mut self) -> f64;
    fn uniform_int(&mut self, lo: i64, hi: i64) -> Option<f64> {
        if hi < lo {
            return None;
        }
        let span = (hi as i128 - lo as i128 + 1) as f64;
        Some((lo as f64 + (self.uniform() * span).floor()).min(hi as f64))
    }
    fn rng_seed_get(&self) -> String {
        "123456789".to_string()
    }
    fn rng_seed_set(&mut self, _seed: &str) -> Result<(), String> {
        Ok(())
    }
    /// Expand a Stata varlist (abbreviations, wildcards) into variable names.
    fn varlist(&self, spec: &str) -> Result<Vec<String>, String>;
    fn st_data(
        &self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
    ) -> Result<Mat, String>;
    fn st_sdata(
        &self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
    ) -> Result<SMat, String>;
    fn st_store(
        &mut self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
        m: &Mat,
    ) -> Result<(), String>;
    fn st_sstore(
        &mut self,
        rows: Option<&[usize]>,
        vars: &[String],
        select: Option<&str>,
        m: &SMat,
    ) -> Result<(), String>;
    fn add_var(&mut self, ty: &str, name: &str) -> Result<usize, String>;
    fn drop_vars(&mut self, _names: &[String]) -> Result<(), String> { Ok(()) }
    fn nobs(&self) -> usize;
    fn nvars(&self) -> usize;
    fn var_name(&self, idx: usize) -> Option<String>;
    fn var_is_string(&self, name: &str) -> Option<bool>;
    fn var_type(&self, _name: &str) -> Option<String> { None }
    fn var_format(&self, _name: &str) -> Option<String> { None }
    fn set_var_format(&mut self, _name: &str, _fmt: &str) {}
    fn var_label(&self, _name: &str) -> Option<String> { None }
    fn set_var_label(&mut self, _name: &str, _lbl: &str) {}
    fn var_value_label(&self, _name: &str) -> Option<String> { None }
    fn set_var_value_label(&mut self, _name: &str, _lbl: &str) {}
    fn vl_exists(&self, _name: &str) -> bool { false }
    fn vl_modify(&mut self, _name: &str, _pairs: &[(i32, String)]) {}
    fn vl_drop(&mut self, _name: &str) {}
    fn add_obs(&mut self, _n: usize) -> Result<(), String> { Ok(()) }
    fn drop_obs_mask(&mut self, _drop: &[bool]) -> Result<(), String> { Ok(()) }
    fn macro_expand(&mut self, s: &str) -> String { s.to_string() }
    fn st_dir(&self, _scope: &str, _category: &str, _pattern: &str) -> Vec<String> { Vec::new() }
}

#[derive(Clone)]
pub(super) struct ViewBinding {
    pub rows: Option<Vec<usize>>,
    pub vars: Vec<String>,
    pub select: Option<String>,
    pub is_str: bool,
}

pub(super) struct Frame {
    pub locals: HashMap<String, Rc<RefCell<Value>>>,
    pub views: HashMap<String, ViewBinding>,
    pub this: Option<super::value::ObjRef>,
    pub class: Option<String>,
    pub argc: usize,
    pub is_top_level: bool,
}

impl Frame {
    fn new() -> Self {
        Frame {
            locals: HashMap::new(),
            views: HashMap::new(),
            this: None,
            class: None,
            argc: 0,
            is_top_level: false,
        }
    }
}

pub(super) enum Flow {
    Normal,
    Break,
    Continue,
    Return(Value),
}

#[derive(Debug, Clone)]
pub(super) struct TokenState {
    wchars: Vec<String>,
    pchars: Vec<String>,
    qchars: Vec<(String, String)>,
    input: String,
    pos: usize,
}

impl TokenState {
    fn new() -> Self {
        Self {
            wchars: vec![" ".to_string(), "\t".to_string(), "\n".to_string(), "\r".to_string()],
            pchars: Vec::new(),
            qchars: vec![("\"".to_string(), "\"".to_string()), ("`\"".to_string(), "\"'".to_string())],
            input: String::new(),
            pos: 0,
        }
    }
    fn skip_ws(&mut self) {
        while self.pos < self.input.len() {
            let rest = &self.input[self.pos..];
            if let Some(w) = self.wchars.iter().find(|w| !w.is_empty() && rest.starts_with(w.as_str())) {
                self.pos += w.len();
            } else {
                break;
            }
        }
    }
    fn next_token(&mut self) -> String {
        self.skip_ws();
        if self.pos >= self.input.len() {
            return String::new();
        }
        let rest = &self.input[self.pos..];
        // Check parsing chars (returned as standalone token)
        if let Some(p) = self.pchars.iter().find(|p| !p.is_empty() && rest.starts_with(p.as_str())) {
            let tok = p.clone();
            self.pos += tok.len();
            return tok;
        }
        // Check quoted string (nesting supported when open != close, e.g. `()` or `` `"..."' ``)
        for (open, close) in &self.qchars {
            if !open.is_empty() && rest.starts_with(open.as_str()) {
                let start = self.pos;
                self.pos += open.len();
                let mut depth = 1usize;
                while self.pos < self.input.len() {
                    if open != close && self.input[self.pos..].starts_with(open.as_str()) {
                        depth += 1;
                        self.pos += open.len();
                        continue;
                    }
                    if self.input[self.pos..].starts_with(close.as_str()) {
                        self.pos += close.len();
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                        continue;
                    }
                    let ch = self.input[self.pos..].chars().next().unwrap();
                    self.pos += ch.len_utf8();
                }
                return self.input[start..self.pos].to_string();
            }
        }
        let start = self.pos;
        while self.pos < self.input.len() {
            let r = &self.input[self.pos..];
            if self.wchars.iter().any(|w| !w.is_empty() && r.starts_with(w.as_str()))
                || self.pchars.iter().any(|p| !p.is_empty() && r.starts_with(p.as_str()))
                || self.qchars.iter().any(|(o, _)| !o.is_empty() && r.starts_with(o.as_str()))
            {
                break;
            }
            let ch = r.chars().next().unwrap();
            self.pos += ch.len_utf8();
        }
        self.input[start..self.pos].to_string()
    }
    fn rest(&self) -> String {
        let mut p = self.pos;
        while p < self.input.len() {
            let r = &self.input[p..];
            if let Some(w) = self.wchars.iter().find(|w| !w.is_empty() && r.starts_with(w.as_str())) {
                p += w.len();
            } else {
                break;
            }
        }
        self.input[p..].to_string()
    }
}

#[derive(Default)]
pub struct Mata {
    pub globals: HashMap<String, Rc<RefCell<Value>>>,
    pub(super) global_views: HashMap<String, ViewBinding>,
    pub(super) funcs: HashMap<String, Rc<FuncDef>>,
    pub(super) ado_funcs: HashMap<String, HashMap<String, Rc<FuncDef>>>,
    pub(super) ado_classes: HashMap<String, HashMap<String, ClassDef>>,
    pub(super) current_ado_ns: Option<String>,
    pub(super) classes: HashMap<String, ClassDef>,
    pub(super) open_files: HashMap<i64, std::fs::File>,
    pub(super) next_fh: i64,
    pub(super) tokenizers: HashMap<i64, TokenState>,
    pub(super) next_th: i64,
    pub(super) cvpermutes: HashMap<i64, CvPermuteState>,
    pub(super) next_cvp: i64,
    pub(super) regex_caps: Vec<String>,
    depth: usize,
}

pub(super) enum CvPermuteState {
    Real { items: Vec<f64>, first: bool, done: bool },
    Str { items: Vec<String>, first: bool, done: bool },
}

fn next_lex_perm_f64(a: &mut [f64]) -> bool {
    let n = a.len();
    if n < 2 {
        return false;
    }
    let mut i = n - 2;
    loop {
        if a[i].total_cmp(&a[i + 1]).is_lt() {
            let mut j = n - 1;
            while !a[i].total_cmp(&a[j]).is_lt() {
                j -= 1;
            }
            a.swap(i, j);
            a[i + 1..].reverse();
            return true;
        }
        if i == 0 {
            return false;
        }
        i -= 1;
    }
}

fn next_lex_perm_str(a: &mut [String]) -> bool {
    let n = a.len();
    if n < 2 {
        return false;
    }
    let mut i = n - 2;
    loop {
        if a[i] < a[i + 1] {
            let mut j = n - 1;
            while !(a[i] < a[j]) {
                j -= 1;
            }
            a.swap(i, j);
            a[i + 1..].reverse();
            return true;
        }
        if i == 0 {
            return false;
        }
        i -= 1;
    }
}

/// Functions shipped as host shims for ado-files that Dodo already special-cases;
/// their Mata definitions are not loaded (the shims in the interpreter win).
const SHIMMED: &[&str] = &["estout_omitted_and_base", "estout_rown_hasblanks", "estout_rtfencode"];

pub fn default_value(spec: &TypeSpec) -> Value {
    let scalar = spec.org == "scalar";
    match spec.eltype.as_str() {
        "string" => {
            if scalar {
                Value::Str(SMat::scalar(""))
            } else {
                Value::Str(SMat::empty())
            }
        }
        "real" | "numeric" | "complex" => {
            if scalar {
                Value::scalar(MISSING)
            } else {
                Value::Real(Mat::empty())
            }
        }
        "pointer" => Value::Ptr(None),
        _ => Value::Real(Mat::empty()),
    }
}

impl Mata {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.globals.clear();
        self.global_views.clear();
        self.funcs.clear();
        self.ado_funcs.clear();
        self.ado_classes.clear();
        self.classes.clear();
    }

    /// Clear interactive Mata globals and views while preserving loaded library
    /// functions and classes (matching Stata `clear mata` / `clear all` behavior
    /// for `.mlib` / preloaded `.mata` libraries).
    pub fn clear_globals(&mut self) {
        self.globals.clear();
        self.global_views.clear();
    }

    pub fn set_ado_ns(&mut self, ns: Option<String>) -> Option<String> {
        std::mem::replace(&mut self.current_ado_ns, ns)
    }

    pub fn rename_global(&mut self, old: &str, new: &str) -> Result<(), String> {
        let old = old.trim();
        let new = new.trim();
        if old.is_empty() || new.is_empty() {
            return Err(rc_err(3000, "mata rename requires two names"));
        }
        if let Some(val) = self.globals.remove(old) {
            self.globals.insert(new.to_string(), val);
            if let Some(view) = self.global_views.remove(old) {
                self.global_views.insert(new.to_string(), view);
            }
            Ok(())
        } else {
            Err(rc_err(3499, format!("{old} not found")))
        }
    }

    pub fn drop_names(&mut self, names: &[String]) {
        for raw in names {
            let n = raw.strip_suffix("()").unwrap_or(raw);
            self.globals.remove(n);
            self.funcs.remove(n);
            self.classes.remove(n);
        }
    }

    pub fn set_global(&mut self, name: &str, val: Value) {
        self.globals
            .insert(name.to_string(), Rc::new(RefCell::new(val)));
    }

    pub fn get_global(&self, name: &str) -> Option<Value> {
        self.globals.get(name).map(|rc| rc.borrow().clone())
    }

    pub fn remove_global(&mut self, name: &str) {
        self.globals.remove(name);
        self.global_views.remove(name);
    }

    pub fn has_function(&self, raw: &str) -> bool {
        let n = raw.trim().strip_suffix("()").unwrap_or(raw.trim());
        self.funcs.contains_key(n) || self.classes.contains_key(n)
    }

    /// Parse and run Mata source (a `mata:` block or a one-liner).
    pub fn run_source(&mut self, src: &str, host: &mut dyn Host) -> Result<(), String> {
        let items = parse_program(src)?;
        let mut frame = Frame::new();
        frame.is_top_level = true;
        let mut result = Ok(());
        for item in items {
            match item {
                TopItem::Func(def) => self.define_func(def),
                TopItem::Class(def) => {
                    let name = def.name.clone();
                    let cur_ns = self.current_ado_ns.clone();
                    // Helper to merge methods & parent fields into a ClassDef within a target map.
                    let merge_class = |map: &mut HashMap<String, ClassDef>, mut def: ClassDef| {
                        let cname = def.name.clone();
                        if let Some(p) = map.remove(&cname) {
                            def.methods = p.methods;
                        }
                        if let Some(parent_name) = def.parent.clone() {
                            if let Some(parent_def) = map.get(&parent_name) {
                                let existing_fields: std::collections::HashSet<String> =
                                    def.fields.iter().map(|(n, _)| n.clone()).collect();
                                let mut inherited_fields: Vec<(String, TypeSpec)> = parent_def
                                    .fields
                                    .iter()
                                    .filter(|(n, _)| !existing_fields.contains(n))
                                    .cloned()
                                    .collect();
                                inherited_fields.extend(def.fields);
                                def.fields = inherited_fields;
                                for (mname, mdef) in &parent_def.methods {
                                    if mname != "new" {
                                        def.methods
                                            .entry(mname.clone())
                                            .or_insert_with(|| mdef.clone());
                                    }
                                }
                            }
                        }
                        map.insert(cname, def);
                    };
                    if let Some(ns) = cur_ns {
                        let ns_map = self.ado_classes.entry(ns).or_default();
                        merge_class(ns_map, def.clone());
                    }
                    merge_class(&mut self.classes, def);
                    let _ = name;
                }
                TopItem::Stmt(s) => match self.exec_stmt(&s, &mut frame, host) {
                    Ok(_) => {}
                    Err(e) => {
                        result = Err(e);
                        break;
                    }
                },
            }
        }
        result
    }

    fn lookup_class<'a>(&'a self, class: &str, ns: Option<&str>) -> Option<&'a ClassDef> {
        ns.and_then(|n| self.ado_classes.get(n))
            .and_then(|m| m.get(class))
            .or_else(|| self.classes.get(class))
    }

    fn lookup_method(&self, class: &str, name: &str, ns: Option<&str>) -> Option<Rc<FuncDef>> {
        let mut cur = Some(class);
        let mut hops = 0usize;
        while let Some(cn) = cur {
            if hops > 32 {
                break;
            }
            hops += 1;
            let c = self.lookup_class(cn, ns)?;
            if let Some(m) = c.methods.get(name) {
                return Some(m.clone());
            }
            cur = c.parent.as_deref();
        }
        None
    }

    fn define_func(&mut self, def: FuncDef) {
        if def.class.is_none() && SHIMMED.contains(&def.name.as_str()) {
            return;
        }
        let def = Rc::new(def);
        match &def.class {
            Some(cn) => {
                if let Some(ref ns) = self.current_ado_ns {
                    let ns_entry = self
                        .ado_classes
                        .entry(ns.clone())
                        .or_default()
                        .entry(cn.clone())
                        .or_insert_with(|| ClassDef {
                            name: cn.clone(),
                            ..Default::default()
                        });
                    ns_entry.methods.insert(def.name.clone(), def.clone());
                }
                let entry = self.classes.entry(cn.clone()).or_insert_with(|| ClassDef {
                    name: cn.clone(),
                    ..Default::default()
                });
                entry.methods.insert(def.name.clone(), def.clone());
            }
            None => {
                if let Some(ref ns) = self.current_ado_ns {
                    self.ado_funcs
                        .entry(ns.clone())
                        .or_default()
                        .insert(def.name.clone(), def.clone());
                }
                self.funcs.insert(def.name.clone(), def);
            }
        }
    }

    // ---------------------------------------------------------------- statements

    pub(super) fn exec_stmt(
        &mut self,
        s: &Stmt,
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<Flow, String> {
        match s {
            Stmt::Expr(e, line) => {
                let is_assign = matches!(e, Expr::Assign(..) | Expr::IncDec(..));
                let v = self.eval(e, f, h).map_err(|err| annotate(err, *line))?;
                if f.is_top_level && !is_assign && !h.quiet() {
                    print_value(&v);
                }
                Ok(Flow::Normal)
            }
            Stmt::Decl(spec, names) => {
                for (n, init) in names {
                    if spec.is_external || f.is_top_level {
                        let slot = if let Some(g) = self.globals.get(n) {
                            Rc::clone(g)
                        } else {
                            let v = if let Some(cn) = &spec.class_name {
                                if spec.eltype == "class"
                                    && (spec.org == "scalar" || spec.org.is_empty())
                                {
                                    self.instantiate(cn, h)?
                                } else {
                                    default_value(spec)
                                }
                            } else {
                                default_value(spec)
                            };
                            let s = Rc::new(RefCell::new(v));
                            self.globals.insert(n.clone(), Rc::clone(&s));
                            s
                        };
                        if !f.is_top_level {
                            f.locals.insert(n.clone(), slot);
                        }
                        if let Some(e) = init {
                            let v = self.eval(e, f, h)?;
                            self.write_var(n, v, f);
                        }
                        continue;
                    }
                    if let Some(e) = init {
                        let v = self.eval(e, f, h)?;
                        self.write_var(n, v, f);
                        continue;
                    }
                    if f.locals.contains_key(n) {
                        continue;
                    }
                    let v = if let Some(cn) = &spec.class_name {
                        if spec.eltype == "class"
                            && (spec.org == "scalar" || spec.org.is_empty())
                        {
                            self.instantiate(cn, h)?
                        } else {
                            default_value(spec)
                        }
                    } else {
                        default_value(spec)
                    };
                    f.locals.insert(n.clone(), Rc::new(RefCell::new(v)));
                }
                Ok(Flow::Normal)
            }
            Stmt::Block(stmts) => {
                for st in stmts {
                    match self.exec_stmt(st, f, h)? {
                        Flow::Normal => {}
                        other => return Ok(other),
                    }
                }
                Ok(Flow::Normal)
            }
            Stmt::If(c, t, e) => {
                let cond = self.eval(c, f, h)?.truthy()?;
                if cond {
                    self.exec_stmt(t, f, h)
                } else if let Some(e) = e {
                    self.exec_stmt(e, f, h)
                } else {
                    Ok(Flow::Normal)
                }
            }
            Stmt::For(init, cond, incr, body) => {
                if let Some(i) = init {
                    self.eval(i, f, h)?;
                }
                loop {
                    if let Some(c) = cond {
                        if !self.eval(c, f, h)?.truthy()? {
                            break;
                        }
                    }
                    match self.exec_stmt(body, f, h)? {
                        Flow::Break => break,
                        Flow::Return(v) => return Ok(Flow::Return(v)),
                        _ => {}
                    }
                    if let Some(i) = incr {
                        self.eval(i, f, h)?;
                    }
                }
                Ok(Flow::Normal)
            }
            Stmt::While(c, body) => {
                while self.eval(c, f, h)?.truthy()? {
                    match self.exec_stmt(body, f, h)? {
                        Flow::Break => break,
                        Flow::Return(v) => return Ok(Flow::Return(v)),
                        _ => {}
                    }
                }
                Ok(Flow::Normal)
            }
            Stmt::DoWhile(body, c) => {
                loop {
                    match self.exec_stmt(body, f, h)? {
                        Flow::Break => break,
                        Flow::Return(v) => return Ok(Flow::Return(v)),
                        _ => {}
                    }
                    if !self.eval(c, f, h)?.truthy()? {
                        break;
                    }
                }
                Ok(Flow::Normal)
            }
            Stmt::Return(e) => {
                let v = match e {
                    Some(e) => self.eval(e, f, h)?,
                    None => Value::Void,
                };
                Ok(Flow::Return(v))
            }
            Stmt::Break => Ok(Flow::Break),
            Stmt::Continue => Ok(Flow::Continue),
        }
    }

    // ---------------------------------------------------------------- variables

    pub(super) fn instantiate(&mut self, class: &str, h: &mut dyn Host) -> Result<Value, String> {
        if class == "AssociativeArray" {
            return Ok(Value::Assoc(Rc::new(RefCell::new(super::value::AssocMap::new()))));
        }
        let found_ns = self
            .current_ado_ns
            .as_deref()
            .filter(|ns| self.ado_classes.get(*ns).is_some_and(|m| m.contains_key(class)))
            .map(str::to_string);
        let def = self
            .lookup_class(class, found_ns.as_deref())
            .ok_or_else(|| rc_err(3000, format!("class {class} not found")))?;
        let mut fields = HashMap::new();
        let spec_list: Vec<(String, TypeSpec)> = def.fields.clone();
        let ctor = def.methods.get("new").cloned();
        let is_struct = def.is_struct;
        for (n, spec) in &spec_list {
            let v = if spec.eltype == "class" && spec.class_name.as_deref() != Some(class) {
                // nested class members start as fresh instances
                match &spec.class_name {
                    Some(cn)
                        if cn == "AssociativeArray"
                            || self.lookup_class(cn, found_ns.as_deref()).is_some() =>
                    {
                        self.instantiate(cn, h)?
                    }
                    _ => default_value(spec),
                }
            } else {
                default_value(spec)
            };
            fields.insert(n.clone(), v);
        }
        let obj = Rc::new(RefCell::new(Object {
            class: class.to_string(),
            is_struct,
            ado_ns: found_ns.clone(),
            fields,
        }));
        if let Some(c) = ctor {
            let saved_ns = self.current_ado_ns.clone();
            if found_ns.is_some() {
                self.current_ado_ns = found_ns;
            }
            let res = self.call_user(&c, Vec::new(), Some(obj.clone()), h);
            self.current_ado_ns = saved_ns;
            res?;
        }
        Ok(Value::Obj(obj))
    }

    fn read_var(&self, name: &str, f: &Frame) -> Result<Value, String> {
        let map = if f.is_top_level { &self.globals } else { &f.locals };
        if let Some(slot) = map.get(name) {
            return Ok(slot.borrow().clone());
        }
        if let Some(obj) = &f.this {
            if name == "this" {
                return Ok(Value::Obj(obj.clone()));
            }
            if let Some(v) = obj.borrow().fields.get(name) {
                return Ok(v.clone());
            }
        }
        if name == "NULL" {
            return Ok(Value::Ptr(None));
        }
        Err(rc_err(3499, format!("{name}: variable not found")))
    }

    fn write_var(&mut self, name: &str, v: Value, f: &mut Frame) {
        if f.is_top_level {
            if let Some(slot) = self.globals.get(name) {
                *slot.borrow_mut() = v;
                return;
            }
            self.globals.insert(name.to_string(), Rc::new(RefCell::new(v)));
            return;
        }
        if let Some(slot) = f.locals.get(name) {
            *slot.borrow_mut() = v;
            return;
        }
        if let Some(obj) = &f.this {
            let mut o = obj.borrow_mut();
            if o.fields.contains_key(name) {
                o.fields.insert(name.to_string(), v);
                return;
            }
        }
        f.locals.insert(name.to_string(), Rc::new(RefCell::new(v)));
    }

    fn flush_view(&self, name: &str, v: &Value, f: &Frame, h: &mut dyn Host) -> Result<(), String> {
        let vb = f.views.get(name).or_else(|| self.global_views.get(name));
        let Some(vb) = vb else {
            return Ok(());
        };
        if vb.is_str {
            if let Value::Str(s) = v {
                h.st_sstore(vb.rows.as_deref(), &vb.vars, vb.select.as_deref(), s)?;
            }
        } else if let Value::Real(m) = v {
            h.st_store(vb.rows.as_deref(), &vb.vars, vb.select.as_deref(), m)?;
        }
        Ok(())
    }

    fn assign_to(
        &mut self,
        target: &Expr,
        v: Value,
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<(), String> {
        match target {
            Expr::Var(n) => {
                f.views.remove(n);
                self.global_views.remove(n);
                self.write_var(n, v, f);
                Ok(())
            }
            Expr::Deref(ptr_e) => {
                let p = self.eval(ptr_e, f, h)?;
                let unwrapped = match p {
                    Value::PMat(mut pm) if pm.d.len() == 1 => pm.d.remove(0),
                    other => other,
                };
                match unwrapped {
                    Value::Ptr(Some(slot)) => {
                        *slot.borrow_mut() = v;
                        Ok(())
                    }
                    Value::Ptr(None) => Err(rc_err(3300, "dereference of NULL pointer")),
                    _ => Err(rc_err(3250, "pointer required for dereference")),
                }
            }
            Expr::Member(obj_e, name) => {
                let o = self.eval(obj_e, f, h)?;
                match o {
                    Value::Obj(r) => {
                        r.borrow_mut().fields.insert(name.clone(), v);
                        Ok(())
                    }
                    Value::PMat(pm) if !pm.d.is_empty() => match &pm.d[0] {
                        Value::Obj(r) => {
                            r.borrow_mut().fields.insert(name.clone(), v);
                            Ok(())
                        }
                        _ => Err(rc_err(3250, format!("{name}: member of a non-class value"))),
                    },
                    _ => Err(rc_err(3250, format!("{name}: member of a non-class value"))),
                }
            }
            Expr::Index(base, subs) => {
                let cur = self.eval(base, f, h)?;
                let newv = self.assign_index(cur, subs, v, f, h)?;
                if let Expr::Var(n) = base.as_ref() {
                    self.flush_view(n, &newv, f, h)?;
                    self.write_var(n, newv, f);
                    Ok(())
                } else {
                    self.assign_to(base, newv, f, h)
                }
            }
            Expr::RangeIndex(base, a, b) => {
                let cur = self.eval(base, f, h)?;
                let (ri, ci) = self.resolve_range(&cur, a, b, f, h)?;
                let newv = Self::assign_idx(cur, &ri, &ci, v)?;
                if let Expr::Var(n) = base.as_ref() {
                    self.flush_view(n, &newv, f, h)?;
                    self.write_var(n, newv, f);
                    Ok(())
                } else {
                    self.assign_to(base, newv, f, h)
                }
            }
            Expr::Assign(lhs, _) => self.assign_to(lhs, v, f, h),
            _ => Err(rc_err(3000, "invalid assignment target")),
        }
    }

    fn assign_index(
        &mut self,
        cur: Value,
        subs: &[Sub],
        v: Value,
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        let (ri, ci) = self.resolve_subs(&cur, subs, f, h)?;
        Self::assign_idx(cur, &ri, &ci, v)
    }

    fn assign_idx(cur: Value, ri: &Idx, ci: &Idx, v: Value) -> Result<Value, String> {
        match (cur, v) {
            (Value::Real(mut m), Value::Real(src)) => {
                if m.r == 0 && m.c == 0 {
                    return Err(rc_err(3300, "subscript invalid: assigning into empty matrix"));
                }
                ops::assign_real(&mut m, ri, ci, &src)?;
                Ok(Value::Real(m))
            }
            (Value::Complex(mut m), Value::Complex(src)) => {
                ops::assign_complex(&mut m, ri, ci, &src)?;
                Ok(Value::Complex(m))
            }
            (Value::Complex(mut m), Value::Real(src)) => {
                let csrc = super::value::CMat::from_real(&src);
                ops::assign_complex(&mut m, ri, ci, &csrc)?;
                Ok(Value::Complex(m))
            }
            (Value::Str(mut m), Value::Str(src)) => {
                ops::assign_str(&mut m, ri, ci, &src)?;
                Ok(Value::Str(m))
            }
            (Value::PMat(mut m), src) => {
                ops::assign_ptr(&mut m, ri, ci, &src)?;
                Ok(Value::PMat(m))
            }
            _ => Err(rc_err(3250, "type mismatch in subscript assignment")),
        }
    }

    /// Resolve `[| r1,c1 \ r2,c2 |]`, `[| i,j |]` and `[| M |]` (M holds corner coordinates).
    fn resolve_range(
        &mut self,
        base: &Value,
        a: &[Sub],
        b: &[Sub],
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<(Idx, Idx), String> {
        let (rows, cols) = match base {
            Value::Real(m) => (m.r, m.c),
            Value::Complex(m) => (m.r, m.c),
            Value::Str(m) => (m.r, m.c),
            Value::PMat(m) => (m.r, m.c),
            Value::Assoc(_) | Value::Obj(_) | Value::Ptr(_) | Value::Func(_) => (1, 1),
            _ => return Err(rc_err(3250, "subscripts require a matrix")),
        };
        let scal = |me: &mut Mata, subs: &[Sub], f: &mut Frame, h: &mut dyn Host| -> Result<Vec<f64>, String> {
            let mut vals = Vec::new();
            for s in subs {
                vals.push(match s {
                    Sub::All => MISSING,
                    Sub::E(e) => me.eval(e, f, h)?.num()?,
                });
            }
            Ok(vals)
        };
        let (r1, c1, r2, c2);
        if b.is_empty() && a.len() == 1 {
            let Sub::E(e) = &a[0] else {
                return Err(rc_err(3200, "invalid range subscript"));
            };
            let m = self.eval(e, f, h)?.into_mat()?;
            let rng_inline = |lo: f64, hi: f64, ext: usize| -> Vec<usize> {
                let lo = if super::value::is_miss(lo) { 1 } else { lo as usize };
                let hi = if super::value::is_miss(hi) { ext } else { hi as usize };
                (lo.max(1)..=hi.min(ext)).map(|x| x - 1).collect()
            };
            if m.r == 2 && m.c == 2 {
                r1 = m.at(0, 0);
                c1 = m.at(0, 1);
                r2 = m.at(1, 0);
                c2 = m.at(1, 1);
            } else if m.r == 1 && m.c == 2 {
                r1 = m.d[0];
                c1 = m.d[1];
                r2 = r1;
                c2 = c1;
            } else if m.r == 2 && m.c == 1 {
                // 2x1 colvector (a \ b): selects range a..b along vector axis
                if rows == 1 && cols > 1 {
                    return Ok((Idx::All, Idx::List(rng_inline(m.d[0], m.d[1], cols))));
                }
                return Ok((Idx::List(rng_inline(m.d[0], m.d[1], rows)), Idx::All));
            } else if m.r == 1 && m.c == 1 {
                if rows == 1 && cols > 1 {
                    return Ok((Idx::All, Idx::List(rng_inline(m.d[0], m.d[0], cols))));
                }
                return Ok((Idx::List(rng_inline(m.d[0], m.d[0], rows)), Idx::All));
            } else {
                return Err(rc_err(3200, "range subscript matrix must be 1x2, 2x1, or 2x2"));
            }
        } else if b.is_empty() {
            if a.len() == 2 {
                let m0 = match &a[0] {
                    Sub::All => super::value::Mat::col(vec![MISSING, MISSING]),
                    Sub::E(e) => self.eval(e, f, h)?.into_mat()?,
                };
                let m1 = match &a[1] {
                    Sub::All => super::value::Mat::col(vec![MISSING, MISSING]),
                    Sub::E(e) => self.eval(e, f, h)?.into_mat()?,
                };
                if m0.d.len() == 2 || m1.d.len() == 2 {
                    r1 = m0.d[0];
                    r2 = if m0.d.len() >= 2 { m0.d[1] } else { m0.d[0] };
                    c1 = m1.d[0];
                    c2 = if m1.d.len() >= 2 { m1.d[1] } else { m1.d[0] };
                } else if m0.d.len() == 1 && m1.d.len() == 1 {
                    r1 = m0.d[0];
                    c1 = m1.d[0];
                    r2 = r1;
                    c2 = c1;
                } else {
                    return Err(rc_err(3200, "range subscript needs two coordinates"));
                }
            } else {
                let v = scal(self, a, f, h)?;
                if v.len() != 2 {
                    return Err(rc_err(3200, "range subscript needs two coordinates"));
                }
                r1 = v[0];
                c1 = v[1];
                r2 = r1;
                c2 = c1;
            }
        } else {
            let mut va = scal(self, a, f, h)?;
            let mut vb = scal(self, b, f, h)?;
            if va.len() == 1 {
                va.push(MISSING);
            }
            if vb.len() == 1 {
                vb.push(MISSING);
            }
            r1 = va[0];
            c1 = va[1];
            r2 = vb[0];
            c2 = vb[1];
        }
        let rng = |lo: f64, hi: f64, ext: usize, default_lo: usize| -> Vec<usize> {
            let lo = if super::value::is_miss(lo) { default_lo } else { lo as usize };
            let hi = if super::value::is_miss(hi) { ext } else { hi as usize };
            (lo.max(1)..=hi.min(ext)).map(|x| x - 1).collect()
        };
        // x[| i \ j |] on a row vector selects columns i..j
        if rows == 1 && cols > 1 && a.len() == 1 && b.len() == 1 {
            return Ok((Idx::All, Idx::List(rng(r1, r2, cols, 1))));
        }
        Ok((Idx::List(rng(r1, r2, rows, 1)), Idx::List(rng(c1, c2, cols, 1))))
    }

    fn resolve_subs(
        &mut self,
        base: &Value,
        subs: &[Sub],
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<(Idx, Idx), String> {
        let (rows, cols) = match base {
            Value::Real(m) => (m.r, m.c),
            Value::Complex(m) => (m.r, m.c),
            Value::Str(m) => (m.r, m.c),
            Value::PMat(m) => (m.r, m.c),
            Value::Assoc(_) | Value::Obj(_) | Value::Ptr(_) | Value::Func(_) => (1, 1),
            _ => return Err(rc_err(3250, "subscripts require a matrix")),
        };
        let mut idxs: Vec<Idx> = Vec::new();
        let extents: Vec<usize> = if subs.len() == 1 {
            vec![if rows == 1 { cols } else { rows }]
        } else {
            vec![rows, cols]
        };
        for (k, s) in subs.iter().enumerate() {
            let ext = *extents.get(k).ok_or_else(|| rc_err(3200, "too many subscripts"))?;
            match s {
                Sub::All => idxs.push(Idx::All),
                Sub::E(Expr::Bin(op @ (BinOp::RangeRow | BinOp::RangeCol), a, b)) => {
                    let av = self.eval(a, f, h)?.num()?;
                    let bv = self.eval(b, f, h)?.num()?;
                    let start = if super::value::is_miss(av) { 1.0 } else { av };
                    let end = if super::value::is_miss(bv) { ext as f64 } else { bv };
                    let v = Value::Real(ops::range(start, end, matches!(op, BinOp::RangeCol))?);
                    idxs.push(ops::make_idx(&v, ext)?);
                }
                Sub::E(e) => {
                    let v = self.eval(e, f, h)?;
                    idxs.push(ops::make_idx(&v, ext)?);
                }
            }
        }
        match idxs.len() {
            1 => {
                let one = idxs.pop().unwrap();
                if rows == 1 {
                    Ok((Idx::All, one))
                } else if cols == 1 {
                    Ok((one, Idx::All))
                } else {
                    Err(rc_err(3200, "single subscript requires a vector"))
                }
            }
            2 => {
                let c = idxs.pop().unwrap();
                let r = idxs.pop().unwrap();
                Ok((r, c))
            }
            _ => Err(rc_err(3200, "invalid number of subscripts")),
        }
    }

    // ---------------------------------------------------------------- expressions

    pub(super) fn eval(&mut self, e: &Expr, f: &mut Frame, h: &mut dyn Host) -> Result<Value, String> {
        match e {
            Expr::Num(v) => Ok(Value::scalar(*v)),
            Expr::Imag(v) => Ok(Value::Complex(super::value::CMat::scalar(0.0, *v))),
            Expr::Str(s) => Ok(Value::string(s.clone())),
            Expr::Var(n) => {
                if n == "this" {
                    if let Some(o) = &f.this {
                        return Ok(Value::Obj(o.clone()));
                    }
                }
                self.read_var(n, f)
            }
            Expr::Neg(x) => match self.eval(x, f, h)? {
                Value::Complex(m) => Ok(Value::Complex(super::value::CMat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&(re, im)| (-re, -im)).collect(),
                })),
                v => {
                    let m = v.mat()?;
                    Ok(Value::Real(Mat {
                        r: m.r,
                        c: m.c,
                        d: m.d.iter().map(|&a| if super::value::is_miss(a) { MISSING } else { -a }).collect(),
                    }))
                }
            },
            Expr::Not(x) => {
                let v = self.eval(x, f, h)?;
                let m = v.mat()?;
                Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&a| if a == 0.0 { 1.0 } else { 0.0 }).collect(),
                }))
            }
            Expr::Transpose(x) => match self.eval(x, f, h)? {
                Value::Real(m) => Ok(Value::Real(m.t())),
                Value::Complex(m) => Ok(Value::Complex(m.t_conj())),
                Value::Str(m) => Ok(Value::Str(m.t())),
                other => Ok(other),
            },
            Expr::Bin(op, a, b) => self.eval_bin(op, a, b, f, h),
            Expr::Cond(c, a, b) => {
                if self.eval(c, f, h)?.truthy()? {
                    self.eval(a, f, h)
                } else {
                    self.eval(b, f, h)
                }
            }
            Expr::Assign(t, v) => {
                let val = self.eval(v, f, h)?;
                self.assign_to(t, val.clone(), f, h)?;
                Ok(val)
            }
            Expr::IncDec(t, d, is_post) => {
                let old = self.eval(t, f, h)?.num()?;
                let new = old + d;
                self.assign_to(t, Value::scalar(new), f, h)?;
                Ok(Value::scalar(if *is_post { old } else { new }))
            }
            Expr::AddrOf(n) => Ok(Value::Func(n.clone())),
            Expr::Addr(inner) => match inner.as_ref() {
                Expr::Var(name) => {
                    let existing = if f.is_top_level {
                        self.globals.get(name)
                    } else {
                        f.locals.get(name)
                    };
                    if let Some(slot) = existing {
                        Ok(Value::Ptr(Some(Rc::clone(slot))))
                    } else if name == "NULL" {
                        Ok(Value::Ptr(None))
                    } else if self.funcs.contains_key(name) {
                        Ok(Value::Func(name.clone()))
                    } else if let Some(obj) = &f.this {
                        if let Some(v) = obj.borrow().fields.get(name).cloned() {
                            Ok(Value::Ptr(Some(Rc::new(RefCell::new(v)))))
                        } else {
                            let slot = Rc::new(RefCell::new(Value::Real(Mat::empty())));
                            if f.is_top_level {
                                self.globals.insert(name.clone(), Rc::clone(&slot));
                            } else {
                                f.locals.insert(name.clone(), Rc::clone(&slot));
                            }
                            Ok(Value::Ptr(Some(slot)))
                        }
                    } else {
                        let slot = Rc::new(RefCell::new(Value::Real(Mat::empty())));
                        if f.is_top_level {
                            self.globals.insert(name.clone(), Rc::clone(&slot));
                        } else {
                            f.locals.insert(name.clone(), Rc::clone(&slot));
                        }
                        Ok(Value::Ptr(Some(slot)))
                    }
                }
                other => {
                    let v = self.eval(other, f, h)?;
                    Ok(Value::Ptr(Some(Rc::new(RefCell::new(v)))))
                }
            },
            Expr::Deref(inner) => {
                let p = self.eval(inner, f, h)?;
                let unwrapped = match p {
                    Value::PMat(mut pm) if pm.d.len() == 1 => pm.d.remove(0),
                    other => other,
                };
                match unwrapped {
                    Value::Ptr(Some(slot)) => Ok(slot.borrow().clone()),
                    Value::Ptr(None) => Err(rc_err(3300, "dereference of NULL pointer")),
                    Value::Func(n) => Ok(Value::Func(n)),
                    other => Err(rc_err(3250, format!("pointer required, found {}", other.type_name()))),
                }
            }
            Expr::IndCall(callee, args) => {
                let target = self.eval(callee, f, h)?;
                let fname = match target {
                    Value::Func(n) => n,
                    Value::Ptr(Some(slot)) => match slot.borrow().clone() {
                        Value::Func(n) => n,
                        other => return Err(rc_err(3250, format!("function pointer expected, found {}", other.type_name()))),
                    },
                    other => return Err(rc_err(3250, format!("function pointer expected, found {}", other.type_name()))),
                };
                self.eval_call(&fname, args, f, h, true)
            }
            Expr::Member(o, name) => {
                let ov = self.eval(o, f, h)?;
                match ov {
                    Value::Obj(r) => r
                        .borrow()
                        .fields
                        .get(name)
                        .cloned()
                        .ok_or_else(|| rc_err(3499, format!("{name}: member not found"))),
                    Value::PMat(pm) => {
                        if pm.d.is_empty() {
                            return Err(rc_err(3250, format!("{name}: member of an empty matrix")));
                        }
                        // In Stata Mata `[M-2] struct`, `S.field` on a struct matrix accesses `S[1,1].field`.
                        match &pm.d[0] {
                            Value::Obj(r) => r
                                .borrow()
                                .fields
                                .get(name)
                                .cloned()
                                .ok_or_else(|| rc_err(3499, format!("{name}: member not found"))),
                            _ => Err(rc_err(3250, format!("{name}: member of a non-class value"))),
                        }
                    }
                    _ => Err(rc_err(3250, format!("{name}: member of a non-class value"))),
                }
            }
            Expr::Index(base, subs) => {
                let b = self.eval(base, f, h)?;
                let (ri, ci) = self.resolve_subs(&b, subs, f, h)?;
                match b {
                    Value::Real(m) => Ok(Value::Real(ops::index_real(&m, &ri, &ci))),
                    Value::Complex(m) => Ok(Value::Complex(ops::index_complex(&m, &ri, &ci))),
                    Value::Str(m) => Ok(Value::Str(ops::index_str(&m, &ri, &ci))),
                    Value::PMat(m) => Ok(ops::index_ptr(&m, &ri, &ci)),
                    other @ (Value::Assoc(_) | Value::Obj(_) | Value::Ptr(_) | Value::Func(_)) => {
                        let pm = super::value::PMat { r: 1, c: 1, d: vec![other] };
                        Ok(ops::index_ptr(&pm, &ri, &ci))
                    }
                    _ => Err(rc_err(3250, "subscripts require a matrix")),
                }
            }
            Expr::RangeIndex(base, a, b) => {
                let bv = self.eval(base, f, h)?;
                let (ri, ci) = self.resolve_range(&bv, a, b, f, h)?;
                match bv {
                    Value::Real(m) => Ok(Value::Real(ops::index_real(&m, &ri, &ci))),
                    Value::Complex(m) => Ok(Value::Complex(ops::index_complex(&m, &ri, &ci))),
                    Value::Str(m) => Ok(Value::Str(ops::index_str(&m, &ri, &ci))),
                    Value::PMat(m) => Ok(ops::index_ptr(&m, &ri, &ci)),
                    other @ (Value::Assoc(_) | Value::Obj(_) | Value::Ptr(_) | Value::Func(_)) => {
                        let pm = super::value::PMat { r: 1, c: 1, d: vec![other] };
                        Ok(ops::index_ptr(&pm, &ri, &ci))
                    }
                    _ => Err(rc_err(3250, "subscripts require a matrix")),
                }
            }
            Expr::Call(name, args) => self.eval_call(name, args, f, h, true),
            Expr::GlobalCall(name, args) => self.eval_call(name, args, f, h, false),
            Expr::MethodCall(o, name, args) => {
                if matches!(o.as_ref(), Expr::Var(v) if v == "super") {
                    let obj = f
                        .this
                        .clone()
                        .ok_or_else(|| rc_err(3499, "super: not inside a class method"))?;
                    let cur_class = f
                        .class
                        .clone()
                        .unwrap_or_else(|| obj.borrow().class.clone());
                    let obj_ns = obj.borrow().ado_ns.clone();
                    let parent = self
                        .lookup_class(&cur_class, obj_ns.as_deref())
                        .and_then(|c| c.parent.clone())
                        .ok_or_else(|| {
                            rc_err(3499, format!("super.{name}(): class {cur_class} has no parent"))
                        })?;
                    let def = self
                        .lookup_method(&parent, name, obj_ns.as_deref())
                        .ok_or_else(|| rc_err(3499, format!("{parent}.{name}(): method not found")))?;
                    return self.call_with_args(&def, args, Some(obj), f, h);
                }
                let ov = self.eval(o, f, h)?;
                if let Value::Assoc(a) = ov {
                    let vals = self.eval_args(args, f, h)?;
                    return match name.as_str() {
                        "put" => {
                            if vals.len() != 2 {
                                return Err(rc_err(3001, "AssociativeArray.put(): expected 2 arguments"));
                            }
                            let key = super::value::assoc_key(&vals[0])?;
                            let mut b = a.borrow_mut();
                            b.keys.insert(key.clone(), vals[0].clone());
                            b.map.insert(key, vals[1].clone());
                            Ok(Value::Void)
                        }
                        "get" => {
                            if vals.len() != 1 {
                                return Err(rc_err(3001, "AssociativeArray.get(): expected 1 argument"));
                            }
                            let key = super::value::assoc_key(&vals[0])?;
                            let b = a.borrow();
                            Ok(b.map.get(&key).cloned().unwrap_or_else(|| b.notfound.clone()))
                        }
                        "N" => Ok(Value::scalar(a.borrow().map.len() as f64)),
                        "exists" => {
                            if vals.len() != 1 {
                                return Err(rc_err(3001, "AssociativeArray.exists(): expected 1 argument"));
                            }
                            let key = super::value::assoc_key(&vals[0])?;
                            Ok(Value::bool(a.borrow().map.contains_key(&key)))
                        }
                        "remove" => {
                            if vals.len() != 1 {
                                return Err(rc_err(3001, "AssociativeArray.remove(): expected 1 argument"));
                            }
                            let key = super::value::assoc_key(&vals[0])?;
                            let mut b = a.borrow_mut();
                            b.map.remove(&key);
                            b.keys.remove(&key);
                            Ok(Value::Void)
                        }
                        "clear" | "reinit" => {
                            let mut b = a.borrow_mut();
                            b.map.clear();
                            b.keys.clear();
                            Ok(Value::Void)
                        }
                        "notfound" => {
                            if vals.is_empty() {
                                Ok(a.borrow().notfound.clone())
                            } else {
                                a.borrow_mut().notfound = vals[0].clone();
                                Ok(Value::Void)
                            }
                        }
                        "keys" => self.call_builtin("asarray_keys", vec![Value::Assoc(a)], h),
                        _ => Err(rc_err(3499, format!("AssociativeArray.{name}(): method not found"))),
                    };
                }
                let Value::Obj(obj) = ov else {
                    return Err(rc_err(3250, format!("{name}(): not a class instance")));
                };
                let (class, obj_ns) = {
                    let b = obj.borrow();
                    (b.class.clone(), b.ado_ns.clone())
                };
                let def = self
                    .lookup_method(&class, name, obj_ns.as_deref())
                    .ok_or_else(|| rc_err(3499, format!("{class}.{name}(): method not found")))?;
                let saved_ns = self.current_ado_ns.clone();
                if obj_ns.is_some() {
                    self.current_ado_ns = obj_ns;
                }
                let res = self.call_with_args(&def, args, Some(obj), f, h);
                self.current_ado_ns = saved_ns;
                res
            }
        }
    }

    fn eval_bin(
        &mut self,
        op: &BinOp,
        a: &Expr,
        b: &Expr,
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        match op {
            BinOp::And => {
                let x = self.eval(a, f, h)?;
                if !x.truthy()? {
                    return Ok(Value::bool(false));
                }
                Ok(Value::bool(self.eval(b, f, h)?.truthy()?))
            }
            BinOp::Or => {
                let x = self.eval(a, f, h)?;
                if x.truthy()? {
                    return Ok(Value::bool(true));
                }
                Ok(Value::bool(self.eval(b, f, h)?.truthy()?))
            }
            BinOp::HJoin => {
                let x = self.eval(a, f, h)?;
                let y = self.eval(b, f, h)?;
                ops::hjoin(x, y)
            }
            BinOp::VJoin => {
                let x = self.eval(a, f, h)?;
                let y = self.eval(b, f, h)?;
                ops::vjoin(x, y)
            }
            BinOp::RangeRow | BinOp::RangeCol => {
                let x = self.eval(a, f, h)?.num()?;
                let y = self.eval(b, f, h)?.num()?;
                Ok(Value::Real(ops::range(x, y, matches!(op, BinOp::RangeCol))?))
            }
            _ => {
                let x = self.eval(a, f, h)?;
                let y = self.eval(b, f, h)?;
                ops::binary(op, &x, &y)
            }
        }
    }

    // ---------------------------------------------------------------- calls

    fn eval_args(
        &mut self,
        args: &[Sub],
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<Vec<Value>, String> {
        let mut out = Vec::with_capacity(args.len());
        for a in args {
            out.push(match a {
                Sub::All => Value::scalar(MISSING),
                Sub::E(e) => self.eval(e, f, h)?,
            });
        }
        Ok(out)
    }

    fn lvalue_of(e: &Expr) -> Option<&Expr> {
        match e {
            Expr::Var(_) | Expr::Member(..) | Expr::Deref(_) => Some(e),
            Expr::Assign(t, _) if matches!(**t, Expr::Var(_) | Expr::Member(..) | Expr::Deref(_)) => {
                Some(t)
            }
            _ => None,
        }
    }

    fn eval_call(
        &mut self,
        name: &str,
        args: &[Sub],
        f: &mut Frame,
        h: &mut dyn Host,
        allow_method: bool,
    ) -> Result<Value, String> {
        // out-parameter builtins: the first argument is assigned to
        match name {
            "st_view" => return self.st_view_call(args, f, h, false),
            "st_sview" => return self.st_view_call(args, f, h, true),
            "isview" => {
                if args.len() != 1 {
                    return Err(rc_err(3001, "isview(): 1 argument expected"));
                }
                let is_v = match &args[0] {
                    Sub::E(Expr::Var(vname)) => {
                        f.views.contains_key(vname) || self.global_views.contains_key(vname)
                    }
                    _ => false,
                };
                return Ok(Value::bool(is_v));
            }
            "st_subview" => return self.st_subview_call(args, f, h),
            "_edittozerotol" | "_edittozero" => {
                if args.len() != 2 {
                    return Err(rc_err(3001, format!("{name}(): 2 arguments expected")));
                }
                let Some(Sub::E(target)) = args.first() else {
                    return Err(rc_err(3001, format!("{name}(): invalid target")));
                };
                let target = Self::lvalue_of(target).unwrap_or(target).clone();
                let ev = self.eval_args(args, f, h)?;
                let res = self.call_builtin(&name[1..], ev, h)?;
                self.assign_to(&target, res, f, h)?;
                return Ok(Value::Void);
            }
            "_makesymmetric" => {
                if args.len() != 1 {
                    return Err(rc_err(3001, "_makesymmetric(): 1 argument expected"));
                }
                let Some(Sub::E(target)) = args.first() else {
                    return Err(rc_err(3001, "_makesymmetric(): invalid target"));
                };
                let target = Self::lvalue_of(target).unwrap_or(target).clone();
                let ev = self.eval_args(args, f, h)?;
                let sym = self.call_builtin("makesymmetric", ev, h)?;
                self.assign_to(&target, sym, f, h)?;
                return Ok(Value::Void);
            }
            "_editvalue" => {
                if args.len() != 3 {
                    return Err(rc_err(3001, "_editvalue(): 3 arguments expected"));
                }
                let Some(Sub::E(target)) = args.first() else {
                    return Err(rc_err(3001, "_editvalue(): invalid target"));
                };
                let target = Self::lvalue_of(target).unwrap_or(target).clone();
                let ev = self.eval_args(args, f, h)?;
                let edited = self.call_builtin("editvalue", ev, h)?;
                self.assign_to(&target, edited, f, h)?;
                return Ok(Value::Void);
            }
            "tokenset" => {
                if args.len() != 2 {
                    return Err(rc_err(3001, "tokenset(): 2 arguments expected"));
                }
                let ev = self.eval_args(args, f, h)?;
                let id = ev[0].num()? as i64;
                let s = ev[1].text()?;
                let mut cloned = self
                    .tokenizers
                    .get(&id)
                    .cloned()
                    .ok_or_else(|| rc_err(3300, "tokenset(): invalid handle"))?;
                cloned.input = s;
                cloned.pos = 0;
                if let Some(Sub::E(target)) = args.first() {
                    if let Some(lv) = Self::lvalue_of(target).cloned() {
                        let new_id = self.next_th + 1;
                        self.next_th = new_id;
                        self.tokenizers.insert(new_id, cloned);
                        self.assign_to(&lv, Value::scalar(new_id as f64), f, h)?;
                        return Ok(Value::Void);
                    }
                }
                self.tokenizers.insert(id, cloned);
                return Ok(Value::Void);
            }
            "st_select" => {
                if args.len() != 3 {
                    return Err(rc_err(3001, "st_select(): 3 arguments expected"));
                }
                let Some(Sub::E(target)) = args.first() else {
                    return Err(rc_err(3001, "st_select(): invalid target"));
                };
                let target = Self::lvalue_of(target).unwrap_or(target).clone();
                let rest = self.eval_args(&args[1..], f, h)?;
                let val = self.call_builtin("select", rest, h)?;
                self.assign_to(&target, val, f, h)?;
                return Ok(Value::Void);
            }
            "st_vlload" => {
                if args.len() != 3 {
                    return Err(rc_err(3001, "st_vlload(): 3 arguments expected"));
                }
                let lname = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?.text()?,
                    _ => return Err(rc_err(3001, "st_vlload(): missing label name")),
                };
                let entries = h.value_label_entries(lname.trim());
                let vals: Vec<f64> = entries.iter().map(|(v, _)| *v).collect();
                let texts: Vec<String> = entries.into_iter().map(|(_, t)| t).collect();
                let vmat = if vals.is_empty() {
                    Mat { r: 0, c: 1, d: Vec::new() }
                } else {
                    Mat::col(vals)
                };
                let smat = if texts.is_empty() {
                    SMat { r: 0, c: 1, d: Vec::new() }
                } else {
                    SMat { r: texts.len(), c: 1, d: texts }
                };
                if let Sub::E(t1) = &args[1] {
                    let t1 = Self::lvalue_of(t1).unwrap_or(t1).clone();
                    self.assign_to(&t1, Value::Real(vmat), f, h)?;
                }
                if let Sub::E(t2) = &args[2] {
                    let t2 = Self::lvalue_of(t2).unwrap_or(t2).clone();
                    self.assign_to(&t2, Value::Str(smat), f, h)?;
                }
                return Ok(Value::Void);
            }
            "_editmissing" => {
                let Some(Sub::E(t)) = args.first() else {
                    return Err(rc_err(3001, "_editmissing(): invalid arguments"));
                };
                let t = Self::lvalue_of(t).unwrap_or(t);
                let rest = self.eval_args(&args[1..], f, h)?;
                let m = self.eval(t, f, h)?.into_mat()?;
                let to = rest.first().map(|v| v.num()).transpose()?.unwrap_or(MISSING);
                let out = Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&x| if super::value::is_miss(x) { to } else { x }).collect(),
                };
                self.assign_to(t, Value::Real(out), f, h)?;
                return Ok(Value::Void);
            }
            "_sort" => {
                let Some(Sub::E(t)) = args.first() else {
                    return Err(rc_err(3001, "_sort(): invalid arguments"));
                };
                let t = Self::lvalue_of(t).unwrap_or(t);
                let rest = self.eval_args(&args[1..], f, h)?;
                let cur = self.eval(t, f, h)?;
                let sorted = super::builtins::sort_value(&cur, rest.first())?;
                self.assign_to(t, sorted, f, h)?;
                return Ok(Value::Void);
            }
            "_diag" => {
                if args.len() != 2 {
                    return Err(rc_err(3001, "_diag() requires 2 arguments"));
                }
                let Sub::E(t) = &args[0] else {
                    return Err(rc_err(3001, "_diag(): invalid target"));
                };
                let t = Self::lvalue_of(t).unwrap_or(t).clone();
                let v_arg = match &args[1] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, "_diag(): invalid diagonal vector")),
                };
                let cur = self.eval(&t, f, h)?;
                let mut m = cur.mat()?.clone();
                let dv = v_arg.mat()?;
                let n = m.r.min(m.c);
                if dv.d.len() == 1 {
                    let val = dv.d[0];
                    for i in 0..n {
                        m.d[i * m.c + i] = val;
                    }
                } else if dv.d.len() == n {
                    for i in 0..n {
                        m.d[i * m.c + i] = dv.d[i];
                    }
                } else {
                    return Err(rc_err(3200, "_diag(): conformability error"));
                }
                self.assign_to(&t, Value::Real(m), f, h)?;
                return Ok(Value::Void);
            }
            "_collate" => {
                if args.len() < 2 {
                    return Err(rc_err(3001, "_collate() requires 2 arguments"));
                }
                let Sub::E(t) = &args[0] else {
                    return Err(rc_err(3001, "_collate(): invalid target"));
                };
                let t = Self::lvalue_of(t).unwrap_or(t).clone();
                let p_v = match &args[1] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, "_collate(): invalid permutation")),
                };
                let cur = self.eval(&t, f, h)?;
                let collated = super::builtins::collate_value(&cur, p_v.mat()?)?;
                self.assign_to(&t, collated, f, h)?;
                return Ok(Value::Void);
            }
            "swap" => {
                if let (Some(Sub::E(a)), Some(Sub::E(b))) = (args.first(), args.get(1)) {
                    let va = self.eval(a, f, h)?;
                    let vb = self.eval(b, f, h)?;
                    let la = Self::lvalue_of(a).unwrap_or(a).clone();
                    let lb = Self::lvalue_of(b).unwrap_or(b).clone();
                    self.assign_to(&la, vb, f, h)?;
                    self.assign_to(&lb, va, f, h)?;
                    return Ok(Value::Void);
                }
            }
            "pathsplit" => {
                if args.len() != 3 {
                    return Err(rc_err(3001, "pathsplit() requires 3 arguments"));
                }
                let raw = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?.text()?,
                    Sub::All => return Err(rc_err(3001, "pathsplit(): invalid path")),
                };
                // Strip trailing slashes unless the entire path is just root "/" or "\"
                let trimmed = if raw.len() > 1 {
                    raw.trim_end_matches(['/', '\\'])
                } else {
                    raw.as_str()
                };
                let (dir, file) = match trimmed.rfind(['/', '\\']) {
                    Some(0) => (trimmed[..1].to_string(), trimmed[1..].to_string()),
                    Some(pos) => (trimmed[..pos].to_string(), trimmed[pos + 1..].to_string()),
                    None => (String::new(), trimmed.to_string()),
                };
                if let Sub::E(de) = &args[1] {
                    if let Some(t) = Self::lvalue_of(de) {
                        let t = t.clone();
                        self.assign_to(&t, Value::string(dir), f, h)?;
                    }
                }
                if let Sub::E(fe) = &args[2] {
                    if let Some(t) = Self::lvalue_of(fe) {
                        let t = t.clone();
                        self.assign_to(&t, Value::string(file), f, h)?;
                    }
                }
                return Ok(Value::Void);
            }
            "args" if args.is_empty() => return Ok(Value::scalar(f.argc as f64)),
            "minindex" | "maxindex" => {
                if args.len() < 4 {
                    return Err(rc_err(3001, format!("{name}() requires 4 arguments")));
                }
                let vec_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, format!("{name}(): invalid vector"))),
                };
                let k_v = match &args[1] {
                    Sub::E(e) => self.eval(e, f, h)?.num()?,
                    Sub::All => 1.0,
                };
                let (idx_m, w_m) = super::builtins::minmax_index(&vec_v, k_v, name == "maxindex")?;
                if let Sub::E(ie) = &args[2] {
                    if let Some(t) = Self::lvalue_of(ie) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(idx_m), f, h)?;
                    }
                }
                if let Sub::E(we) = &args[3] {
                    if let Some(t) = Self::lvalue_of(we) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(w_m), f, h)?;
                    }
                }
                return Ok(Value::Void);
            }
            "qrd" => {
                if args.len() < 3 {
                    return Err(rc_err(3001, "qrd() requires 3 arguments"));
                }
                let a_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, "qrd(): invalid matrix")),
                };
                let (q, r) = super::builtins::qrd_decomp(a_v.mat()?)?;
                if let Sub::E(qe) = &args[1] {
                    if let Some(t) = Self::lvalue_of(qe) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(q), f, h)?;
                    }
                }
                if let Sub::E(re) = &args[2] {
                    if let Some(t) = Self::lvalue_of(re) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(r), f, h)?;
                    }
                }
                return Ok(Value::Void);
            }
            "hqrd" | "_hqrd" | "hqrdp" | "_hqrdp" => {
                let pivoted = name == "hqrdp" || name == "_hqrdp";
                let min_args = if pivoted { 4 } else { 3 };
                if args.len() < min_args {
                    return Err(rc_err(3001, format!("{name}() requires at least {min_args} arguments")));
                }
                let a_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, format!("{name}(): invalid matrix"))),
                };
                let (h_mat, tau, r_mat, p_vec) =
                    super::builtins::hqrd_decomp(a_v.mat()?, pivoted)?;
                if name.starts_with('_') {
                    // In-place: overwrite arg0 with H, assign tau -> arg1, R -> arg2, [p -> arg3]
                    if let Sub::E(ae) = &args[0] {
                        if let Some(t) = Self::lvalue_of(ae) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(h_mat), f, h)?;
                        }
                    }
                    if let Sub::E(te) = &args[1] {
                        if let Some(t) = Self::lvalue_of(te) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(tau), f, h)?;
                        }
                    }
                    if let Sub::E(re) = &args[2] {
                        if let Some(t) = Self::lvalue_of(re) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(r_mat), f, h)?;
                        }
                    }
                    if pivoted {
                        if let Sub::E(pe) = &args[3] {
                            if let Some(t) = Self::lvalue_of(pe) {
                                let t = t.clone();
                                self.assign_to(&t, Value::Real(p_vec), f, h)?;
                            }
                        }
                    }
                } else {
                    // Non-underscore: hqrd(A, H, tau, R) / hqrdp(A, H, tau, R, p)
                    if let Sub::E(he) = &args[1] {
                        if let Some(t) = Self::lvalue_of(he) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(h_mat), f, h)?;
                        }
                    }
                    if let Sub::E(te) = &args[2] {
                        if let Some(t) = Self::lvalue_of(te) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(tau), f, h)?;
                        }
                    }
                    if let Some(Sub::E(re)) = args.get(3) {
                        if let Some(t) = Self::lvalue_of(re) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(r_mat), f, h)?;
                        }
                    }
                    if pivoted {
                        if let Some(Sub::E(pe)) = args.get(4) {
                            if let Some(t) = Self::lvalue_of(pe) {
                                let t = t.clone();
                                self.assign_to(&t, Value::Real(p_vec), f, h)?;
                            }
                        }
                    }
                }
                return Ok(Value::Void);
            }
            "_solveupper" | "_solvelower" => {
                if args.len() < 2 || args.len() > 3 {
                    return Err(rc_err(3001, format!("{name}() requires 2 or 3 arguments")));
                }
                let a_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, format!("{name}(): invalid matrix"))),
                };
                let b_v = match &args[1] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, format!("{name}(): invalid rhs"))),
                };
                let tol = if let Some(Sub::E(te)) = args.get(2) {
                    self.eval(te, f, h)?
                        .mat()
                        .ok()
                        .and_then(|m| m.d.first().copied())
                } else {
                    None
                };
                let (x_mat, singular_cnt) = super::builtins::solve_triangular(
                    a_v.mat()?,
                    b_v.mat()?,
                    name == "_solveupper",
                    tol,
                )?;
                if let Sub::E(be) = &args[1] {
                    if let Some(t) = Self::lvalue_of(be) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(x_mat), f, h)?;
                    }
                }
                return Ok(Value::scalar(singular_cnt as f64));
            }
            "symeigensystem" | "_symeigensystem" | "eigensystem" | "_eigensystem" => {
                if args.len() < 3 {
                    return Err(rc_err(3001, format!("{name}() requires 3 arguments")));
                }
                let a_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, format!("{name}(): invalid matrix"))),
                };
                let (vecs, vals) = if name == "symeigensystem" || name == "_symeigensystem" {
                    super::builtins::symeigen_decomp(a_v.mat()?)?
                } else {
                    super::builtins::eigen_decomp(a_v.mat()?)?
                };
                if let Sub::E(xe) = &args[1] {
                    if let Some(t) = Self::lvalue_of(xe) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(vecs), f, h)?;
                    }
                }
                if let Sub::E(le) = &args[2] {
                    if let Some(t) = Self::lvalue_of(le) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(vals), f, h)?;
                    }
                }
                return Ok(Value::Void);
            }
            "_strtoreal" => {
                if args.len() != 2 {
                    return Err(rc_err(3001, "_strtoreal() requires 2 arguments"));
                }
                let s_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, "_strtoreal(): invalid argument")),
                };
                let sm = s_v.smat()?;
                let mut d = Vec::with_capacity(sm.d.len());
                let mut failed = 0usize;
                for item in &sm.d {
                    let t = item.trim();
                    if t == "." {
                        d.push(MISSING);
                    } else if let Ok(x) = t.parse::<f64>() {
                        if x.is_finite() {
                            d.push(x);
                        } else {
                            d.push(MISSING);
                            failed += 1;
                        }
                    } else {
                        d.push(MISSING);
                        failed += 1;
                    }
                }
                if let Sub::E(re) = &args[1] {
                    if let Some(t) = Self::lvalue_of(re) {
                        let t = t.clone();
                        self.assign_to(&t, Value::Real(Mat { r: sm.r, c: sm.c, d }), f, h)?;
                    }
                }
                return Ok(Value::scalar(failed as f64));
            }
            "svd" | "fullsvd" => {
                if args.len() < 4 {
                    return Err(rc_err(3001, format!("{name}() requires 4 arguments")));
                }
                let a_v = match &args[0] {
                    Sub::E(e) => self.eval(e, f, h)?,
                    Sub::All => return Err(rc_err(3001, format!("{name}(): invalid matrix"))),
                };
                let (u, s, vt) = if name == "fullsvd" {
                    super::builtins::fullsvd_decomp(a_v.mat()?)?
                } else {
                    super::builtins::svd_decomp(a_v.mat()?)?
                };
                for (arg, mat) in [(args.get(1), u), (args.get(2), s), (args.get(3), vt)] {
                    if let Some(Sub::E(e)) = arg {
                        if let Some(t) = Self::lvalue_of(e) {
                            let t = t.clone();
                            self.assign_to(&t, Value::Real(mat), f, h)?;
                        }
                    }
                }
                return Ok(Value::Void);
            }
            "fopen" | "_fopen" | "fclose" | "_fclose" | "fget" | "fread" | "fput" | "_fput"
            | "fwrite" | "_fwrite" | "fseek"
            | "regexm" | "regexs" | "regexr"
            | "ustrregexm" | "ustrregexs" | "ustrregexrf" | "ustrregexra"
            | "tokeninit" | "tokenget" | "tokenrest" | "tokengetall" | "tokenpchars" | "tokenwchars" | "tokenqchars"
            | "cvpermutesetup" | "cvpermute"
            | "findexternal" | "crexternal" | "rmexternal" => {
                let vals = self.eval_args(args, f, h)?;
                return self.call_stateful_builtin(name, vals, h);
            }
            _ => {}
        }
        // method of the current object's dynamic class (virtual dispatch), falling back to static class
        if allow_method {
            let (dyn_cn, obj_ns) = match &f.this {
                Some(o) => {
                    let b = o.borrow();
                    (Some(b.class.clone()), b.ado_ns.clone())
                }
                None => (f.class.clone(), self.current_ado_ns.clone()),
            };
            if let Some(cn) = dyn_cn {
                if let Some(def) = self.lookup_method(&cn, name, obj_ns.as_deref()) {
                    let this = f.this.clone();
                    return self.call_with_args(&def, args, this, f, h);
                }
            }
        }
        // user-defined function (prefer private function of the active .ado file)
        let user_def = self
            .current_ado_ns
            .as_deref()
            .and_then(|ns| self.ado_funcs.get(ns))
            .and_then(|m| m.get(name))
            .or_else(|| self.funcs.get(name))
            .cloned();
        if let Some(def) = user_def {
            return self.call_with_args(&def, args, None, f, h);
        }
        // class constructor: `C()`, `C(n)`, or `C(r, c)`
        if name == "AssociativeArray" || self.classes.contains_key(name) {
            if args.is_empty() {
                return self.instantiate(name, h);
            }
            let vals = self.eval_args(args, f, h)?;
            let (r, c) = match vals.len() {
                1 => {
                    let n = vals[0].num()?;
                    if n < 0.0 || super::value::is_miss(n) {
                        return Err(rc_err(3300, format!("{name}(): invalid matrix dimension")));
                    }
                    (1usize, n.trunc() as usize)
                }
                2 => {
                    let rv = vals[0].num()?;
                    let cv = vals[1].num()?;
                    if rv < 0.0 || cv < 0.0 || super::value::is_miss(rv) || super::value::is_miss(cv) {
                        return Err(rc_err(3300, format!("{name}(): invalid matrix dimension")));
                    }
                    (rv.trunc() as usize, cv.trunc() as usize)
                }
                _ => return Err(rc_err(3001, format!("{name}(): expected 0, 1, or 2 arguments"))),
            };
            let mut d = Vec::with_capacity(r * c);
            for _ in 0..(r * c) {
                d.push(self.instantiate(name, h)?);
            }
            return Ok(Value::PMat(super::value::PMat { r, c, d }));
        }
        let vals = self.eval_args(args, f, h)?;
        self.call_builtin(name, vals, h)
    }

    fn call_with_args(
        &mut self,
        def: &Rc<FuncDef>,
        args: &[Sub],
        this: Option<super::value::ObjRef>,
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        let mut vals = Vec::with_capacity(args.len());
        let mut arg_slots: Vec<Option<Rc<RefCell<Value>>>> = Vec::with_capacity(args.len());
        for a in args {
            match a {
                Sub::All => {
                    vals.push(Value::scalar(super::value::MISSING));
                    arg_slots.push(None);
                }
                Sub::E(Expr::Var(vname)) => {
                    let existing_slot = if !f.is_top_level {
                        f.locals.get(vname).cloned()
                    } else {
                        self.globals.get(vname).cloned()
                    };
                    if let Some(slot) = existing_slot {
                        vals.push(slot.borrow().clone());
                        arg_slots.push(Some(slot));
                    } else if f
                        .this
                        .as_ref()
                        .is_some_and(|o| o.borrow().fields.contains_key(vname))
                        || (vname == "this" && f.this.is_some())
                    {
                        vals.push(self.eval(&Expr::Var(vname.clone()), f, h)?);
                        arg_slots.push(None);
                    } else if let Some(slot) = self.globals.get(vname).cloned() {
                        vals.push(slot.borrow().clone());
                        arg_slots.push(Some(slot));
                    } else {
                        // Mata passes undeclared bare identifiers to user functions as
                        // uninitialized 0x0 out-parameters aliased to the caller's frame.
                        let slot = Rc::new(RefCell::new(Value::Real(super::value::Mat::empty())));
                        if f.is_top_level {
                            self.globals.insert(vname.clone(), Rc::clone(&slot));
                        } else {
                            f.locals.insert(vname.clone(), Rc::clone(&slot));
                        }
                        vals.push(Value::Real(super::value::Mat::empty()));
                        arg_slots.push(Some(slot));
                    }
                }
                Sub::E(Expr::Deref(ptr_e)) => {
                    let p = self.eval(ptr_e, f, h)?;
                    let unwrapped = match p {
                        Value::PMat(mut pm) if pm.d.len() == 1 => pm.d.remove(0),
                        other => other,
                    };
                    match unwrapped {
                        Value::Ptr(Some(slot)) => {
                            vals.push(slot.borrow().clone());
                            arg_slots.push(Some(slot));
                        }
                        Value::Ptr(None) => {
                            return Err(rc_err(3300, "dereference of NULL pointer"));
                        }
                        Value::Func(n) => {
                            vals.push(Value::Func(n));
                            arg_slots.push(None);
                        }
                        other => {
                            return Err(rc_err(
                                3250,
                                format!("pointer required, found {}", other.type_name()),
                            ));
                        }
                    }
                }
                Sub::E(e) => {
                    let v = self.eval(e, f, h)?;
                    let slot = if let Expr::Assign(t, _) = e {
                        if let Expr::Var(vname) = &**t {
                            if f.is_top_level {
                                self.globals.get(vname).cloned()
                            } else {
                                f.locals.get(vname).cloned()
                            }
                        } else {
                            None
                        }
                    } else {
                        None
                    };
                    vals.push(v);
                    arg_slots.push(slot);
                }
            }
        }
        // Track caller view bindings for bare-variable arguments so in-place
        // subscript writes (`IF[.,.] = ...`) inside the callee flush to Stata.
        let arg_views: Vec<Option<ViewBinding>> = args
            .iter()
            .map(|a| {
                if let Sub::E(Expr::Var(vname)) = a {
                    f.views
                        .get(vname)
                        .or_else(|| self.global_views.get(vname))
                        .cloned()
                } else {
                    None
                }
            })
            .collect();
        let (ret, finals, final_views) =
            self.call_user_full_with_views(def, vals, &arg_slots, &arg_views, this, h)?;
        // copy-out: aliased slots were already mutated in place; still sync view
        // bindings and copy-out non-slotted lvalues (e.g. object fields).
        for (i, a) in args.iter().enumerate() {
            if let (Sub::E(e), Some(fin)) = (a, finals.get(i)) {
                if let Some(lv) = Self::lvalue_of(e) {
                    if let Some(v) = fin {
                        let lv = lv.clone();
                        if let Expr::Var(ref vname) = lv {
                            if let Some(Some(vb)) = final_views.get(i) {
                                if arg_slots.get(i).and_then(|s| s.as_ref()).is_none() {
                                    self.write_var(vname, v.clone(), f);
                                }
                                if f.locals.contains_key(vname) && !f.is_top_level {
                                    f.views.insert(vname.clone(), vb.clone());
                                } else {
                                    self.global_views.insert(vname.clone(), vb.clone());
                                }
                                continue;
                            } else if arg_slots.get(i).and_then(|s| s.as_ref()).is_some() {
                                // If callee replaced a view variable with a non-view, clear view binding.
                                if arg_views.get(i).and_then(|v| v.as_ref()).is_some() {
                                    f.views.remove(vname);
                                    self.global_views.remove(vname);
                                }
                                continue;
                            }
                        }
                        if arg_slots.get(i).and_then(|s| s.as_ref()).is_some() {
                            continue;
                        }
                        self.assign_to(&lv, v.clone(), f, h)?;
                    }
                }
            }
        }
        Ok(ret)
    }

    pub(super) fn call_user(
        &mut self,
        def: &Rc<FuncDef>,
        vals: Vec<Value>,
        this: Option<super::value::ObjRef>,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        Ok(self.call_user_full(def, vals, this, h)?.0)
    }

    /// Returns the function value plus the final values of the parameters (for copy-out).
    pub(super) fn call_user_full(
        &mut self,
        def: &Rc<FuncDef>,
        vals: Vec<Value>,
        this: Option<super::value::ObjRef>,
        h: &mut dyn Host,
    ) -> Result<(Value, Vec<Option<Value>>), String> {
        let (ret, finals, _) = self.call_user_full_with_views(def, vals, &[], &[], this, h)?;
        Ok((ret, finals))
    }

    #[allow(clippy::type_complexity)]
    fn call_user_full_with_views(
        &mut self,
        def: &Rc<FuncDef>,
        vals: Vec<Value>,
        arg_slots: &[Option<Rc<RefCell<Value>>>],
        arg_views: &[Option<ViewBinding>],
        this: Option<super::value::ObjRef>,
        h: &mut dyn Host,
    ) -> Result<(Value, Vec<Option<Value>>, Vec<Option<ViewBinding>>), String> {
        let required = def.params.iter().filter(|p| !p.optional).count();
        if vals.len() < required || vals.len() > def.params.len() {
            return Err(rc_err(
                3001,
                format!(
                    "{}(): {} arguments passed, {} to {} expected",
                    def.name,
                    vals.len(),
                    required,
                    def.params.len()
                ),
            ));
        }
        if self.depth > 400 {
            return Err(rc_err(3900, "Mata: recursion too deep"));
        }
        let mut frame = Frame::new();
        frame.argc = vals.len();
        frame.class = def.class.clone().or_else(|| {
            this.as_ref().map(|o| o.borrow().class.clone())
        });
        frame.this = this;
        let n_in = vals.len();
        for (i, p) in def.params.iter().enumerate() {
            if i < n_in {
                let slot = arg_slots
                    .get(i)
                    .and_then(|s| s.as_ref())
                    .map(Rc::clone)
                    .unwrap_or_else(|| Rc::new(RefCell::new(vals[i].clone())));
                frame.locals.insert(p.name.clone(), slot);
                if let Some(Some(vb)) = arg_views.get(i) {
                    frame.views.insert(p.name.clone(), vb.clone());
                }
            } else {
                let is_field = frame
                    .this
                    .as_ref()
                    .is_some_and(|o| o.borrow().fields.contains_key(&p.name));
                if !is_field {
                    frame.locals.insert(
                        p.name.clone(),
                        Rc::new(RefCell::new(default_value(&p.spec))),
                    );
                }
            }
        }
        self.depth += 1;
        let flow = self.exec_stmt(&def.body, &mut frame, h);
        self.depth -= 1;
        let ret = match flow? {
            Flow::Return(v) => v,
            _ => Value::Void,
        };
        let mut finals = Vec::with_capacity(def.params.len());
        let mut final_views = Vec::with_capacity(def.params.len());
        for (i, p) in def.params.iter().enumerate() {
            if i < n_in {
                finals.push(frame.locals.remove(&p.name).map(|s| s.borrow().clone()));
                final_views.push(frame.views.remove(&p.name));
            } else {
                finals.push(None);
                final_views.push(None);
            }
        }
        Ok((ret, finals, final_views))
    }

    pub(crate) fn call_function_value(
        &mut self,
        name: &str,
        vals: Vec<Value>,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        let (ret, _) = self.call_named(name, vals, h)?;
        Ok(ret)
    }

    /// Call a function by name with already-evaluated arguments (used for `moptimize`
    /// evaluators). Returns the result and the final parameter values.
    pub(super) fn call_named(
        &mut self,
        name: &str,
        vals: Vec<Value>,
        h: &mut dyn Host,
    ) -> Result<(Value, Vec<Option<Value>>), String> {
        let def = self
            .funcs
            .get(name)
            .cloned()
            .ok_or_else(|| rc_err(3499, format!("{name}(): function not found")))?;
        self.call_user_full(&def, vals, None, h)
    }

    fn call_stateful_builtin(
        &mut self,
        name: &str,
        v: Vec<Value>,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        use std::io::{BufRead, BufReader, Seek, SeekFrom, Write};
        match name {
            "fopen" | "_fopen" => {
                let raw = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing path")))?.text()?;
                let mode = v.get(1).ok_or_else(|| rc_err(3001, format!("{name}(): missing mode")))?.text()?;
                let path = match h.resolve_path(&raw) {
                    Ok(p) => p,
                    Err(e) => {
                        if name == "_fopen" {
                            return Ok(Value::scalar(-601.0));
                        }
                        return Err(e);
                    }
                };
                let mut opts = std::fs::OpenOptions::new();
                match mode.trim() {
                    "r" => { opts.read(true); }
                    "w" => { opts.write(true).create(true).truncate(true); }
                    "a" => { opts.write(true).create(true).append(true); }
                    "rw" | "wr" => { opts.read(true).write(true).create(true); }
                    other => {
                        if name == "_fopen" {
                            return Ok(Value::scalar(-601.0));
                        }
                        return Err(rc_err(601, format!("{name}(): unsupported mode '{other}'")));
                    }
                }
                let file = match opts.open(&path) {
                    Ok(f) => f,
                    Err(e) => {
                        if name == "_fopen" {
                            return Ok(Value::scalar(-601.0));
                        }
                        return Err(rc_err(601, format!("{name}({raw}): {e}")));
                    }
                };
                let fh = self.next_fh;
                self.next_fh += 1;
                self.open_files.insert(fh, file);
                Ok(Value::scalar(fh as f64))
            }
            "fclose" | "_fclose" => {
                let fh = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing handle")))?.num()? as i64;
                let removed = self.open_files.remove(&fh).is_some();
                if name == "_fclose" {
                    Ok(Value::scalar(if removed { 0.0 } else { -601.0 }))
                } else {
                    Ok(Value::Void)
                }
            }
            "fget" => {
                let fh = v.first().ok_or_else(|| rc_err(3001, "fget(): missing handle"))?.num()? as i64;
                let file = self
                    .open_files
                    .get_mut(&fh)
                    .ok_or_else(|| rc_err(601, "fget(): file handle not open"))?;
                let pos = file.stream_position().unwrap_or(0);
                let mut reader = BufReader::new(&*file);
                let mut line = String::new();
                let n = reader.read_line(&mut line).map_err(|e| rc_err(692, format!("fget(): {e}")))?;
                // Keep underlying file offset exact for subsequent fget/fseek calls.
                let _ = file.seek(SeekFrom::Start(pos + n as u64));
                if n == 0 {
                    return Ok(Value::Str(SMat::empty()));
                }
                while line.ends_with('\n') || line.ends_with('\r') {
                    line.pop();
                }
                Ok(Value::string(line))
            }
            "fread" => {
                use std::io::Read;
                let fh = v.first().ok_or_else(|| rc_err(3001, "fread(): missing handle"))?.num()? as i64;
                let len = v.get(1).ok_or_else(|| rc_err(3001, "fread(): missing length"))?.num()?.max(0.0) as usize;
                let file = self
                    .open_files
                    .get_mut(&fh)
                    .ok_or_else(|| rc_err(601, "fread(): file handle not open"))?;
                let mut buf = vec![0u8; len];
                let n = file.read(&mut buf).map_err(|e| rc_err(692, format!("fread(): {e}")))?;
                if n == 0 {
                    return Ok(Value::Str(SMat::empty()));
                }
                buf.truncate(n);
                Ok(Value::string(super::builtins::mata_bytes_to_str(&buf)))
            }
            "fput" | "_fput" => {
                let fh = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing handle")))?.num()? as i64;
                let s = v.get(1).ok_or_else(|| rc_err(3001, format!("{name}(): missing text")))?.text()?;
                let Some(file) = self.open_files.get_mut(&fh) else {
                    if name == "_fput" {
                        return Ok(Value::scalar(-601.0));
                    }
                    return Err(rc_err(601, "fput(): file handle not open"));
                };
                let mut bytes = super::builtins::mata_str_to_bytes(&s);
                bytes.push(b'\n');
                match file.write_all(&bytes) {
                    Ok(()) => {
                        if name == "_fput" {
                            Ok(Value::scalar(0.0))
                        } else {
                            Ok(Value::Void)
                        }
                    }
                    Err(e) => {
                        if name == "_fput" {
                            Ok(Value::scalar(-693.0))
                        } else {
                            Err(rc_err(693, format!("fput(): {e}")))
                        }
                    }
                }
            }
            "fwrite" | "_fwrite" => {
                let fh = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing handle")))?.num()? as i64;
                let s = v.get(1).ok_or_else(|| rc_err(3001, format!("{name}(): missing text")))?.text()?;
                let Some(file) = self.open_files.get_mut(&fh) else {
                    if name == "_fwrite" {
                        return Ok(Value::scalar(-601.0));
                    }
                    return Err(rc_err(601, "fwrite(): file handle not open"));
                };
                let bytes = super::builtins::mata_str_to_bytes(&s);
                match file.write_all(&bytes) {
                    Ok(()) => {
                        if name == "_fwrite" {
                            Ok(Value::scalar(0.0))
                        } else {
                            Ok(Value::Void)
                        }
                    }
                    Err(e) => {
                        if name == "_fwrite" {
                            Ok(Value::scalar(-693.0))
                        } else {
                            Err(rc_err(693, format!("fwrite(): {e}")))
                        }
                    }
                }
            }
            "fseek" => {
                let fh = v.first().ok_or_else(|| rc_err(3001, "fseek(): missing handle"))?.num()? as i64;
                let off = v.get(1).ok_or_else(|| rc_err(3001, "fseek(): missing offset"))?.num()? as i64;
                let whence = v.get(2).ok_or_else(|| rc_err(3001, "fseek(): missing whence"))?.num()? as i32;
                let file = self
                    .open_files
                    .get_mut(&fh)
                    .ok_or_else(|| rc_err(601, "fseek(): file handle not open"))?;
                let pos = match whence {
                    -1 => SeekFrom::Start(off.max(0) as u64),
                    0 => SeekFrom::Current(off),
                    1 => SeekFrom::End(off),
                    _ => return Err(rc_err(198, "fseek(): whence must be -1, 0, or 1")),
                };
                file.seek(pos).map_err(|e| rc_err(692, format!("fseek(): {e}")))?;
                Ok(Value::Void)
            }
            "regexm" | "ustrregexm" => {
                let sm = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing string")))?.smat()?;
                let pat = v.get(1).ok_or_else(|| rc_err(3001, format!("{name}(): missing pattern")))?.text()?;
                let noc = v.get(2).and_then(|x| x.num().ok()).is_some_and(|n| n != 0.0);
                let mut d = Vec::with_capacity(sm.d.len());
                self.regex_caps.clear();
                for s in &sm.d {
                    let matched = crate::expression::regex_match_with_lookaround(s, &pat, noc)
                        .map_err(|e| rc_err(198, format!("{name}(): {e}")))?;
                    if let Some(caps) = matched {
                        self.regex_caps = caps;
                        d.push(1.0);
                    } else {
                        d.push(0.0);
                    }
                }
                Ok(Value::Real(Mat { r: sm.r, c: sm.c, d }))
            }
            "regexs" | "ustrregexs" => {
                let i = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing index")))?.num()? as usize;
                Ok(Value::string(self.regex_caps.get(i).cloned().unwrap_or_default()))
            }
            "regexr" | "ustrregexrf" | "ustrregexra" => {
                let sm = v.first().ok_or_else(|| rc_err(3001, format!("{name}(): missing string")))?.smat()?;
                let pat = v.get(1).ok_or_else(|| rc_err(3001, format!("{name}(): missing pattern")))?.text()?;
                let rep = v.get(2).ok_or_else(|| rc_err(3001, format!("{name}(): missing replacement")))?.text()?;
                let noc = v.get(3).and_then(|x| x.num().ok()).is_some_and(|n| n != 0.0);
                let all = name == "ustrregexra";
                let mut d = Vec::with_capacity(sm.d.len());
                for s in &sm.d {
                    let replaced = crate::expression::regex_replace_with_lookaround(s, &pat, &rep, all, noc)
                        .map_err(|e| rc_err(198, format!("{name}(): {e}")))?;
                    d.push(replaced);
                }
                Ok(Value::Str(SMat { r: sm.r, c: sm.c, d }))
            }
            "cvpermutesetup" => {
                if v.is_empty() || v.len() > 2 {
                    return Err(rc_err(3001, "cvpermutesetup(): 1 or 2 arguments expected"));
                }
                let unique = if v.len() == 2 {
                    v[1].num().unwrap_or(1.0) != 0.0
                } else {
                    true
                };
                let state = match &v[0] {
                    Value::Real(m) => {
                        let mut items = m.d.clone();
                        if unique {
                            items.sort_by(|a, b| a.total_cmp(b));
                        }
                        CvPermuteState::Real { items, first: true, done: false }
                    }
                    Value::Str(s) => {
                        let mut items = s.d.clone();
                        if unique {
                            items.sort();
                        }
                        CvPermuteState::Str { items, first: true, done: false }
                    }
                    _ => return Err(rc_err(3250, "cvpermutesetup(): real or string vector expected")),
                };
                self.next_cvp += 1;
                let id = self.next_cvp;
                self.cvpermutes.insert(id, state);
                Ok(Value::scalar(id as f64))
            }
            "cvpermute" => {
                if v.len() != 1 {
                    return Err(rc_err(3001, "cvpermute(): 1 argument expected"));
                }
                let id = v[0].num()? as i64;
                let Some(state) = self.cvpermutes.get_mut(&id) else {
                    return Err(rc_err(3300, "cvpermute(): invalid setup handle"));
                };
                match state {
                    CvPermuteState::Real { items, first, done } => {
                        if *done {
                            return Ok(Value::Real(Mat { r: 0, c: 1, d: Vec::new() }));
                        }
                        if *first {
                            *first = false;
                            return Ok(Value::Real(Mat { r: items.len(), c: 1, d: items.clone() }));
                        }
                        if next_lex_perm_f64(items) {
                            Ok(Value::Real(Mat { r: items.len(), c: 1, d: items.clone() }))
                        } else {
                            *done = true;
                            Ok(Value::Real(Mat { r: 0, c: 1, d: Vec::new() }))
                        }
                    }
                    CvPermuteState::Str { items, first, done } => {
                        if *done {
                            return Ok(Value::Str(SMat { r: 0, c: 1, d: Vec::new() }));
                        }
                        if *first {
                            *first = false;
                            return Ok(Value::Str(SMat { r: items.len(), c: 1, d: items.clone() }));
                        }
                        if next_lex_perm_str(items) {
                            Ok(Value::Str(SMat { r: items.len(), c: 1, d: items.clone() }))
                        } else {
                            *done = true;
                            Ok(Value::Str(SMat { r: 0, c: 1, d: Vec::new() }))
                        }
                    }
                }
            }
            "tokeninit" => {
                let mut st = TokenState::new();
                if let Some(wc) = v.first() {
                    if let Ok(m) = wc.smat() {
                        // In Stata [M-5] tokeninit(), explicit "" disables whitespace splitting.
                        st.wchars = m.d.iter().filter(|s| !s.is_empty()).cloned().collect();
                    }
                }
                if let Some(pc) = v.get(1) {
                    if let Ok(m) = pc.smat() {
                        st.pchars = m.d.iter().filter(|s| !s.is_empty()).cloned().collect();
                    }
                }
                if let Some(qc) = v.get(2) {
                    if let Ok(m) = qc.smat() {
                        st.qchars = m
                            .d
                            .iter()
                            .filter(|s| !s.is_empty())
                            .map(|s| {
                                if let Some((l, r)) = s.split_once(' ') {
                                    (l.to_string(), r.to_string())
                                } else if s.chars().count() == 2 {
                                    let mut cs = s.chars();
                                    (
                                        cs.next().unwrap().to_string(),
                                        cs.next().unwrap().to_string(),
                                    )
                                } else {
                                    (s.clone(), s.clone())
                                }
                            })
                            .collect();
                    }
                }
                let id = self.next_th + 1;
                self.next_th = id;
                self.tokenizers.insert(id, st);
                Ok(Value::scalar(id as f64))
            }
            "tokenget" => {
                let id = v.first().ok_or_else(|| rc_err(3001, "tokenget(): missing handle"))?.num()? as i64;
                let st = self.tokenizers.get_mut(&id).ok_or_else(|| rc_err(3300, "tokenget(): invalid handle"))?;
                Ok(Value::string(st.next_token()))
            }
            "tokenrest" => {
                let id = v.first().ok_or_else(|| rc_err(3001, "tokenrest(): missing handle"))?.num()? as i64;
                let st = self.tokenizers.get(&id).ok_or_else(|| rc_err(3300, "tokenrest(): invalid handle"))?;
                Ok(Value::string(st.rest()))
            }
            "tokengetall" => {
                let id = v.first().ok_or_else(|| rc_err(3001, "tokengetall(): missing handle"))?.num()? as i64;
                let st = self.tokenizers.get_mut(&id).ok_or_else(|| rc_err(3300, "tokengetall(): invalid handle"))?;
                let mut toks = Vec::new();
                loop {
                    let t = st.next_token();
                    if t.is_empty() {
                        break;
                    }
                    toks.push(t);
                }
                Ok(Value::Str(SMat::row(toks)))
            }
            "tokenpchars" => {
                let id = v.first().ok_or_else(|| rc_err(3001, "tokenpchars(): missing handle"))?.num()? as i64;
                let st = self.tokenizers.get_mut(&id).ok_or_else(|| rc_err(3300, "tokenpchars(): invalid handle"))?;
                if let Some(val) = v.get(1) {
                    st.pchars = val.smat()?.d.iter().filter(|s| !s.is_empty()).cloned().collect();
                    Ok(Value::Void)
                } else {
                    Ok(Value::Str(SMat::row(st.pchars.clone())))
                }
            }
            "tokenwchars" => {
                let id = v.first().ok_or_else(|| rc_err(3001, "tokenwchars(): missing handle"))?.num()? as i64;
                let st = self.tokenizers.get_mut(&id).ok_or_else(|| rc_err(3300, "tokenwchars(): invalid handle"))?;
                if let Some(val) = v.get(1) {
                    st.wchars = val.smat()?.d.iter().filter(|s| !s.is_empty()).cloned().collect();
                    Ok(Value::Void)
                } else {
                    Ok(Value::Str(SMat::row(st.wchars.clone())))
                }
            }
            "tokenqchars" => {
                let id = v.first().ok_or_else(|| rc_err(3001, "tokenqchars(): missing handle"))?.num()? as i64;
                let st = self.tokenizers.get_mut(&id).ok_or_else(|| rc_err(3300, "tokenqchars(): invalid handle"))?;
                if let Some(val) = v.get(1) {
                    let mut pairs = Vec::new();
                    for s in &val.smat()?.d {
                        if s.is_empty() {
                            continue;
                        }
                        if let Some((l, r)) = s.split_once(' ') {
                            pairs.push((l.to_string(), r.to_string()));
                        } else if s.len() == 2 {
                            pairs.push((s[..1].to_string(), s[1..].to_string()));
                        } else {
                            pairs.push((s.clone(), s.clone()));
                        }
                    }
                    st.qchars = pairs;
                    Ok(Value::Void)
                } else {
                    let out: Vec<String> = st
                        .qchars
                        .iter()
                        .map(|(l, r)| format!("{l}{r}"))
                        .collect();
                    Ok(Value::Str(SMat::row(out)))
                }
            }
            "findexternal" => {
                let n = v.first().ok_or_else(|| rc_err(3001, "findexternal(): missing name"))?.text()?;
                if let Some(fname) = n.strip_suffix("()") {
                    let fname = fname.trim();
                    return Ok(if self.has_function(fname) {
                        Value::Func(fname.to_string())
                    } else {
                        Value::Ptr(None)
                    });
                }
                Ok(match self.globals.get(&n) {
                    Some(slot) => Value::Ptr(Some(Rc::clone(slot))),
                    None => Value::Ptr(None),
                })
            }
            "crexternal" => {
                let n = v.first().ok_or_else(|| rc_err(3001, "crexternal(): missing name"))?.text()?;
                let slot = self
                    .globals
                    .entry(n)
                    .or_insert_with(|| Rc::new(RefCell::new(Value::Real(Mat::empty()))));
                Ok(Value::Ptr(Some(Rc::clone(slot))))
            }
            "rmexternal" => {
                let n = v.first().ok_or_else(|| rc_err(3001, "rmexternal(): missing name"))?.text()?;
                self.globals.remove(&n);
                Ok(Value::Void)
            }
            _ => unreachable!(),
        }
    }

    fn st_view_call(
        &mut self,
        args: &[Sub],
        f: &mut Frame,
        h: &mut dyn Host,
        is_str: bool,
    ) -> Result<Value, String> {
        let fn_name = if is_str { "st_sview" } else { "st_view" };
        let Some(Sub::E(target)) = args.first() else {
            return Err(rc_err(3001, format!("{fn_name}(): invalid arguments")));
        };
        let target = Self::lvalue_of(target).unwrap_or(target).clone();
        let target = &target;
        let rest = self.eval_args(&args[1..], f, h)?;
        if rest.len() < 2 {
            return Err(rc_err(3001, format!("{fn_name}(): too few arguments")));
        }
        let (rows, vars, select) =
            super::stata_if::view_binding_args(h, &rest[0], &rest[1], rest.get(2))?;
        let val = if is_str {
            Value::Str(h.st_sdata(rows.as_deref(), &vars, select.as_deref())?)
        } else {
            Value::Real(h.st_data(rows.as_deref(), &vars, select.as_deref())?)
        };
        self.assign_to(target, val, f, h)?;
        if let Expr::Var(vname) = target {
            let vb = ViewBinding { rows, vars, select, is_str };
            if f.locals.contains_key(vname) && !f.is_top_level {
                f.views.insert(vname.clone(), vb);
            } else {
                self.global_views.insert(vname.clone(), vb);
            }
        }
        Ok(Value::Void)
    }

    fn st_subview_call(
        &mut self,
        args: &[Sub],
        f: &mut Frame,
        h: &mut dyn Host,
    ) -> Result<Value, String> {
        if args.len() != 4 {
            return Err(rc_err(3001, "st_subview(): 4 arguments expected"));
        }
        let Some(Sub::E(target)) = args.first() else {
            return Err(rc_err(3001, "st_subview(): invalid target"));
        };
        let target = Self::lvalue_of(target).unwrap_or(target).clone();
        let src_vname = match args.get(1) {
            Some(Sub::E(Expr::Var(s))) => Some(s.clone()),
            _ => None,
        };
        let rest = self.eval_args(&args[1..], f, h)?;
        let src_val = &rest[0];
        let row_spec = &rest[1];
        let col_spec = &rest[2];
        let (nr, nc) = match src_val {
            Value::Real(m) => (m.r, m.c),
            Value::Str(m) => (m.r, m.c),
            _ => return Err(rc_err(3250, "st_subview(): matrix or view expected")),
        };
        // Resolve 0-based row indices from Mata `[M-5] st_subview` spec:
        // `.` -> all rows; `1 x 2` row vector `(r1, r2)` -> range; otherwise vector of 1-based indices.
        let r_idx: Vec<usize> = {
            let rm = row_spec.mat()?;
            if rm.d.is_empty() {
                Vec::new()
            } else if rm.r == 1 && rm.c == 1 && super::value::is_miss(rm.d[0]) {
                (0..nr).collect()
            } else if rm.r == 1 && rm.c == 2 {
                let r1 = if super::value::is_miss(rm.d[0]) {
                    1usize
                } else {
                    (rm.d[0].trunc() as isize).max(1) as usize
                };
                let r2 = if super::value::is_miss(rm.d[1]) {
                    nr
                } else {
                    (rm.d[1].trunc() as isize).min(nr as isize).max(0) as usize
                };
                if r1 > r2 || nr == 0 {
                    Vec::new()
                } else {
                    ((r1 - 1)..r2).collect()
                }
            } else {
                let mut out = Vec::with_capacity(rm.d.len());
                for &x in &rm.d {
                    if super::value::is_miss(x) {
                        continue;
                    }
                    let idx = x.trunc() as isize;
                    if idx < 1 || (idx as usize) > nr {
                        return Err(rc_err(3301, "st_subview(): subscript invalid"));
                    }
                    out.push((idx - 1) as usize);
                }
                out
            }
        };
        // Resolve 0-based col indices:
        // `.` -> all cols; `2 x 1` col vector `(c1 \ c2)` -> range; otherwise vector of 1-based indices.
        let c_idx: Vec<usize> = {
            let cm = col_spec.mat()?;
            if cm.d.is_empty() {
                Vec::new()
            } else if cm.r == 1 && cm.c == 1 && super::value::is_miss(cm.d[0]) {
                (0..nc).collect()
            } else if cm.r == 2 && cm.c == 1 {
                let c1 = if super::value::is_miss(cm.d[0]) {
                    1usize
                } else {
                    (cm.d[0].trunc() as isize).max(1) as usize
                };
                let c2 = if super::value::is_miss(cm.d[1]) {
                    nc
                } else {
                    (cm.d[1].trunc() as isize).min(nc as isize).max(0) as usize
                };
                if c1 > c2 || nc == 0 {
                    Vec::new()
                } else {
                    ((c1 - 1)..c2).collect()
                }
            } else {
                let mut out = Vec::with_capacity(cm.d.len());
                for &x in &cm.d {
                    if super::value::is_miss(x) {
                        continue;
                    }
                    let idx = x.trunc() as isize;
                    if idx < 1 || (idx as usize) > nc {
                        return Err(rc_err(3301, "st_subview(): subscript invalid"));
                    }
                    out.push((idx - 1) as usize);
                }
                out
            }
        };
        let sub_val = match src_val {
            Value::Real(m) => {
                let mut d = Vec::with_capacity(r_idx.len() * c_idx.len());
                for &ri in &r_idx {
                    for &ci in &c_idx {
                        d.push(m.d[ri * m.c + ci]);
                    }
                }
                Value::Real(Mat {
                    r: r_idx.len(),
                    c: c_idx.len(),
                    d,
                })
            }
            Value::Str(m) => {
                let mut d = Vec::with_capacity(r_idx.len() * c_idx.len());
                for &ri in &r_idx {
                    for &ci in &c_idx {
                        d.push(m.d[ri * m.c + ci].clone());
                    }
                }
                Value::Str(SMat {
                    r: r_idx.len(),
                    c: c_idx.len(),
                    d,
                })
            }
            _ => unreachable!(),
        };
        // Propagate live ViewBinding when the source is itself a live view.
        let src_vb = src_vname.as_ref().and_then(|sn| {
            f.views
                .get(sn)
                .or_else(|| self.global_views.get(sn))
                .cloned()
        });
        self.assign_to(&target, sub_val, f, h)?;
        if let (Expr::Var(vname), Some(vb)) = (&target, src_vb) {
            // Map subview row indices onto the source view's underlying observation indices.
            let mapped_vars: Vec<String> = c_idx
                .iter()
                .filter_map(|&ci| vb.vars.get(ci).cloned())
                .collect();
            let base_rows: Vec<usize> = if let Some(ref rs) = vb.rows {
                rs.clone()
            } else {
                (0..nr).collect()
            };
            let mapped_rows: Vec<usize> = r_idx
                .iter()
                .filter_map(|&ri| base_rows.get(ri).copied())
                .collect();
            let new_vb = ViewBinding {
                rows: Some(mapped_rows),
                vars: mapped_vars,
                select: vb.select.clone(),
                is_str: vb.is_str,
            };
            if f.locals.contains_key(vname) && !f.is_top_level {
                f.views.insert(vname.clone(), new_vb);
            } else {
                self.global_views.insert(vname.clone(), new_vb);
            }
        }
        Ok(Value::Void)
    }
}

fn annotate(err: String, line: usize) -> String {
    let (msg, code) = crate::errors::split_rc(&err);
    if msg.contains("[mata line") {
        err
    } else {
        let tagged = format!("{msg} [mata line {line}]");
        match code {
            Some(c) => crate::errors::rc_err(c, tagged),
            None => tagged,
        }
    }
}

pub fn fmt_num(x: f64) -> String {
    if super::value::is_miss(x) {
        return super::value::miss_str(x);
    }
    if x == 0.0 {
        return "0".to_string();
    }
    if x == x.trunc() && x.abs() < 1e15 {
        return format!("{}", x as i64);
    }
    let s = format!("{x:.7}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s.is_empty() || s == "-0" { "0".to_string() } else { s.to_string() }
}

pub fn print_value(v: &Value) {
    match v {
        Value::Void => {}
        Value::Str(m) => {
            if m.d.len() == 1 {
                println!("  {}", m.d[0]);
            } else {
                for i in 0..m.r {
                    println!("  {}", m.d[i * m.c..(i + 1) * m.c].join("  "));
                }
            }
        }
        Value::Real(m) => {
            if m.d.len() == 1 {
                println!("  {}", fmt_num(m.d[0]));
            } else {
                for i in 0..m.r {
                    let row: Vec<String> = (0..m.c).map(|j| format!("{:>10}", fmt_num(m.at(i, j)))).collect();
                    println!("  {}", row.join(" "));
                }
            }
        }
        Value::Complex(m) => {
            let fc = |(re, im): (f64, f64)| format!("{}{}{}i", fmt_num(re), if im < 0.0 { "-" } else { "+" }, fmt_num(im.abs()));
            for i in 0..m.r {
                let row: Vec<String> = (0..m.c).map(|j| fc(m.d[i * m.c + j])).collect();
                println!("  {}", row.join("  "));
            }
        }
        Value::Func(n) => println!("  &{n}()"),
        Value::Ptr(None) => println!("  NULL"),
        Value::Ptr(Some(_)) => println!("  <pointer>"),
        Value::PMat(m) => println!("  <pointer matrix {}x{}>", m.r, m.c),
        Value::Assoc(a) => println!("  <asarray {} entries>", a.borrow().map.len()),
        Value::Obj(o) => println!("  <class {}>", o.borrow().class),
        Value::Opt(_) => println!("  <moptimize object>"),
    }
}

#[cfg(test)]
mod fmt_num_tests {
    #[test]
    fn formats_rounded_negative_zero_as_zero() {
        assert_eq!(super::fmt_num(-1e-12), "0");
        assert_eq!(super::fmt_num(-0.0), "0");
        assert_eq!(super::fmt_num(-0.0000001), "-0.0000001");
        assert_eq!(super::fmt_num(-0.25), "-0.25");
        assert_eq!(super::fmt_num(1e-12), "0");
    }
}
