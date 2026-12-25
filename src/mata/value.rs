//! Mata value model: real/string matrices, function pointers, class instances and
//! `moptimize` problem handles.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

/// Stata's system missing value `.` (2^1023). Extended missings `.a`..`.z` are
/// `MISSING + code * 2^40` as raw bit patterns, exactly as in Stata.
pub const MISSING: f64 = f64::from_bits(0x7fe0_0000_0000_0000);

pub fn is_miss(x: f64) -> bool {
    x.is_nan() || x >= MISSING
}

pub fn ext_missing(code: u8) -> f64 {
    f64::from_bits(0x7fe0_0000_0000_0000u64 + ((code as u64) << 40))
}

/// Format a Stata missing value (`.` or `.a`..`.z`) from its IEEE-754 bit pattern.
pub fn miss_str(x: f64) -> String {
    if !x.is_nan() && x >= MISSING {
        let code = ((x.to_bits().wrapping_sub(0x7fe0_0000_0000_0000)) >> 40) as u8;
        if (1..=26).contains(&code) {
            return format!(".{}", (b'a' + code - 1) as char);
        }
    }
    ".".to_string()
}

/// Normalise an arithmetic result: NaN/inf/overflow become `.`.
#[inline]
pub fn fix(x: f64) -> f64 {
    if x.is_nan() || x.is_infinite() || x.abs() >= MISSING {
        MISSING
    } else {
        x
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Mat {
    pub r: usize,
    pub c: usize,
    /// Row-major data.
    pub d: Vec<f64>,
}

impl Mat {
    pub fn scalar(x: f64) -> Self {
        Self { r: 1, c: 1, d: vec![x] }
    }
    pub fn empty() -> Self {
        Self { r: 0, c: 0, d: Vec::new() }
    }
    pub fn filled(r: usize, c: usize, v: f64) -> Self {
        Self { r, c, d: vec![v; r * c] }
    }
    pub fn col(v: Vec<f64>) -> Self {
        Self { r: v.len(), c: 1, d: v }
    }
    pub fn row(v: Vec<f64>) -> Self {
        Self { r: 1, c: v.len(), d: v }
    }
    pub fn is_scalar(&self) -> bool {
        self.r == 1 && self.c == 1
    }
    #[inline]
    pub fn at(&self, i: usize, j: usize) -> f64 {
        self.d[i * self.c + j]
    }
    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        let c = self.c;
        self.d[i * c + j] = v;
    }
    pub fn t(&self) -> Mat {
        let mut out = vec![0.0; self.d.len()];
        for i in 0..self.r {
            for j in 0..self.c {
                out[j * self.r + i] = self.d[i * self.c + j];
            }
        }
        Mat { r: self.c, c: self.r, d: out }
    }
    pub fn col_vec(&self, j: usize) -> Vec<f64> {
        (0..self.r).map(|i| self.at(i, j)).collect()
    }
    pub fn row_vec(&self, i: usize) -> &[f64] {
        &self.d[i * self.c..(i + 1) * self.c]
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct CMat {
    pub r: usize,
    pub c: usize,
    /// Row-major `(re, im)` pairs.
    pub d: Vec<(f64, f64)>,
}

impl CMat {
    pub fn scalar(re: f64, im: f64) -> Self {
        Self { r: 1, c: 1, d: vec![(re, im)] }
    }
    pub fn from_real(m: &Mat) -> Self {
        Self { r: m.r, c: m.c, d: m.d.iter().map(|&x| (x, 0.0)).collect() }
    }
    pub fn t_conj(&self) -> CMat {
        let mut out = vec![(0.0, 0.0); self.d.len()];
        for i in 0..self.r {
            for j in 0..self.c {
                let (re, im) = self.d[i * self.c + j];
                out[j * self.r + i] = (re, -im);
            }
        }
        CMat { r: self.c, c: self.r, d: out }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct SMat {
    pub r: usize,
    pub c: usize,
    pub d: Vec<String>,
}

impl SMat {
    pub fn scalar(s: impl Into<String>) -> Self {
        Self { r: 1, c: 1, d: vec![s.into()] }
    }
    pub fn empty() -> Self {
        Self { r: 0, c: 0, d: Vec::new() }
    }
    pub fn row(v: Vec<String>) -> Self {
        Self { r: 1, c: v.len(), d: v }
    }
    pub fn t(&self) -> SMat {
        let mut out = vec![String::new(); self.d.len()];
        for i in 0..self.r {
            for j in 0..self.c {
                out[j * self.r + i] = self.d[i * self.c + j].clone();
            }
        }
        SMat { r: self.c, c: self.r, d: out }
    }
}

pub type ObjRef = Rc<RefCell<Object>>;

#[derive(Debug)]
pub struct Object {
    pub class: String,
    pub is_struct: bool,
    pub ado_ns: Option<String>,
    pub fields: HashMap<String, Value>,
}

#[derive(Debug, Clone)]
pub struct PMat {
    pub r: usize,
    pub c: usize,
    pub d: Vec<Value>,
}

#[derive(Debug, Clone)]
pub struct AssocMap {
    pub map: HashMap<String, Value>,
    pub keys: HashMap<String, Value>,
    pub notfound: Value,
}

impl AssocMap {
    pub fn new() -> Self {
        Self {
            map: HashMap::new(),
            keys: HashMap::new(),
            notfound: Value::Real(Mat::empty()),
        }
    }
}

impl Default for AssocMap {
    fn default() -> Self {
        Self::new()
    }
}

pub fn assoc_key(v: &Value) -> Result<String, String> {
    match v {
        Value::Str(m) => {
            let parts: Vec<String> = m.d.iter().map(|s| format!("{}:{}", s.len(), s)).collect();
            Ok(format!("s:{}x{}:{}", m.r, m.c, parts.join("|")))
        }
        Value::Real(m) => {
            let parts: Vec<String> = m
                .d
                .iter()
                .map(|&x| {
                    let y = if x == 0.0 { 0.0 } else { x };
                    format!("{:016x}", y.to_bits())
                })
                .collect();
            Ok(format!("r:{}x{}:{}", m.r, m.c, parts.join("|")))
        }
        Value::Complex(m) => {
            let parts: Vec<String> = m
                .d
                .iter()
                .map(|&(re, im)| {
                    let rx = if re == 0.0 { 0.0 } else { re };
                    let ix = if im == 0.0 { 0.0 } else { im };
                    format!("{:016x},{:016x}", rx.to_bits(), ix.to_bits())
                })
                .collect();
            Ok(format!("c:{}x{}:{}", m.r, m.c, parts.join("|")))
        }
        Value::Ptr(None) => Ok("p:null".to_string()),
        Value::Ptr(Some(r)) => Ok(format!("p:{:p}", Rc::as_ptr(r))),
        Value::Func(n) => Ok(format!("f:{n}")),
        other => Err(crate::errors::rc_err(
            3250,
            format!("asarray(): unsupported key type {}", other.type_name()),
        )),
    }
}

#[derive(Clone)]
pub enum Value {
    Real(Mat),
    Complex(CMat),
    Str(SMat),
    /// `&name()` function pointer.
    Func(String),
    /// General pointer (`&var`, `&expr`, or `NULL` when `None`).
    Ptr(Option<Rc<RefCell<Value>>>),
    /// Pointer matrix (`J(r, c, NULL)`).
    PMat(PMat),
    /// Associative array (`asarray_create()`).
    Assoc(Rc<RefCell<AssocMap>>),
    Obj(ObjRef),
    /// `moptimize_init()` handle.
    Opt(Rc<RefCell<super::moptimize::MoptState>>),
    Void,
}

impl std::fmt::Debug for Value {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Value::Real(m) => write!(f, "Real({}x{})", m.r, m.c),
            Value::Complex(m) => write!(f, "Complex({}x{})", m.r, m.c),
            Value::Str(m) => write!(f, "Str({}x{})", m.r, m.c),
            Value::Func(n) => write!(f, "Func({n})"),
            Value::Ptr(None) => write!(f, "NULL"),
            Value::Ptr(Some(r)) => write!(f, "Ptr({:?})", r.borrow()),
            Value::PMat(m) => write!(f, "PMat({}x{})", m.r, m.c),
            Value::Assoc(a) => write!(f, "Assoc({})", a.borrow().map.len()),
            Value::Obj(o) => write!(f, "Obj({})", o.borrow().class),
            Value::Opt(_) => write!(f, "Opt"),
            Value::Void => write!(f, "Void"),
        }
    }
}

impl Value {
    pub fn scalar(x: f64) -> Value {
        Value::Real(Mat::scalar(x))
    }
    pub fn string(s: impl Into<String>) -> Value {
        Value::Str(SMat::scalar(s))
    }
    pub fn bool(b: bool) -> Value {
        Value::scalar(if b { 1.0 } else { 0.0 })
    }
    pub fn type_name(&self) -> &'static str {
        match self {
            Value::Real(_) => "real",
            Value::Complex(_) => "complex",
            Value::Str(_) => "string",
            Value::Func(_) | Value::Ptr(_) => "pointer",
            Value::PMat(m) => m.d.first().map(Value::type_name).unwrap_or("pointer"),
            Value::Assoc(_) => "struct",
            Value::Obj(o) => {
                if o.borrow().is_struct {
                    "struct"
                } else {
                    "class"
                }
            }
            Value::Opt(_) => "transmorphic",
            Value::Void => "void",
        }
    }
    pub fn mat(&self) -> Result<&Mat, String> {
        match self {
            Value::Real(m) => Ok(m),
            other => Err(crate::errors::rc_err(
                3250,
                format!("type mismatch: real expected, found {}", other.type_name()),
            )),
        }
    }
    pub fn into_mat(self) -> Result<Mat, String> {
        match self {
            Value::Real(m) => Ok(m),
            other => Err(crate::errors::rc_err(
                3250,
                format!("type mismatch: real expected, found {}", other.type_name()),
            )),
        }
    }
    pub fn smat(&self) -> Result<&SMat, String> {
        match self {
            Value::Str(m) => Ok(m),
            other => Err(crate::errors::rc_err(
                3250,
                format!("type mismatch: string expected, found {}", other.type_name()),
            )),
        }
    }
    pub fn num(&self) -> Result<f64, String> {
        let m = self.mat()?;
        if m.d.len() == 1 {
            Ok(m.d[0])
        } else {
            Err(crate::errors::rc_err(3200, "conformability error: scalar expected"))
        }
    }
    pub fn text(&self) -> Result<String, String> {
        let m = self.smat()?;
        if m.d.len() == 1 {
            Ok(m.d[0].clone())
        } else {
            Err(crate::errors::rc_err(3200, "conformability error: string scalar expected"))
        }
    }
    pub fn truthy(&self) -> Result<bool, String> {
        let m = self.mat()?;
        if m.d.is_empty() {
            return Ok(false);
        }
        Ok(m.d.iter().all(|&x| x != 0.0))
    }
}
