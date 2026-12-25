//! Matrix primitives for the Mata engine: colon operators with broadcasting, products,

#![allow(clippy::needless_range_loop)]
//! joins, subscripting, ranges.

use super::parser::BinOp;
use super::value::{fix, is_miss, Mat, SMat, Value, MISSING};
use crate::errors::rc_err;

fn conform_err(a: (usize, usize), b: (usize, usize)) -> String {
    rc_err(
        3200,
        format!(
            "conformability error: {}x{} and {}x{} are not conformable",
            a.0, a.1, b.0, b.1
        ),
    )
}

/// Result dimensions of a broadcast between two shapes.
fn bshape(a: (usize, usize), b: (usize, usize)) -> Result<(usize, usize), String> {
    let r = if a.0 == b.0 {
        a.0
    } else if a.0 == 1 {
        b.0
    } else if b.0 == 1 {
        a.0
    } else {
        return Err(conform_err(a, b));
    };
    let c = if a.1 == b.1 {
        a.1
    } else if a.1 == 1 {
        b.1
    } else if b.1 == 1 {
        a.1
    } else {
        return Err(conform_err(a, b));
    };
    Ok((r, c))
}

pub fn broadcast(a: &Mat, b: &Mat, f: impl Fn(f64, f64) -> f64) -> Result<Mat, String> {
    let (r, c) = bshape((a.r, a.c), (b.r, b.c))?;
    let mut d = Vec::with_capacity(r * c);
    for i in 0..r {
        let ia = if a.r == 1 { 0 } else { i };
        let ib = if b.r == 1 { 0 } else { i };
        for j in 0..c {
            let ja = if a.c == 1 { 0 } else { j };
            let jb = if b.c == 1 { 0 } else { j };
            d.push(f(a.d[ia * a.c + ja], b.d[ib * b.c + jb]));
        }
    }
    Ok(Mat { r, c, d })
}

fn arith(op: &BinOp, x: f64, y: f64) -> f64 {
    if is_miss(x) || is_miss(y) {
        return MISSING;
    }
    match op {
        BinOp::Add | BinOp::CAdd => fix(x + y),
        BinOp::Sub | BinOp::CSub => fix(x - y),
        BinOp::Mul | BinOp::CMul => fix(x * y),
        BinOp::Div | BinOp::CDiv => {
            if y == 0.0 {
                MISSING
            } else {
                fix(x / y)
            }
        }
        BinOp::Pow | BinOp::CPow => fix(x.powf(y)),
        _ => MISSING,
    }
}

fn cmp(op: &BinOp, x: f64, y: f64) -> f64 {
    let t = match op {
        BinOp::Eq | BinOp::CEq => x == y,
        BinOp::Ne | BinOp::CNe => x != y,
        BinOp::Lt | BinOp::CLt => x < y,
        BinOp::Gt | BinOp::CGt => x > y,
        BinOp::Le | BinOp::CLe => x <= y,
        BinOp::Ge | BinOp::CGe => x >= y,
        _ => false,
    };
    if t {
        1.0
    } else {
        0.0
    }
}

pub fn matmul(a: &Mat, b: &Mat) -> Result<Mat, String> {
    if a.is_scalar() || b.is_scalar() {
        return broadcast(a, b, |x, y| arith(&BinOp::Mul, x, y));
    }
    if a.c != b.r {
        return Err(conform_err((a.r, a.c), (b.r, b.c)));
    }
    let mut d = vec![0.0; a.r * b.c];
    for i in 0..a.r {
        for k in 0..a.c {
            let aik = a.d[i * a.c + k];
            if aik == 0.0 {
                continue;
            }
            for j in 0..b.c {
                d[i * b.c + j] += aik * b.d[k * b.c + j];
            }
        }
    }
    // missing propagation
    if a.d.iter().any(|&x| is_miss(x)) || b.d.iter().any(|&x| is_miss(x)) {
        for i in 0..a.r {
            for j in 0..b.c {
                let mut m = false;
                for k in 0..a.c {
                    if is_miss(a.d[i * a.c + k]) || is_miss(b.d[k * b.c + j]) {
                        m = true;
                        break;
                    }
                }
                if m {
                    d[i * b.c + j] = MISSING;
                }
            }
        }
    }
    for x in d.iter_mut() {
        *x = fix(*x);
    }
    Ok(Mat { r: a.r, c: b.c, d })
}

pub fn kron(a: &Mat, b: &Mat) -> Mat {
    let (r, c) = (a.r * b.r, a.c * b.c);
    let mut d = vec![0.0; r * c];
    for i in 0..a.r {
        for j in 0..a.c {
            for k in 0..b.r {
                for l in 0..b.c {
                    d[(i * b.r + k) * c + (j * b.c + l)] = fix(a.at(i, j) * b.at(k, l));
                }
            }
        }
    }
    Mat { r, c, d }
}

fn str_op(op: &BinOp, a: &SMat, b: &SMat) -> Result<Value, String> {
    // Non-elementwise == / != compare entire matrices and never fail on mismatched dimensions.
    if matches!(op, BinOp::Eq | BinOp::Ne) {
        let same = a.r == b.r && a.c == b.c && a.d == b.d;
        let t = if matches!(op, BinOp::Eq) { same } else { !same };
        return Ok(Value::bool(t));
    }
    let (r, c) = bshape((a.r, a.c), (b.r, b.c))?;
    match op {
        BinOp::Add | BinOp::CAdd => {
            let mut d = Vec::with_capacity(r * c);
            for i in 0..r {
                for j in 0..c {
                    let x = &a.d[(if a.r == 1 { 0 } else { i }) * a.c + if a.c == 1 { 0 } else { j }];
                    let y = &b.d[(if b.r == 1 { 0 } else { i }) * b.c + if b.c == 1 { 0 } else { j }];
                    let mut joined = format!("{x}{y}");
                    if joined.chars().any(|ch| (0xE080..=0xE0FF).contains(&(ch as u32))) {
                        let raw = super::builtins::mata_str_to_bytes(&joined);
                        joined = super::builtins::mata_bytes_to_str(&raw);
                    }
                    d.push(joined);
                }
            }
            Ok(Value::Str(SMat { r, c, d }))
        }
        BinOp::CEq | BinOp::CNe | BinOp::CLt | BinOp::CGt | BinOp::CLe | BinOp::CGe => {
            let mut d = Vec::with_capacity(r * c);
            for i in 0..r {
                for j in 0..c {
                    let x = &a.d[(if a.r == 1 { 0 } else { i }) * a.c + if a.c == 1 { 0 } else { j }];
                    let y = &b.d[(if b.r == 1 { 0 } else { i }) * b.c + if b.c == 1 { 0 } else { j }];
                    let t = match op {
                        BinOp::CEq => x == y,
                        BinOp::CNe => x != y,
                        BinOp::CLt => x < y,
                        BinOp::CGt => x > y,
                        BinOp::CLe => x <= y,
                        _ => x >= y,
                    };
                    d.push(if t { 1.0 } else { 0.0 });
                }
            }
            Ok(Value::Real(Mat { r, c, d }))
        }
        BinOp::Lt | BinOp::Gt | BinOp::Le | BinOp::Ge => {
            if a.d.len() == 1 && b.d.len() == 1 {
                let (x, y) = (&a.d[0], &b.d[0]);
                let t = match op {
                    BinOp::Lt => x < y,
                    BinOp::Gt => x > y,
                    BinOp::Le => x <= y,
                    _ => x >= y,
                };
                Ok(Value::bool(t))
            } else {
                Err(rc_err(3200, "conformability error: string scalars expected"))
            }
        }
        _ => Err(rc_err(3250, "type mismatch: operator not defined for strings")),
    }
}

pub fn binary(op: &BinOp, a: &Value, b: &Value) -> Result<Value, String> {
    // pointer / function-pointer / struct / class / PMat equality (including NULL)
    if matches!(a, Value::Ptr(_) | Value::Func(_) | Value::Assoc(_) | Value::Obj(_) | Value::PMat(_))
        || matches!(b, Value::Ptr(_) | Value::Func(_) | Value::Assoc(_) | Value::Obj(_) | Value::PMat(_))
    {
        if matches!(op, BinOp::Eq | BinOp::CEq | BinOp::Ne | BinOp::CNe) {
            let same = values_equal(a, b);
            let t = if matches!(op, BinOp::Eq | BinOp::CEq) { same } else { !same };
            return Ok(Value::bool(t));
        }
        return Err(rc_err(3250, "type mismatch: operator not defined for this type"));
    }
    // complex arithmetic (promoting real <-> complex)
    if matches!(a, Value::Complex(_)) || matches!(b, Value::Complex(_)) {
        let ca = match a {
            Value::Complex(m) => m.clone(),
            Value::Real(m) => super::value::CMat::from_real(m),
            _ => return Err(rc_err(3250, "type mismatch: complex/real expected")),
        };
        let cb = match b {
            Value::Complex(m) => m.clone(),
            Value::Real(m) => super::value::CMat::from_real(m),
            _ => return Err(rc_err(3250, "type mismatch: complex/real expected")),
        };
        return complex_binary(op, &ca, &cb);
    }
    // strings
    if let (Value::Str(x), Value::Str(y)) = (a, b) {
        return str_op(op, x, y);
    }
    if matches!(a, Value::Str(_)) || matches!(b, Value::Str(_)) {
        // Stata/Mata string duplication: n * s, s * n, n :* s, s :* n
        if matches!(op, BinOp::Mul | BinOp::CMul) {
            let (sm, nm) = match (a, b) {
                (Value::Str(s), Value::Real(n)) => (s, n),
                (Value::Real(n), Value::Str(s)) => (s, n),
                _ => return Err(rc_err(3250, "type mismatch")),
            };
            let r = if sm.r == nm.r {
                sm.r
            } else if sm.r == 1 {
                nm.r
            } else if nm.r == 1 {
                sm.r
            } else {
                return Err(conform_err((sm.r, sm.c), (nm.r, nm.c)));
            };
            let c = if sm.c == nm.c {
                sm.c
            } else if sm.c == 1 {
                nm.c
            } else if nm.c == 1 {
                sm.c
            } else {
                return Err(conform_err((sm.r, sm.c), (nm.r, nm.c)));
            };
            let mut d = Vec::with_capacity(r * c);
            for i in 0..r {
                for j in 0..c {
                    let s = &sm.d[(if sm.r == 1 { 0 } else { i }) * sm.c + if sm.c == 1 { 0 } else { j }];
                    let n = nm.d[(if nm.r == 1 { 0 } else { i }) * nm.c + if nm.c == 1 { 0 } else { j }];
                    let rep = if is_miss(n) || n <= 0.0 { 0 } else { n.trunc() as usize };
                    d.push(s.repeat(rep));
                }
            }
            return Ok(Value::Str(SMat { r, c, d }));
        }
        // comparisons of string with real are always unequal
        if matches!(op, BinOp::Eq | BinOp::CEq) {
            return Ok(Value::bool(false));
        }
        if matches!(op, BinOp::Ne | BinOp::CNe) {
            return Ok(Value::bool(true));
        }
        return Err(rc_err(3250, "type mismatch"));
    }
    let (x, y) = (a.mat()?, b.mat()?);
    match op {
        BinOp::Add | BinOp::Sub | BinOp::CAdd | BinOp::CSub | BinOp::CMul | BinOp::CDiv | BinOp::CPow => {
            Ok(Value::Real(broadcast(x, y, |p, q| arith(op, p, q))?))
        }
        BinOp::Mul => Ok(Value::Real(matmul(x, y)?)),
        BinOp::Div => {
            if y.is_scalar() {
                Ok(Value::Real(broadcast(x, y, |p, q| arith(&BinOp::Div, p, q))?))
            } else {
                Err(rc_err(3200, "conformability error: divisor must be scalar"))
            }
        }
        BinOp::Pow => {
            if x.is_scalar() && y.is_scalar() {
                Ok(Value::scalar(arith(&BinOp::Pow, x.d[0], y.d[0])))
            } else if y.is_scalar() && x.r == x.c && y.d[0] >= 0.0 && y.d[0].fract() == 0.0 {
                let mut result = identity(x.r);
                for _ in 0..(y.d[0] as usize) {
                    result = matmul(&result, x)?;
                }
                Ok(Value::Real(result))
            } else {
                Err(rc_err(3200, "conformability error: ^ requires scalars"))
            }
        }
        BinOp::Kron => Ok(Value::Real(kron(x, y))),
        BinOp::CEq | BinOp::CNe | BinOp::CLt | BinOp::CGt | BinOp::CLe | BinOp::CGe => {
            Ok(Value::Real(broadcast(x, y, |p, q| cmp(op, p, q))?))
        }
        BinOp::CAnd => Ok(Value::Real(broadcast(x, y, |p, q| {
            if p != 0.0 && q != 0.0 { 1.0 } else { 0.0 }
        })?)),
        BinOp::COr => Ok(Value::Real(broadcast(x, y, |p, q| {
            if p != 0.0 || q != 0.0 { 1.0 } else { 0.0 }
        })?)),
        BinOp::Eq | BinOp::Ne => {
            let same = x.r == y.r && x.c == y.c && x.d == y.d;
            // scalars compare numerically (treat missing equal to missing of same code)
            let same = if x.is_scalar() && y.is_scalar() { x.d[0] == y.d[0] } else { same };
            Ok(Value::bool(if matches!(op, BinOp::Eq) { same } else { !same }))
        }
        BinOp::Lt | BinOp::Gt | BinOp::Le | BinOp::Ge => {
            if x.is_scalar() && y.is_scalar() {
                Ok(Value::scalar(cmp(op, x.d[0], y.d[0])))
            } else {
                // matrix comparison: true when it holds for every element pair
                let m = broadcast(x, y, |p, q| cmp(op, p, q))?;
                Ok(Value::bool(m.d.iter().all(|&v| v != 0.0)))
            }
        }
        BinOp::And | BinOp::Or => Err(rc_err(3000, "internal: logical operators are short-circuited")),
        BinOp::HJoin | BinOp::VJoin | BinOp::RangeRow | BinOp::RangeCol => {
            Err(rc_err(3000, "internal: join/range handled elsewhere"))
        }
    }
}

pub fn identity(n: usize) -> Mat {
    let mut m = Mat::filled(n, n, 0.0);
    for i in 0..n {
        m.d[i * n + i] = 1.0;
    }
    m
}

pub fn range(a: f64, b: f64, col: bool) -> Result<Mat, String> {
    if is_miss(a) || is_miss(b) {
        return Err(rc_err(3351, "range operator: missing value"));
    }
    // Stata/Mata range operators truncate endpoints toward zero (e.g. 0::31.5 -> 0..31).
    let (a, b) = (a.trunc() as i64, b.trunc() as i64);
    let v: Vec<f64> = if a <= b {
        (a..=b).map(|x| x as f64).collect()
    } else {
        (b..=a).rev().map(|x| x as f64).collect()
    };
    Ok(if col { Mat::col(v) } else { Mat::row(v) })
}

pub fn hjoin(a: Value, b: Value) -> Result<Value, String> {
    match (a, b) {
        (Value::Real(x), Value::Real(y)) => {
            if x.r == 0 && x.c == 0 {
                return Ok(Value::Real(y));
            }
            if y.r == 0 && y.c == 0 {
                return Ok(Value::Real(x));
            }
            if x.r != y.r {
                return Err(conform_err((x.r, x.c), (y.r, y.c)));
            }
            let c = x.c + y.c;
            let mut d = Vec::with_capacity(x.r * c);
            for i in 0..x.r {
                d.extend_from_slice(x.row_vec(i));
                d.extend_from_slice(y.row_vec(i));
            }
            Ok(Value::Real(Mat { r: x.r, c, d }))
        }
        (Value::Str(x), Value::Str(y)) => {
            if x.r == 0 && x.c == 0 {
                return Ok(Value::Str(y));
            }
            if y.r == 0 && y.c == 0 {
                return Ok(Value::Str(x));
            }
            if x.r != y.r {
                return Err(conform_err((x.r, x.c), (y.r, y.c)));
            }
            let c = x.c + y.c;
            let mut d = Vec::with_capacity(x.r * c);
            for i in 0..x.r {
                d.extend_from_slice(&x.d[i * x.c..(i + 1) * x.c]);
                d.extend_from_slice(&y.d[i * y.c..(i + 1) * y.c]);
            }
            Ok(Value::Str(SMat { r: x.r, c, d }))
        }
        (Value::Complex(x), Value::Complex(y)) => hjoin_c(x, y),
        (Value::Complex(x), Value::Real(y)) => hjoin_c(x, super::value::CMat::from_real(&y)),
        (Value::Real(x), Value::Complex(y)) => hjoin_c(super::value::CMat::from_real(&x), y),
        (Value::Real(x), Value::Str(y)) if x.r == 0 && x.c == 0 => Ok(Value::Str(y)),
        (Value::Str(x), Value::Real(y)) if y.r == 0 && y.c == 0 => Ok(Value::Str(x)),
        (a, b) if is_pmat_like(&a) && is_pmat_like(&b) => hjoin_p(to_pmat(a), to_pmat(b)),
        (Value::Real(x), b) if x.r == 0 && x.c == 0 && is_pmat_like(&b) => Ok(Value::PMat(to_pmat(b))),
        (a, Value::Real(y)) if y.r == 0 && y.c == 0 && is_pmat_like(&a) => Ok(Value::PMat(to_pmat(a))),
        _ => Err(rc_err(3250, "type mismatch in column join")),
    }
}

pub fn vjoin(a: Value, b: Value) -> Result<Value, String> {
    match (a, b) {
        (Value::Real(x), Value::Real(y)) => {
            if x.r == 0 && x.c == 0 {
                return Ok(Value::Real(y));
            }
            if y.r == 0 && y.c == 0 {
                return Ok(Value::Real(x));
            }
            if x.c != y.c {
                return Err(conform_err((x.r, x.c), (y.r, y.c)));
            }
            let mut d = x.d;
            d.extend_from_slice(&y.d);
            Ok(Value::Real(Mat { r: x.r + y.r, c: x.c, d }))
        }
        (Value::Str(x), Value::Str(y)) => {
            if x.r == 0 && x.c == 0 {
                return Ok(Value::Str(y));
            }
            if y.r == 0 && y.c == 0 {
                return Ok(Value::Str(x));
            }
            if x.c != y.c {
                return Err(conform_err((x.r, x.c), (y.r, y.c)));
            }
            let mut d = x.d;
            d.extend(y.d);
            Ok(Value::Str(SMat { r: x.r + y.r, c: x.c, d }))
        }
        (Value::Complex(x), Value::Complex(y)) => vjoin_c(x, y),
        (Value::Complex(x), Value::Real(y)) => vjoin_c(x, super::value::CMat::from_real(&y)),
        (Value::Real(x), Value::Complex(y)) => vjoin_c(super::value::CMat::from_real(&x), y),
        (Value::Real(x), Value::Str(y)) if x.r == 0 && x.c == 0 => Ok(Value::Str(y)),
        (Value::Str(x), Value::Real(y)) if y.r == 0 && y.c == 0 => Ok(Value::Str(x)),
        (a, b) if is_pmat_like(&a) && is_pmat_like(&b) => vjoin_p(to_pmat(a), to_pmat(b)),
        (Value::Real(x), b) if x.r == 0 && x.c == 0 && is_pmat_like(&b) => Ok(Value::PMat(to_pmat(b))),
        (a, Value::Real(y)) if y.r == 0 && y.c == 0 && is_pmat_like(&a) => Ok(Value::PMat(to_pmat(a))),
        _ => Err(rc_err(3250, "type mismatch in row join")),
    }
}

/// A resolved subscript: explicit zero-based indices, or everything.
pub enum Idx {
    All,
    List(Vec<usize>),
}

pub fn make_idx(v: &Value, extent: usize) -> Result<Idx, String> {
    let m = v.mat()?;
    if m.d.len() == 1 && is_miss(m.d[0]) {
        return Ok(Idx::All);
    }
    let mut out = Vec::with_capacity(m.d.len());
    for &x in &m.d {
        if is_miss(x) {
            return Err(rc_err(3300, "subscript invalid: missing value"));
        }
        let k = x.round() as i64;
        let idx = if k < 0 {
            // negative subscripts count from the end
            extent as i64 + k + 1
        } else {
            k
        };
        if idx < 1 || idx as usize > extent {
            return Err(rc_err(
                3300,
                format!("subscript invalid: index {k} out of range 1..{extent}"),
            ));
        }
        out.push(idx as usize - 1);
    }
    Ok(Idx::List(out))
}

impl Idx {
    pub fn resolve(&self, extent: usize) -> Vec<usize> {
        match self {
            Idx::All => (0..extent).collect(),
            Idx::List(v) => v.clone(),
        }
    }
}

pub fn index_real(m: &Mat, rows: &Idx, cols: &Idx) -> Mat {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let mut d = Vec::with_capacity(ri.len() * ci.len());
    for &i in &ri {
        for &j in &ci {
            d.push(m.d[i * m.c + j]);
        }
    }
    Mat { r: ri.len(), c: ci.len(), d }
}

pub fn index_complex(m: &super::value::CMat, rows: &Idx, cols: &Idx) -> super::value::CMat {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let mut d = Vec::with_capacity(ri.len() * ci.len());
    for &i in &ri {
        for &j in &ci {
            d.push(m.d[i * m.c + j]);
        }
    }
    super::value::CMat { r: ri.len(), c: ci.len(), d }
}

fn hjoin_c(x: super::value::CMat, y: super::value::CMat) -> Result<Value, String> {
    if x.r == 0 && x.c == 0 {
        return Ok(Value::Complex(y));
    }
    if y.r == 0 && y.c == 0 {
        return Ok(Value::Complex(x));
    }
    if x.r != y.r {
        return Err(conform_err((x.r, x.c), (y.r, y.c)));
    }
    let c = x.c + y.c;
    let mut d = Vec::with_capacity(x.r * c);
    for i in 0..x.r {
        d.extend_from_slice(&x.d[i * x.c..(i + 1) * x.c]);
        d.extend_from_slice(&y.d[i * y.c..(i + 1) * y.c]);
    }
    Ok(Value::Complex(super::value::CMat { r: x.r, c, d }))
}

fn vjoin_c(x: super::value::CMat, y: super::value::CMat) -> Result<Value, String> {
    if x.r == 0 && x.c == 0 {
        return Ok(Value::Complex(y));
    }
    if y.r == 0 && y.c == 0 {
        return Ok(Value::Complex(x));
    }
    if x.c != y.c {
        return Err(conform_err((x.r, x.c), (y.r, y.c)));
    }
    let mut d = x.d;
    d.extend_from_slice(&y.d);
    Ok(Value::Complex(super::value::CMat { r: x.r + y.r, c: x.c, d }))
}

fn complex_binary(op: &BinOp, a: &super::value::CMat, b: &super::value::CMat) -> Result<Value, String> {
    type C = (f64, f64);
    let elem = |f: fn(C, C) -> C| -> Result<Value, String> {
        let (r, c) = bshape((a.r, a.c), (b.r, b.c))?;
        let mut d = Vec::with_capacity(r * c);
        for i in 0..r {
            let ia = if a.r == 1 { 0 } else { i };
            let ib = if b.r == 1 { 0 } else { i };
            for j in 0..c {
                let ja = if a.c == 1 { 0 } else { j };
                let jb = if b.c == 1 { 0 } else { j };
                d.push(f(a.d[ia * a.c + ja], b.d[ib * b.c + jb]));
            }
        }
        Ok(Value::Complex(super::value::CMat { r, c, d }))
    };
    let cmul = |x: (f64, f64), y: (f64, f64)| (x.0 * y.0 - x.1 * y.1, x.0 * y.1 + x.1 * y.0);
    let cdiv = |x: (f64, f64), y: (f64, f64)| {
        let den = y.0 * y.0 + y.1 * y.1;
        if den == 0.0 {
            (MISSING, MISSING)
        } else {
            ((x.0 * y.0 + x.1 * y.1) / den, (x.1 * y.0 - x.0 * y.1) / den)
        }
    };
    match op {
        BinOp::Add | BinOp::CAdd => elem(|x, y| (x.0 + y.0, x.1 + y.1)),
        BinOp::Sub | BinOp::CSub => elem(|x, y| (x.0 - y.0, x.1 - y.1)),
        BinOp::CMul => elem(cmul),
        BinOp::CDiv => elem(cdiv),
        BinOp::Mul => {
            if a.d.len() == 1 || b.d.len() == 1 {
                elem(cmul)
            } else if a.c != b.r {
                Err(conform_err((a.r, a.c), (b.r, b.c)))
            } else {
                let mut d = vec![(0.0, 0.0); a.r * b.c];
                for i in 0..a.r {
                    for k in 0..a.c {
                        let aik = a.d[i * a.c + k];
                        for j in 0..b.c {
                            let p = cmul(aik, b.d[k * b.c + j]);
                            d[i * b.c + j].0 += p.0;
                            d[i * b.c + j].1 += p.1;
                        }
                    }
                }
                Ok(Value::Complex(super::value::CMat { r: a.r, c: b.c, d }))
            }
        }
        BinOp::Div => {
            if b.d.len() == 1 {
                elem(cdiv)
            } else {
                Err(rc_err(3200, "conformability error: divisor must be scalar"))
            }
        }
        BinOp::CPow | BinOp::Pow => {
            let cpow = |z: (f64, f64), w: (f64, f64)| -> (f64, f64) {
                if is_miss(z.0) || is_miss(z.1) || is_miss(w.0) || is_miss(w.1) {
                    return (MISSING, MISSING);
                }
                if z.0 == 0.0 && z.1 == 0.0 {
                    return if w.0 == 0.0 && w.1 == 0.0 {
                        (1.0, 0.0)
                    } else if w.0 > 0.0 {
                        (0.0, 0.0)
                    } else {
                        (MISSING, MISSING)
                    };
                }
                let r = z.0.hypot(z.1);
                let theta = z.1.atan2(z.0);
                // w * ln(z) = (w.0 + i w.1) * (ln(r) + i theta)
                let lr = r.ln();
                let a = w.0 * lr - w.1 * theta;
                let b = w.0 * theta + w.1 * lr;
                let ea = a.exp();
                (fix(ea * b.cos()), fix(ea * b.sin()))
            };
            if matches!(op, BinOp::Pow) && !(a.d.len() == 1 && b.d.len() == 1) {
                Err(rc_err(3200, "conformability error: ^ requires scalars"))
            } else {
                elem(cpow)
            }
        }
        BinOp::Eq => Ok(Value::bool(a.r == b.r && a.c == b.c && a.d == b.d)),
        BinOp::Ne => Ok(Value::bool(!(a.r == b.r && a.c == b.c && a.d == b.d))),
        _ => Err(rc_err(3250, "operator not implemented for complex matrices")),
    }
}

pub fn index_str(m: &SMat, rows: &Idx, cols: &Idx) -> SMat {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let mut d = Vec::with_capacity(ri.len() * ci.len());
    for &i in &ri {
        for &j in &ci {
            d.push(m.d[i * m.c + j].clone());
        }
    }
    SMat { r: ri.len(), c: ci.len(), d }
}

/// Assign `src` into the submatrix selected by `rows` x `cols` of `m`.
pub fn assign_real(m: &mut Mat, rows: &Idx, cols: &Idx, src: &Mat) -> Result<(), String> {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let scalar = src.is_scalar();
    if !scalar && (src.r != ri.len() || src.c != ci.len()) {
        // allow a vector to fill a selection of the same length regardless of orientation
        if !(src.d.len() == ri.len() * ci.len() && (ri.len() == 1 || ci.len() == 1)) {
            return Err(conform_err((ri.len(), ci.len()), (src.r, src.c)));
        }
    }
    let mut k = 0;
    for &i in &ri {
        for &j in &ci {
            let v = if scalar { src.d[0] } else { src.d[k] };
            m.d[i * m.c + j] = v;
            k += 1;
        }
    }
    Ok(())
}

pub fn assign_complex(
    m: &mut super::value::CMat,
    rows: &Idx,
    cols: &Idx,
    src: &super::value::CMat,
) -> Result<(), String> {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let scalar = src.d.len() == 1;
    if !scalar
        && (src.r != ri.len() || src.c != ci.len())
        && !(src.d.len() == ri.len() * ci.len() && (ri.len() == 1 || ci.len() == 1))
    {
        return Err(conform_err((ri.len(), ci.len()), (src.r, src.c)));
    }
    let mut k = 0;
    for &i in &ri {
        for &j in &ci {
            let v = if scalar { src.d[0] } else { src.d[k] };
            m.d[i * m.c + j] = v;
            k += 1;
        }
    }
    Ok(())
}

pub fn index_ptr(m: &super::value::PMat, rows: &Idx, cols: &Idx) -> Value {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let mut d = Vec::with_capacity(ri.len() * ci.len());
    for &i in &ri {
        for &j in &ci {
            d.push(m.d[i * m.c + j].clone());
        }
    }
    if d.len() == 1 {
        d.pop().unwrap()
    } else {
        Value::PMat(super::value::PMat { r: ri.len(), c: ci.len(), d })
    }
}

pub fn assign_ptr(m: &mut super::value::PMat, rows: &Idx, cols: &Idx, src: &Value) -> Result<(), String> {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    match src {
        Value::PMat(s) => {
            if s.d.len() != ri.len() * ci.len() {
                return Err(conform_err((ri.len(), ci.len()), (s.r, s.c)));
            }
            let mut k = 0;
            for &i in &ri {
                for &j in &ci {
                    m.d[i * m.c + j] = s.d[k].clone();
                    k += 1;
                }
            }
            Ok(())
        }
        Value::Ptr(_) | Value::Func(_) | Value::Obj(_) | Value::Assoc(_) => {
            for &i in &ri {
                for &j in &ci {
                    m.d[i * m.c + j] = src.clone();
                }
            }
            Ok(())
        }
        other => Err(rc_err(
            3250,
            format!("type mismatch: pointer expected, found {}", other.type_name()),
        )),
    }
}

pub fn assign_str(m: &mut SMat, rows: &Idx, cols: &Idx, src: &SMat) -> Result<(), String> {
    let ri = rows.resolve(m.r);
    let ci = cols.resolve(m.c);
    let scalar = src.d.len() == 1;
    if !scalar && src.d.len() != ri.len() * ci.len() {
        return Err(conform_err((ri.len(), ci.len()), (src.r, src.c)));
    }
    let mut k = 0;
    for &i in &ri {
        for &j in &ci {
            m.d[i * m.c + j] = if scalar { src.d[0].clone() } else { src.d[k].clone() };
            k += 1;
        }
    }
    Ok(())
}

fn values_equal(a: &Value, b: &Value) -> bool {
    match (a, b) {
        (Value::Real(x), Value::Real(y)) => x.r == y.r && x.c == y.c && x.d == y.d,
        (Value::Complex(x), Value::Complex(y)) => x.r == y.r && x.c == y.c && x.d == y.d,
        (Value::Str(x), Value::Str(y)) => x.r == y.r && x.c == y.c && x.d == y.d,
        (Value::Ptr(None), Value::Ptr(None)) => true,
        (Value::Ptr(Some(p)), Value::Ptr(Some(q))) => std::rc::Rc::ptr_eq(p, q),
        (Value::Func(f), Value::Func(g)) => f == g,
        (Value::Obj(p), Value::Obj(q)) => std::rc::Rc::ptr_eq(p, q),
        (Value::Assoc(p), Value::Assoc(q)) => {
            if std::rc::Rc::ptr_eq(p, q) {
                return true;
            }
            let pb = p.borrow();
            let qb = q.borrow();
            if pb.map.len() != qb.map.len() {
                return false;
            }
            pb.map
                .iter()
                .all(|(k, v)| qb.map.get(k).is_some_and(|qv| values_equal(v, qv)))
        }
        (Value::PMat(x), Value::PMat(y)) => {
            x.r == y.r
                && x.c == y.c
                && x.d.iter().zip(&y.d).all(|(u, v)| values_equal(u, v))
        }
        _ => false,
    }
}

fn is_pmat_like(v: &Value) -> bool {
    matches!(v, Value::PMat(_) | Value::Ptr(_) | Value::Func(_) | Value::Obj(_) | Value::Assoc(_))
}

fn to_pmat(v: Value) -> super::value::PMat {
    match v {
        Value::PMat(m) => m,
        other => super::value::PMat { r: 1, c: 1, d: vec![other] },
    }
}

fn hjoin_p(x: super::value::PMat, y: super::value::PMat) -> Result<Value, String> {
    if x.r == 0 && x.c == 0 {
        return Ok(Value::PMat(y));
    }
    if y.r == 0 && y.c == 0 {
        return Ok(Value::PMat(x));
    }
    if x.r != y.r {
        return Err(conform_err((x.r, x.c), (y.r, y.c)));
    }
    let c = x.c + y.c;
    let mut d = Vec::with_capacity(x.r * c);
    for i in 0..x.r {
        d.extend_from_slice(&x.d[i * x.c..(i + 1) * x.c]);
        d.extend_from_slice(&y.d[i * y.c..(i + 1) * y.c]);
    }
    Ok(Value::PMat(super::value::PMat { r: x.r, c, d }))
}

fn vjoin_p(x: super::value::PMat, y: super::value::PMat) -> Result<Value, String> {
    if x.r == 0 && x.c == 0 {
        return Ok(Value::PMat(y));
    }
    if y.r == 0 && y.c == 0 {
        return Ok(Value::PMat(x));
    }
    if x.c != y.c {
        return Err(conform_err((x.r, x.c), (y.r, y.c)));
    }
    let mut d = x.d;
    d.extend(y.d);
    Ok(Value::PMat(super::value::PMat { r: x.r + y.r, c: x.c, d }))
}
