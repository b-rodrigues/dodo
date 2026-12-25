//! `moptimize()` for user-written `d0`/`d1`/`d2`/`lf`/`lf0`/`lf1`/`lf2` evaluators
//! (multi-equation, modified Newton-Raphson with Levenberg-Marquardt damping and
//! backtracking step halving, optional fixed-value constraints and robust/cluster VCE).

#![allow(clippy::needless_range_loop)]

use std::cell::RefCell;
use std::rc::Rc;

use super::builtins::invsym;
use super::interp::{Host, Mata};
use super::value::{is_miss, Mat, Value, MISSING};
use crate::errors::rc_err;

type R<T> = Result<T, String>;
type OptEval = (f64, Option<Mat>, Option<Mat>, Option<Mat>);

#[derive(Debug, Default, Clone)]
pub struct MoptEq {
    pub name: String,
    pub depvar: Option<Mat>,
    pub indep: Option<Mat>,
    pub noconst: bool,
    pub offset: Option<Mat>,
    pub b0: Option<Mat>,
}

#[derive(Debug, Default)]
pub struct MoptState {
    pub evaluator: Option<String>,
    pub etype: String,
    pub eqs: Vec<MoptEq>,
    pub n_obs: usize,
    pub weight: Option<Mat>,
    pub weight_type: String,
    pub vce_type: String,
    pub cluster_ids: Option<Vec<i64>>,
    pub constraints: Vec<(usize, f64)>,
    pub userinfo: Vec<Option<Value>>,
    pub b0: Option<Mat>,
    pub maxiter: usize,
    pub coefs: Option<Mat>,
    pub v: Option<Mat>,
    pub scores: Option<Mat>,
    pub converged: bool,
    pub value: f64,
    pub iterations: usize,
    // `[M-5] optimize()` extensions
    pub minimize: bool,
    pub extra_args: Vec<Option<Value>>,
    pub ptol: f64,
    pub vtol: f64,
    pub nrtol: f64,
    pub ignore_nrtol: bool,
    pub gradient: Option<Mat>,
    pub hessian: Option<Mat>,
    pub errorcode: i32,
    pub errortext: String,
    pub returncode: i32,
    // `[M-5] deriv()` extensions
    pub deriv_val: Option<Mat>,
    pub jacobian: Option<Mat>,
}

impl MoptState {
    pub fn ensure_eq(&mut self, eq1: usize) -> &mut MoptEq {
        if self.eqs.len() < eq1 {
            self.eqs.resize_with(eq1, MoptEq::default);
        }
        &mut self.eqs[eq1 - 1]
    }

    pub fn num_eq(&self) -> usize {
        self.eqs.len().max(1)
    }

    fn infer_n_obs(&self) -> usize {
        if self.n_obs > 0 {
            return self.n_obs;
        }
        for eq in &self.eqs {
            if let Some(y) = &eq.depvar {
                if y.r > 0 {
                    return y.r;
                }
            }
            if let Some(x) = &eq.indep {
                if x.r > 0 {
                    return x.r;
                }
            }
            if let Some(o) = &eq.offset {
                if o.r > 0 {
                    return o.r;
                }
            }
        }
        if let Some(w) = &self.weight {
            if w.r > 0 {
                return w.r;
            }
        }
        0
    }

    fn design_eq(&self, eq1: usize) -> R<Mat> {
        if eq1 == 0 {
            return Err(rc_err(3300, "moptimize(): equation index out of range"));
        }
        let eq = self.eqs.get(eq1 - 1);
        let n = eq
            .and_then(|e| {
                e.depvar
                    .as_ref()
                    .filter(|m| m.r > 0)
                    .map(|m| m.r)
                    .or_else(|| e.indep.as_ref().filter(|m| m.r > 0).map(|m| m.r))
            })
            .unwrap_or_else(|| self.infer_n_obs());
        let n = if n == 0 { self.infer_n_obs() } else { n };
        let x = match eq.and_then(|e| e.indep.as_ref()) {
            Some(x) if !(x.r == 0 && x.c == 0) => x.clone(),
            _ => Mat::filled(n, 0, 0.0),
        };
        if x.r != n && x.c > 0 {
            return Err(rc_err(3200, "moptimize(): depvar and indepvars not conformable"));
        }
        let n = if n == 0 { x.r } else { n };
        let x = if x.r != n { Mat::filled(n, 0, 0.0) } else { x };
        let noconst = eq.is_some_and(|e| e.noconst);
        if noconst {
            return Ok(x);
        }
        let k = x.c + 1;
        let mut d = Vec::with_capacity(n * k);
        for i in 0..n {
            d.extend_from_slice(x.row_vec(i));
            d.push(1.0);
        }
        Ok(Mat { r: n, c: k, d })
    }

    fn eq_param_counts(&self) -> R<Vec<usize>> {
        let m = self.num_eq();
        let mut counts = Vec::with_capacity(m);
        for eq1 in 1..=m {
            counts.push(self.design_eq(eq1)?.c);
        }
        Ok(counts)
    }

    fn eq_slice(&self, eq1: usize) -> R<(usize, usize)> {
        let counts = self.eq_param_counts()?;
        if eq1 == 0 || eq1 > counts.len() {
            return Err(rc_err(3300, format!("moptimize(): equation {eq1} out of range")));
        }
        let start: usize = counts[..eq1 - 1].iter().sum();
        Ok((start, counts[eq1 - 1]))
    }

    fn total_params(&self) -> R<usize> {
        Ok(self.eq_param_counts()?.into_iter().sum())
    }

    fn initial_b(&self) -> R<Mat> {
        let counts = self.eq_param_counts()?;
        let k: usize = counts.iter().sum();
        if let Some(b0) = &self.b0 {
            if b0.d.len() == k {
                let mut v = b0.d.clone();
                for &(idx, val) in &self.constraints {
                    if idx < k {
                        v[idx] = val;
                    }
                }
                return Ok(Mat::row(v));
            }
            if !b0.d.is_empty() {
                return Err(rc_err(3200, "moptimize(): initial values not conformable"));
            }
        }
        let mut v = Vec::with_capacity(k);
        for (i, &c) in counts.iter().enumerate() {
            if let Some(b_eq) = self.eqs.get(i).and_then(|e| e.b0.as_ref()) {
                if b_eq.d.len() != c {
                    return Err(rc_err(
                        3200,
                        format!("moptimize(): initial values for equation {} not conformable", i + 1),
                    ));
                }
                v.extend_from_slice(&b_eq.d);
            } else {
                v.extend(std::iter::repeat_n(0.0, c));
            }
        }
        for &(idx, val) in &self.constraints {
            if idx < k {
                v[idx] = val;
            }
        }
        Ok(Mat::row(v))
    }

    fn w(&self, n: usize) -> Vec<f64> {
        match &self.weight {
            Some(w) if w.d.len() == n => w.d.clone(),
            Some(w) if w.d.len() == 1 => vec![w.d[0]; n],
            _ => vec![1.0; n],
        }
    }
}

fn state(v: &Value) -> R<Rc<RefCell<MoptState>>> {
    match v {
        Value::Opt(s) => Ok(s.clone()),
        _ => Err(rc_err(3250, "moptimize(): problem handle expected")),
    }
}

fn eq_index(vals: &[Value], i: usize) -> R<usize> {
    let e = vals
        .get(i)
        .ok_or_else(|| rc_err(3001, "moptimize(): equation number missing"))?
        .num()?;
    if !e.is_finite() || e < 1.0 {
        return Err(rc_err(3300, "moptimize(): equation index out of range"));
    }
    Ok(e as usize)
}

pub fn sym_neg_inv_constrained(h: &Mat, fixed: &[bool]) -> R<Mat> {
    let k = h.r;
    let free: Vec<usize> = (0..k).filter(|&i| !fixed.get(i).copied().unwrap_or(false)).collect();
    if free.is_empty() {
        return Ok(Mat::filled(k, k, 0.0));
    }
    let nf = free.len();
    let mut sub = vec![0.0; nf * nf];
    for a in 0..nf {
        for b in 0..nf {
            sub[a * nf + b] = -0.5 * (h.at(free[a], free[b]) + h.at(free[b], free[a]));
        }
    }
    let inv = invsym(&Mat { r: nf, c: nf, d: sub })?;
    let mut out = vec![0.0; k * k];
    for a in 0..nf {
        for b in 0..nf {
            out[free[a] * k + free[b]] = inv.at(a, b);
        }
    }
    Ok(Mat { r: k, c: k, d: out })
}

/// Solve symmetric positive-definite linear system `A x = rhs` via Cholesky.
/// Returns `None` if `A` is not positive definite.
fn cholesky_solve(a: &[f64], rhs: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for p in 0..j {
                s -= l[i * n + p] * l[j * n + p];
            }
            if i == j {
                if !s.is_finite() || s <= 0.0 {
                    return None;
                }
                l[i * n + j] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    let mut y = vec![0.0; n];
    for i in 0..n {
        let mut s = rhs[i];
        for p in 0..i {
            s -= l[i * n + p] * y[p];
        }
        y[i] = s / l[i * n + i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for p in (i + 1)..n {
            s -= l[p * n + i] * x[p];
        }
        x[i] = s / l[i * n + i];
    }
    Some(x)
}

/// Compute a reliable ascent direction from gradient `g` and Hessian `h` over free parameters.
/// Uses exact Newton `(-H) d = g` when `-H` is PD, otherwise applies Levenberg-Marquardt damping.
pub fn ascent_direction(g: &[f64], h: &Mat, fixed: &[bool]) -> Vec<f64> {
    let k = g.len();
    let free: Vec<usize> = (0..k).filter(|&i| !fixed.get(i).copied().unwrap_or(false)).collect();
    let mut dir = vec![0.0; k];
    if free.is_empty() {
        return dir;
    }
    let nf = free.len();
    let mut a = vec![0.0; nf * nf];
    let mut rhs = vec![0.0; nf];
    let mut max_diag = 1.0f64;
    for ii in 0..nf {
        let i = free[ii];
        rhs[ii] = g[i];
        for jj in 0..nf {
            let j = free[jj];
            a[ii * nf + jj] = -0.5 * (h.at(i, j) + h.at(j, i));
        }
        if a[ii * nf + ii].is_finite() {
            max_diag = max_diag.max(a[ii * nf + ii].abs());
        }
    }
    if let Some(sol) = cholesky_solve(&a, &rhs, nf) {
        if sol.iter().zip(&rhs).map(|(d, r)| d * r).sum::<f64>() > 0.0 {
            for (ii, &i) in free.iter().enumerate() {
                dir[i] = sol[ii];
            }
            return dir;
        }
    }
    // Levenberg-Marquardt damping until (-H + lambda * I) is PD and gives ascent.
    let mut lambda = 1e-4 * max_diag;
    for _ in 0..25 {
        let mut ad = a.clone();
        for ii in 0..nf {
            ad[ii * nf + ii] += lambda;
        }
        if let Some(sol) = cholesky_solve(&ad, &rhs, nf) {
            if sol.iter().zip(&rhs).map(|(d, r)| d * r).sum::<f64>() > 0.0 {
                for (ii, &i) in free.iter().enumerate() {
                    dir[i] = sol[ii];
                }
                return dir;
            }
        }
        lambda *= 10.0;
    }
    // Fallback: steepest ascent.
    for (ii, &i) in free.iter().enumerate() {
        dir[i] = rhs[ii];
    }
    dir
}

impl Mata {
    pub(super) fn moptimize_dispatch(&mut self, name: &str, vals: Vec<Value>, h: &mut dyn Host) -> R<Value> {
        if name == "moptimize_init" {
            return Ok(Value::Opt(Rc::new(RefCell::new(MoptState {
                etype: "lf".to_string(),
                maxiter: 16000,
                ptol: 1e-6,
                vtol: 1e-7,
                nrtol: 1e-5,
                ..Default::default()
            }))));
        }
        let st = state(vals.first().ok_or_else(|| rc_err(3001, format!("{name}(): handle missing")))?)?;
        match name {
            "moptimize_init_evaluator" => {
                if vals.len() == 1 {
                    return Ok(match &st.borrow().evaluator {
                        Some(f) => Value::Func(f.clone()),
                        None => Value::Ptr(None),
                    });
                }
                st.borrow_mut().evaluator = Some(match vals.get(1) {
                    Some(Value::Func(f)) => f.clone(),
                    Some(Value::Str(s)) if s.d.len() == 1 => s.d[0].clone(),
                    _ => return Err(rc_err(3250, "moptimize_init_evaluator(): function pointer expected")),
                });
                Ok(Value::Void)
            }
            "moptimize_init_evaluatortype" => {
                if vals.len() == 1 {
                    return Ok(Value::string(st.borrow().etype.clone()));
                }
                let t = vals[1].text()?.to_ascii_lowercase();
                if !matches!(t.as_str(), "d0" | "d1" | "d2" | "lf" | "lf0" | "lf1" | "lf2") {
                    return Err(rc_err(3498, format!("moptimize: evaluator type {t} is not implemented")));
                }
                st.borrow_mut().etype = t;
                Ok(Value::Void)
            }
            "moptimize_init_depvar" => {
                let eq1 = eq_index(&vals, 1)?;
                let m = vals[2].mat()?.clone();
                let mut s = st.borrow_mut();
                if m.r > 0 {
                    s.n_obs = m.r;
                }
                s.ensure_eq(eq1).depvar = Some(m);
                Ok(Value::Void)
            }
            "moptimize_init_eq_name" => {
                let eq1 = eq_index(&vals, 1)?;
                if vals.len() == 2 {
                    let s = st.borrow();
                    let nm = s.eqs.get(eq1 - 1).map(|e| e.name.clone()).unwrap_or_default();
                    return Ok(Value::string(nm));
                }
                st.borrow_mut().ensure_eq(eq1).name = vals[2].text()?;
                Ok(Value::Void)
            }
            "moptimize_init_eq_indepvars" => {
                let eq1 = eq_index(&vals, 1)?;
                match &vals[2] {
                    Value::Real(m) => {
                        let mut s = st.borrow_mut();
                        if m.r > 0 && s.n_obs == 0 {
                            s.n_obs = m.r;
                        }
                        s.ensure_eq(eq1).indep = Some(m.clone());
                    }
                    _ => return Err(rc_err(3250, "moptimize_init_eq_indepvars(): matrix expected")),
                }
                Ok(Value::Void)
            }
            "moptimize_init_eq_cons" => {
                let eq1 = eq_index(&vals, 1)?;
                st.borrow_mut().ensure_eq(eq1).noconst = vals[2].text()?.eq_ignore_ascii_case("off");
                Ok(Value::Void)
            }
            "moptimize_init_eq_offset" => {
                let eq1 = eq_index(&vals, 1)?;
                st.borrow_mut().ensure_eq(eq1).offset = Some(vals[2].mat()?.clone());
                Ok(Value::Void)
            }
            "moptimize_init_eq_coefs" => {
                let eq1 = eq_index(&vals, 1)?;
                st.borrow_mut().ensure_eq(eq1).b0 = Some(vals[2].mat()?.clone());
                Ok(Value::Void)
            }
            "moptimize_init_coefs" => {
                if vals.len() == 1 {
                    return Ok(Value::Real(st.borrow().b0.clone().unwrap_or_else(Mat::empty)));
                }
                st.borrow_mut().b0 = Some(vals[1].mat()?.clone());
                Ok(Value::Void)
            }
            "moptimize_init_eq_n" => {
                let n = vals[1].num()? as usize;
                let mut s = st.borrow_mut();
                if s.eqs.len() < n {
                    s.eqs.resize_with(n, MoptEq::default);
                }
                Ok(Value::Void)
            }
            "moptimize_init_userinfo" => {
                let idx = vals
                    .get(1)
                    .ok_or_else(|| rc_err(3001, "moptimize_init_userinfo(): index missing"))?
                    .num()? as usize;
                if idx == 0 {
                    return Err(rc_err(3300, "moptimize_init_userinfo(): index must be >= 1"));
                }
                if vals.len() == 2 {
                    let s = st.borrow();
                    return Ok(s
                        .userinfo
                        .get(idx - 1)
                        .and_then(|o| o.clone())
                        .unwrap_or_else(|| Value::Real(Mat::empty())));
                }
                let mut s = st.borrow_mut();
                if s.userinfo.len() < idx {
                    s.userinfo.resize(idx, None);
                }
                s.userinfo[idx - 1] = Some(vals[2].clone());
                Ok(Value::Void)
            }
            "moptimize_util_userinfo" => {
                let idx = vals
                    .get(1)
                    .ok_or_else(|| rc_err(3001, "moptimize_util_userinfo(): index missing"))?
                    .num()? as usize;
                if idx == 0 {
                    return Err(rc_err(3300, "moptimize_util_userinfo(): index must be >= 1"));
                }
                let s = st.borrow();
                Ok(s.userinfo
                    .get(idx - 1)
                    .and_then(|o| o.clone())
                    .unwrap_or_else(|| Value::Real(Mat::empty())))
            }
            "moptimize_init_weight" => {
                let m = vals[1].mat()?.clone();
                let mut s = st.borrow_mut();
                if m.r > 0 && s.n_obs == 0 {
                    s.n_obs = m.r;
                }
                s.weight = Some(m);
                Ok(Value::Void)
            }
            "moptimize_init_weighttype" => {
                let t = vals[1].text()?.to_ascii_lowercase();
                if t != "fweight" && t != "aweight" && t != "pweight" && t != "iweight" && !t.is_empty() {
                    return Err(rc_err(3498, "moptimize_init_weighttype(): invalid weight type"));
                }
                st.borrow_mut().weight_type = t;
                Ok(Value::Void)
            }
            "moptimize_init_conv_maxiter" => {
                st.borrow_mut().maxiter = vals[1].num()? as usize;
                Ok(Value::Void)
            }
            "moptimize_init_conv_ptol" => {
                st.borrow_mut().ptol = vals[1].num()?;
                Ok(Value::Void)
            }
            "moptimize_init_conv_vtol" => {
                st.borrow_mut().vtol = vals[1].num()?;
                Ok(Value::Void)
            }
            "moptimize_init_conv_nrtol" => {
                st.borrow_mut().nrtol = vals[1].num()?;
                Ok(Value::Void)
            }
            "moptimize_init_conv_ignorenrtol" => {
                st.borrow_mut().ignore_nrtol = vals[1].text()?.eq_ignore_ascii_case("on");
                Ok(Value::Void)
            }
            "moptimize_init_vcetype" => {
                let t = vals[1].text()?.to_ascii_lowercase();
                st.borrow_mut().vce_type = t;
                Ok(Value::Void)
            }
            // display-only / metadata knobs
            "moptimize_init_tracelevel"
            | "moptimize_init_conv_warning"
            | "moptimize_init_verbose"
            | "moptimize_init_search"
            | "moptimize_init_technique"
            | "moptimize_init_singularHmethod"
            | "moptimize_init_difficult"
            | "moptimize_init_valueid"
            | "moptimize_init_iterid"
            | "moptimize_init_title"
            | "moptimize_init_nobs"
            | "moptimize_init_ndepvars"
            | "moptimize_init_constraints"
            | "moptimize_init_collinear" => Ok(Value::Void),
            "moptimize" | "_moptimize" => {
                let res = self.moptimize_run(&st, h);
                if name == "_moptimize" {
                    if let Err(e) = res {
                        let rc = crate::errors::error_to_rc(&e);
                        st.borrow_mut().returncode = rc;
                        st.borrow_mut().errorcode = rc;
                        st.borrow_mut().errortext = e;
                        return Ok(Value::scalar(rc as f64));
                    }
                    return Ok(Value::scalar(0.0));
                }
                res?;
                Ok(Value::Void)
            }
            "moptimize_result_coefs" => Ok(Value::Real(
                st.borrow()
                    .coefs
                    .clone()
                    .ok_or_else(|| rc_err(3498, "moptimize_result_coefs(): no results"))?,
            )),
            "moptimize_result_V" => Ok(Value::Real(
                st.borrow()
                    .v
                    .clone()
                    .ok_or_else(|| rc_err(3498, "moptimize_result_V(): no results"))?,
            )),
            "moptimize_result_gradient" => Ok(Value::Real(
                st.borrow().gradient.clone().unwrap_or_else(Mat::empty),
            )),
            "moptimize_result_Hessian" => Ok(Value::Real(
                st.borrow().hessian.clone().unwrap_or_else(Mat::empty),
            )),
            "moptimize_result_scores" => Ok(Value::Real(
                st.borrow().scores.clone().unwrap_or_else(Mat::empty),
            )),
            "moptimize_result_converged" => Ok(Value::bool(st.borrow().converged)),
            "moptimize_result_value" => Ok(Value::scalar(st.borrow().value)),
            "moptimize_result_iterations" => Ok(Value::scalar(st.borrow().iterations as f64)),
            "moptimize_result_returncode" => Ok(Value::scalar(st.borrow().returncode as f64)),
            "moptimize_result_errorcode" => Ok(Value::scalar(st.borrow().errorcode as f64)),
            "moptimize_result_errortext" => Ok(Value::string(st.borrow().errortext.clone())),
            "moptimize_util_depvar" => {
                let eq1 = eq_index(&vals, 1)?;
                let s = st.borrow();
                let m = s
                    .eqs
                    .get(eq1 - 1)
                    .and_then(|e| e.depvar.clone())
                    .ok_or_else(|| rc_err(3498, "moptimize: depvar not set"))?;
                Ok(Value::Real(m))
            }
            "moptimize_util_xb" => {
                let eq1 = eq_index(&vals, 2)?;
                let s = st.borrow();
                let x = s.design_eq(eq1)?;
                let b = vals[1].mat()?;
                let b_slice: &[f64] = if b.d.len() == x.c {
                    &b.d
                } else {
                    let (start, len) = s.eq_slice(eq1)?;
                    if start + len > b.d.len() {
                        return Err(rc_err(3200, "moptimize_util_xb(): coefficient vector not conformable"));
                    }
                    &b.d[start..start + len]
                };
                let off = s.eqs.get(eq1 - 1).and_then(|e| e.offset.as_ref());
                let mut out = Vec::with_capacity(x.r);
                for i in 0..x.r {
                    let mut val: f64 = x.row_vec(i).iter().zip(b_slice).map(|(a, c)| a * c).sum();
                    if let Some(om) = off {
                        if i < om.d.len() {
                            val += om.d[i];
                        }
                    }
                    out.push(super::value::fix(val));
                }
                // Stata returns scalar if x is 1x1? No, always colvector N x 1 (or scalar if N == 1).
                Ok(Value::Real(Mat::col(out)))
            }
            "moptimize_util_sum" => {
                let s = st.borrow();
                let v = vals[1].mat()?;
                let w = s.w(v.r);
                let mut tot = 0.0;
                for i in 0..v.r {
                    if is_miss(v.d[i]) {
                        return Ok(Value::scalar(MISSING));
                    }
                    tot += w[i] * v.d[i];
                }
                Ok(Value::scalar(tot))
            }
            "moptimize_util_vecsum" => {
                let eq1 = eq_index(&vals, 1)?;
                let s = st.borrow();
                let x = s.design_eq(eq1)?;
                let sc = vals[2].mat()?;
                if vals.len() >= 4 {
                    if let Ok(v) = vals[3].num() {
                        if is_miss(v) {
                            return Ok(Value::Real(Mat::filled(1, x.c, MISSING)));
                        }
                    }
                }
                let w = s.w(x.r);
                let mut out = vec![0.0; x.c];
                for i in 0..x.r {
                    let si = if sc.d.len() == 1 { sc.d[0] } else { sc.d[i] };
                    if is_miss(si) {
                        return Ok(Value::Real(Mat::filled(1, x.c, MISSING)));
                    }
                    let ws = w[i] * si;
                    for j in 0..x.c {
                        out[j] += ws * x.at(i, j);
                    }
                }
                Ok(Value::Real(Mat::row(out)))
            }
            "moptimize_util_matsum" => {
                let eq1 = eq_index(&vals, 1)?;
                let eq2 = eq_index(&vals, 2)?;
                let s = st.borrow();
                let x1 = s.design_eq(eq1)?;
                let x2 = s.design_eq(eq2)?;
                let sc = vals[3].mat()?;
                let n = x1.r;
                if x2.r != n {
                    return Err(rc_err(3200, "moptimize_util_matsum(): conformability error"));
                }
                let (k1, k2) = (x1.c, x2.c);
                if vals.len() >= 5 {
                    if let Ok(v) = vals[4].num() {
                        if is_miss(v) {
                            return Ok(Value::Real(Mat::filled(k1, k2, MISSING)));
                        }
                    }
                }
                let w = s.w(n);
                let mut out = vec![0.0; k1 * k2];
                for i in 0..n {
                    let si = if sc.d.len() == 1 { sc.d[0] } else { sc.d[i] };
                    if is_miss(si) {
                        return Ok(Value::Real(Mat::filled(k1, k2, MISSING)));
                    }
                    let ws = w[i] * si;
                    for a in 0..k1 {
                        let xa = x1.at(i, a) * ws;
                        for b in 0..k2 {
                            out[a * k2 + b] += xa * x2.at(i, b);
                        }
                    }
                }
                Ok(Value::Real(Mat { r: k1, c: k2, d: out }))
            }
            _ => Err(rc_err(3499, format!("{name}(): function not found"))),
        }
    }

    fn compute_lf_gradient_and_scores(
        st: &MoptState,
        s_eq: &Mat,
    ) -> R<(Mat, Mat)> {
        let counts = st.eq_param_counts()?;
        let k: usize = counts.iter().sum();
        let n = s_eq.r;
        let m = counts.len();
        if s_eq.c < m {
            return Err(rc_err(3200, "moptimize(): evaluator score matrix has too few columns"));
        }
        let w = st.w(n);
        let mut g = vec![0.0; k];
        let mut score_mat = vec![0.0; n * k];
        let mut col_off = 0usize;
        for eq1 in 1..=m {
            let x = st.design_eq(eq1)?;
            if x.r != n {
                return Err(rc_err(3200, "moptimize(): score vector row count mismatch"));
            }
            for i in 0..n {
                let si = s_eq.at(i, eq1 - 1);
                if is_miss(si) {
                    return Ok((Mat::filled(1, k, MISSING), Mat::filled(n, k, MISSING)));
                }
                let wsi = w[i] * si;
                for j in 0..x.c {
                    let contrib = wsi * x.at(i, j);
                    g[col_off + j] += contrib;
                    score_mat[i * k + col_off + j] = si * x.at(i, j);
                }
            }
            col_off += x.c;
        }
        Ok((Mat::row(g), Mat { r: n, c: k, d: score_mat }))
    }

    /// Evaluate the evaluator at `b`: returns `(lnf, gradient 1xk, Hessian kxk, optional Nxk scores)`.
    fn eval_opt(
        &mut self,
        st: &Rc<RefCell<MoptState>>,
        evaluator: &str,
        etype: &str,
        b: &Mat,
        todo: i32,
        h: &mut dyn Host,
    ) -> R<OptEval> {
        let is_lf = etype.starts_with("lf");
        let n_args = match etype {
            "d0" | "lf" | "lf0" => 4,
            "d1" | "lf1" => 5,
            _ => 6,
        };
        let mut args = vec![
            Value::Opt(st.clone()),
            Value::scalar(todo as f64),
            Value::Real(b.clone()),
            Value::scalar(MISSING),
        ];
        if n_args >= 5 {
            args.push(Value::Real(Mat::empty()));
        }
        if n_args >= 6 {
            args.push(Value::Real(Mat::empty()));
        }
        let (_, finals) = self.call_named(evaluator, args, h)?;
        if is_lf {
            let lng_val = match finals.get(3) {
                Some(Some(Value::Real(m))) => m,
                _ => return Ok((MISSING, None, None, None)),
            };
            let lnf = {
                let s = st.borrow();
                let w = s.w(lng_val.r);
                let mut tot = 0.0;
                for i in 0..lng_val.d.len() {
                    let wi = if lng_val.c == 1 && i < w.len() { w[i] } else { 1.0 };
                    if is_miss(lng_val.d[i]) || !lng_val.d[i].is_finite() {
                        tot = MISSING;
                        break;
                    }
                    tot += wi * lng_val.d[i];
                }
                tot
            };
            let (g, sc_mat) = if todo >= 1 && n_args >= 5 {
                match finals.get(4) {
                    Some(Some(Value::Real(sm))) if !sm.d.is_empty() => {
                        let s = st.borrow();
                        let (g, sc) = Self::compute_lf_gradient_and_scores(&s, sm)?;
                        (Some(g), Some(sc))
                    }
                    _ => (None, None),
                }
            } else {
                (None, None)
            };
            let hh = if todo == 2 && n_args >= 6 {
                match finals.get(5) {
                    Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
                    _ => None,
                }
            } else {
                None
            };
            Ok((lnf, g, hh, sc_mat))
        } else {
            let lnf = match finals.get(3) {
                Some(Some(Value::Real(m))) if m.d.len() == 1 => m.d[0],
                _ => MISSING,
            };
            let g = if todo >= 1 {
                match finals.get(4) {
                    Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
                    _ => None,
                }
            } else {
                None
            };
            let hh = if todo == 2 {
                match finals.get(5) {
                    Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
                    _ => None,
                }
            } else {
                None
            };
            Ok((lnf, g, hh, None))
        }
    }

    fn eval_opt_full(
        &mut self,
        st: &Rc<RefCell<MoptState>>,
        evaluator: &str,
        etype: &str,
        b: &Mat,
        h: &mut dyn Host,
    ) -> R<(f64, Mat, Mat, Option<Mat>)> {
        let k = b.d.len();
        let (lnf, g_opt, h_opt, sc_opt) = self.eval_opt(st, evaluator, etype, b, 2, h)?;
        if is_miss(lnf) || !lnf.is_finite() {
            return Ok((MISSING, Mat::filled(1, k, MISSING), Mat::filled(k, k, MISSING), None));
        }
        let g = match g_opt {
            Some(g) => g,
            None => {
                let mut gd = vec![0.0; k];
                for j in 0..k {
                    let eps = 1e-6 * b.d[j].abs().max(1.0);
                    let mut bp = b.d.clone();
                    let mut bm = b.d.clone();
                    bp[j] += eps;
                    bm[j] -= eps;
                    let (fp, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bp), 0, h)?;
                    let (fm, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bm), 0, h)?;
                    gd[j] = (fp - fm) / (2.0 * eps);
                }
                Mat::row(gd)
            }
        };
        let hh = match h_opt {
            Some(hm) => hm,
            None => {
                let mut hd = vec![0.0; k * k];
                let has_analytic_g = matches!(etype, "d1" | "lf1");
                if has_analytic_g {
                    for j in 0..k {
                        let eps = 1e-6 * b.d[j].abs().max(1.0);
                        let mut bp = b.d.clone();
                        let mut bm = b.d.clone();
                        bp[j] += eps;
                        bm[j] -= eps;
                        let (_, gp, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bp), 1, h)?;
                        let (_, gm, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bm), 1, h)?;
                        if let (Some(gp), Some(gm)) = (gp, gm) {
                            for i in 0..k {
                                hd[i * k + j] = (gp.d[i] - gm.d[i]) / (2.0 * eps);
                            }
                        }
                    }
                    // Symmetrize.
                    for i in 0..k {
                        for j in (i + 1)..k {
                            let avg = 0.5 * (hd[i * k + j] + hd[j * k + i]);
                            hd[i * k + j] = avg;
                            hd[j * k + i] = avg;
                        }
                    }
                } else {
                    for i in 0..k {
                        let hi = 1e-5 * b.d[i].abs().max(1.0);
                        for j in i..k {
                            let hj = 1e-5 * b.d[j].abs().max(1.0);
                            if i == j {
                                let mut bp = b.d.clone();
                                let mut bm = b.d.clone();
                                bp[i] += hi;
                                bm[i] -= hi;
                                let (fp, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bp), 0, h)?;
                                let (fm, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bm), 0, h)?;
                                hd[i * k + i] = (fp - 2.0 * lnf + fm) / (hi * hi);
                            } else {
                                let mut bpp = b.d.clone();
                                let mut bpm = b.d.clone();
                                let mut bmp = b.d.clone();
                                let mut bmm = b.d.clone();
                                bpp[i] += hi; bpp[j] += hj;
                                bpm[i] += hi; bpm[j] -= hj;
                                bmp[i] -= hi; bmp[j] += hj;
                                bmm[i] -= hi; bmm[j] -= hj;
                                let (fpp, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bpp), 0, h)?;
                                let (fpm, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bpm), 0, h)?;
                                let (fmp, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bmp), 0, h)?;
                                let (fmm, _, _, _) = self.eval_opt(st, evaluator, etype, &Mat::row(bmm), 0, h)?;
                                let val = (fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                                hd[i * k + j] = val;
                                hd[j * k + i] = val;
                            }
                        }
                    }
                }
                Mat { r: k, c: k, d: hd }
            }
        };
        Ok((lnf, g, hh, sc_opt))
    }

    pub fn moptimize_run_handle(&mut self, st: &Rc<RefCell<MoptState>>, h: &mut dyn Host) -> R<()> {
        self.moptimize_run(st, h)
    }

    fn moptimize_run(&mut self, st: &Rc<RefCell<MoptState>>, h: &mut dyn Host) -> R<()> {
        let (evaluator, etype, k, maxiter, mut b, fixed, vce_type, cluster_ids, weights) = {
            let s = st.borrow();
            let ev = s
                .evaluator
                .clone()
                .ok_or_else(|| rc_err(3498, "moptimize(): evaluator not set"))?;
            let k = s.total_params()?;
            let b0 = s.initial_b()?;
            let mut fixed = vec![false; k];
            for &(idx, _) in &s.constraints {
                if idx < k {
                    fixed[idx] = true;
                }
            }
            let n = s.infer_n_obs();
            (
                ev,
                s.etype.clone(),
                k,
                s.maxiter.min(1000),
                b0,
                fixed,
                s.vce_type.clone(),
                s.cluster_ids.clone(),
                s.w(n),
            )
        };
        let (mut lnf, mut g, mut hess, mut scores) =
            self.eval_opt_full(st, &evaluator, &etype, &b, h)?;
        if is_miss(lnf) || !lnf.is_finite() {
            return Err(rc_err(430, "initial values not feasible"));
        }
        let mut converged = false;
        let mut iters = 0usize;
        for it in 0..maxiter {
            let dir = ascent_direction(&g.d, &hess, &fixed);
            let nr: f64 = dir.iter().zip(&g.d).map(|(d, gv)| d * gv).sum();
            let gnorm: f64 = g
                .d
                .iter()
                .enumerate()
                .filter(|(i, _)| !fixed[*i])
                .map(|(_, gv)| gv * gv)
                .sum::<f64>()
                .sqrt();
            if (nr.is_finite() && nr.abs() < 1e-12) || gnorm < 1e-11 {
                converged = true;
                break;
            }
            // Backtracking step halving
            let mut step = 1.0;
            let mut accepted = false;
            for _ in 0..60 {
                let mut cand_v = Vec::with_capacity(k);
                for j in 0..k {
                    cand_v.push(if fixed[j] { b.d[j] } else { b.d[j] + step * dir[j] });
                }
                let cand = Mat::row(cand_v);
                let (l2, _, _, _) = self.eval_opt(st, &evaluator, &etype, &cand, 0, h)?;
                if !is_miss(l2) && l2.is_finite() && l2 >= lnf - 1e-14 * lnf.abs().max(1.0) {
                    let (l3, g3, h3, sc3) =
                        self.eval_opt_full(st, &evaluator, &etype, &cand, h)?;
                    if !is_miss(l3) && l3.is_finite() {
                        let dnorm = cand
                            .d
                            .iter()
                            .zip(&b.d)
                            .map(|(a, c)| (a - c).abs() / c.abs().max(1.0))
                            .fold(0.0f64, f64::max);
                        let vdiff = (l3 - lnf).abs() / lnf.abs().max(1.0);
                        b = cand;
                        lnf = l3;
                        g = g3;
                        hess = h3;
                        scores = sc3;
                        accepted = true;
                        iters = it + 1;
                        if dnorm < 1e-12 && vdiff < 1e-14 && nr.abs() < 1e-12 {
                            converged = true;
                        }
                        break;
                    }
                }
                step *= 0.5;
            }
            if converged {
                break;
            }
            if !accepted {
                // Check if already at a flat optimum
                if nr.abs() < 1e-6 || gnorm < 1e-5 {
                    converged = true;
                }
                break;
            }
        }
        if maxiter == 0 {
            converged = true;
        }
        let mut v = sym_neg_inv_constrained(&hess, &fixed)?;
        // Apply robust / cluster sandwich VCE when observation-level scores are available
        if (vce_type == "robust" || vce_type == "cluster") && scores.is_some() {
            if let Some(sc) = &scores {
                let n = sc.r;
                let mut meat = vec![0.0; k * k];
                if vce_type == "cluster" {
                    if let Some(cids) = &cluster_ids {
                        let mut by_c: std::collections::BTreeMap<i64, Vec<f64>> =
                            std::collections::BTreeMap::new();
                        for i in 0..n.min(cids.len()) {
                            let wi = weights.get(i).copied().unwrap_or(1.0);
                            let entry = by_c.entry(cids[i]).or_insert_with(|| vec![0.0; k]);
                            for j in 0..k {
                                entry[j] += wi * sc.at(i, j);
                            }
                        }
                        let nc = by_c.len() as f64;
                        let mult = if nc > 1.0 { nc / (nc - 1.0) } else { 1.0 };
                        for sv in by_c.values() {
                            for a in 0..k {
                                for c in 0..k {
                                    meat[a * k + c] += mult * sv[a] * sv[c];
                                }
                            }
                        }
                    }
                } else {
                    let mult = if n > 1 { n as f64 / (n - 1) as f64 } else { 1.0 };
                    for i in 0..n {
                        let wi = weights.get(i).copied().unwrap_or(1.0);
                        for a in 0..k {
                            for c in 0..k {
                                meat[a * k + c] += mult * wi * wi * sc.at(i, a) * sc.at(i, c);
                            }
                        }
                    }
                }
                // V = B * meat * B
                let mut tmp = vec![0.0; k * k];
                for i in 0..k {
                    for j in 0..k {
                        let mut s = 0.0;
                        for l in 0..k {
                            s += v.at(i, l) * meat[l * k + j];
                        }
                        tmp[i * k + j] = s;
                    }
                }
                let mut sand = vec![0.0; k * k];
                for i in 0..k {
                    for j in 0..k {
                        let mut s = 0.0;
                        for l in 0..k {
                            s += tmp[i * k + l] * v.at(l, j);
                        }
                        sand[i * k + j] = s;
                    }
                }
                v = Mat { r: k, c: k, d: sand };
            }
        }
        let mut s = st.borrow_mut();
        s.coefs = Some(b);
        s.v = Some(v);
        s.gradient = Some(g);
        s.hessian = Some(hess);
        s.scores = scores;
        s.converged = converged;
        s.value = lnf;
        s.iterations = iters;
        s.returncode = if converged { 0 } else { 430 };
        Ok(())
    }

    /// `[M-5] optimize()` dispatcher (`optimize_init*`, `optimize`, `_optimize`, `optimize_result_*`).
    pub(super) fn optimize_dispatch(
        &mut self,
        name: &str,
        vals: Vec<Value>,
        h: &mut dyn Host,
    ) -> R<Value> {
        if name == "optimize_init" {
            return Ok(Value::Opt(Rc::new(RefCell::new(MoptState {
                etype: "d0".to_string(),
                maxiter: 16000,
                ptol: 1e-6,
                vtol: 1e-7,
                nrtol: 1e-5,
                ..Default::default()
            }))));
        }
        let st = state(
            vals.first()
                .ok_or_else(|| rc_err(3001, format!("{name}(): handle missing")))?,
        )?;
        match name {
            "optimize_init_evaluator" => {
                if vals.len() == 1 {
                    return Ok(match &st.borrow().evaluator {
                        Some(f) => Value::Func(f.clone()),
                        None => Value::Ptr(None),
                    });
                }
                st.borrow_mut().evaluator = Some(match vals.get(1) {
                    Some(Value::Func(f)) => f.clone(),
                    Some(Value::Str(s)) if s.d.len() == 1 => s.d[0].clone(),
                    _ => return Err(rc_err(3250, "optimize_init_evaluator(): function pointer expected")),
                });
                Ok(Value::Void)
            }
            "optimize_init_evaluatortype" => {
                if vals.len() == 1 {
                    return Ok(Value::string(st.borrow().etype.clone()));
                }
                st.borrow_mut().etype = vals[1].text()?.to_ascii_lowercase();
                Ok(Value::Void)
            }
            "optimize_init_which" => {
                if vals.len() == 1 {
                    return Ok(Value::string(
                        if st.borrow().minimize { "min" } else { "max" }.to_string(),
                    ));
                }
                let w = vals[1].text()?.to_ascii_lowercase();
                st.borrow_mut().minimize = w == "min";
                Ok(Value::Void)
            }
            "optimize_init_params" => {
                if vals.len() == 1 {
                    return Ok(Value::Real(
                        st.borrow().b0.clone().unwrap_or_else(Mat::empty),
                    ));
                }
                st.borrow_mut().b0 = Some(vals[1].mat()?.clone());
                Ok(Value::Void)
            }
            "optimize_init_argument" => {
                let idx = vals
                    .get(1)
                    .ok_or_else(|| rc_err(3001, "optimize_init_argument(): index missing"))?
                    .num()? as usize;
                if idx == 0 {
                    return Err(rc_err(3300, "optimize_init_argument(): index must be >= 1"));
                }
                let mut s = st.borrow_mut();
                if vals.len() == 2 {
                    return Ok(s
                        .extra_args
                        .get(idx - 1)
                        .and_then(|v| v.clone())
                        .unwrap_or_else(|| Value::Real(Mat::empty())));
                }
                if s.extra_args.len() < idx {
                    s.extra_args.resize(idx, None);
                }
                s.extra_args[idx - 1] = Some(vals[2].clone());
                Ok(Value::Void)
            }
            "optimize_init_conv_maxiter" => {
                if vals.len() == 1 {
                    return Ok(Value::scalar(st.borrow().maxiter as f64));
                }
                let n = vals[1].num()?;
                if !is_miss(n) && n >= 0.0 {
                    st.borrow_mut().maxiter = n as usize;
                }
                Ok(Value::Void)
            }
            "optimize_init_conv_ptol" => {
                if vals.len() == 1 {
                    return Ok(Value::scalar(st.borrow().ptol));
                }
                let x = vals[1].num()?;
                if !is_miss(x) {
                    st.borrow_mut().ptol = x;
                }
                Ok(Value::Void)
            }
            "optimize_init_conv_vtol" => {
                if vals.len() == 1 {
                    return Ok(Value::scalar(st.borrow().vtol));
                }
                let x = vals[1].num()?;
                if !is_miss(x) {
                    st.borrow_mut().vtol = x;
                }
                Ok(Value::Void)
            }
            "optimize_init_conv_nrtol" => {
                if vals.len() == 1 {
                    return Ok(Value::scalar(st.borrow().nrtol));
                }
                let x = vals[1].num()?;
                if !is_miss(x) {
                    st.borrow_mut().nrtol = x;
                }
                Ok(Value::Void)
            }
            "optimize_init_conv_ignorenrtol" => {
                if vals.len() == 1 {
                    return Ok(Value::string(
                        if st.borrow().ignore_nrtol { "on" } else { "off" }.to_string(),
                    ));
                }
                let t = vals[1].text()?.to_ascii_lowercase();
                st.borrow_mut().ignore_nrtol = t == "on";
                Ok(Value::Void)
            }
            "optimize_init_tracelevel" => {
                if vals.len() >= 2 {
                    let t = vals[1].text()?.to_ascii_lowercase();
                    if !matches!(
                        t.as_str(),
                        "" | "none" | "value" | "tolerance" | "step" | "paramdiffs" | "params"
                            | "gradient" | "hessian"
                    ) {
                        return Err(rc_err(3498, format!("invalid tracelevel '{t}'")));
                    }
                }
                Ok(Value::Void)
            }
            "optimize_init_technique"
            | "optimize_init_singularhmethod"
            | "optimize_init_singularHmethod"
            | "optimize_init_conv_warning"
            | "optimize_init_valueid"
            | "optimize_init_nmsimplexdeltas"
            | "optimize_init_verbose"
            | "optimize_init_colstripe"
            | "optimize_init_constraints"
            | "optimize_init_trace_value"
            | "optimize_init_trace_params"
            | "optimize_init_trace_gradient"
            | "optimize_init_trace_hessian"
            | "optimize_init_trace_step"
            | "optimize_init_trace_tol"
            | "optimize_init_trace_dots" => Ok(Value::Void),
            "optimize" | "_optimize" => {
                let res = self.optimize_run(&st, h);
                match res {
                    Ok(()) => {
                        let b = st.borrow().coefs.clone().unwrap_or_else(Mat::empty);
                        if name == "_optimize" {
                            Ok(Value::scalar(st.borrow().errorcode as f64))
                        } else {
                            Ok(Value::Real(b))
                        }
                    }
                    Err(e) => {
                        let (msg, code) = crate::errors::split_rc(&e);
                        let rc = code.unwrap_or(430);
                        {
                            let mut s = st.borrow_mut();
                            s.errorcode = 1;
                            s.errortext = msg.to_string();
                            s.returncode = rc;
                        }
                        if name == "_optimize" {
                            Ok(Value::scalar(1.0))
                        } else {
                            Err(e)
                        }
                    }
                }
            }
            "optimize_result_params" => Ok(Value::Real(
                st.borrow().coefs.clone().unwrap_or_else(Mat::empty),
            )),
            "optimize_result_value" => Ok(Value::scalar(st.borrow().value)),
            "optimize_result_gradient" => Ok(Value::Real(
                st.borrow().gradient.clone().unwrap_or_else(Mat::empty),
            )),
            "optimize_result_Hessian" | "optimize_result_hessian" => Ok(Value::Real(
                st.borrow().hessian.clone().unwrap_or_else(Mat::empty),
            )),
            "optimize_result_V" | "optimize_result_v" => Ok(Value::Real(
                st.borrow().v.clone().unwrap_or_else(Mat::empty),
            )),
            "optimize_result_converged" => Ok(Value::scalar(
                if st.borrow().converged { 1.0 } else { 0.0 },
            )),
            "optimize_result_iterations" => Ok(Value::scalar(st.borrow().iterations as f64)),
            "optimize_result_errorcode" => Ok(Value::scalar(st.borrow().errorcode as f64)),
            "optimize_result_errortext" => Ok(Value::string(st.borrow().errortext.clone())),
            "optimize_result_returncode" => Ok(Value::scalar(st.borrow().returncode as f64)),
            _ => Err(rc_err(3499, format!("{name}(): not implemented"))),
        }
    }

    fn eval_optimize(
        &mut self,
        evaluator: &str,
        extra: &[Value],
        p: &Mat,
        todo: i32,
        h: &mut dyn Host,
    ) -> R<(f64, Option<Mat>, Option<Mat>)> {
        let mut args = Vec::with_capacity(5 + extra.len());
        args.push(Value::scalar(todo as f64));
        args.push(Value::Real(p.clone()));
        for x in extra {
            args.push(x.clone());
        }
        let v_idx = args.len();
        args.push(Value::scalar(MISSING));
        args.push(Value::Real(Mat::empty()));
        args.push(Value::Real(Mat::empty()));
        let (_, finals) = self.call_named(evaluator, args, h)?;
        let val = match finals.get(v_idx) {
            Some(Some(Value::Real(m))) if m.d.len() == 1 => m.d[0],
            _ => MISSING,
        };
        let g = match finals.get(v_idx + 1) {
            Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
            _ => None,
        };
        let hh = match finals.get(v_idx + 2) {
            Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
            _ => None,
        };
        Ok((val, g, hh))
    }

    fn optimize_run(&mut self, st: &Rc<RefCell<MoptState>>, h: &mut dyn Host) -> R<()> {
        let (evaluator, etype, minimize, extra, maxiter, ptol, vtol, nrtol, ignore_nrtol, mut b) = {
            let s = st.borrow();
            let ev = s
                .evaluator
                .clone()
                .ok_or_else(|| rc_err(3498, "optimize(): evaluator not set"))?;
            let b0 = s
                .b0
                .clone()
                .ok_or_else(|| rc_err(3498, "optimize(): initial parameters not set"))?;
            let extra: Vec<Value> = s
                .extra_args
                .iter()
                .map(|x| x.clone().unwrap_or_else(|| Value::Real(Mat::empty())))
                .collect();
            (
                ev,
                s.etype.clone(),
                s.minimize,
                extra,
                s.maxiter.min(2000),
                s.ptol.max(1e-12),
                s.vtol.max(1e-14),
                s.nrtol.max(1e-12),
                s.ignore_nrtol,
                Mat::row(b0.d.clone()),
            )
        };
        let k = b.d.len();
        let sign = if minimize { -1.0 } else { 1.0 }; // maximize `sign * val`
        let eval_full = |this: &mut Self, p: &Mat, h: &mut dyn Host| -> R<(f64, Mat, Mat)> {
            let todo = if etype.starts_with("d2") {
                2
            } else if etype.starts_with("d1") {
                1
            } else {
                0
            };
            let (v0, g_opt, h_opt) = this.eval_optimize(&evaluator, &extra, p, todo, h)?;
            if is_miss(v0) || !v0.is_finite() {
                return Ok((MISSING, Mat::filled(1, k, 0.0), Mat::filled(k, k, 0.0)));
            }
            let gm = if let Some(g) = g_opt {
                g
            } else {
                let mut gd = vec![0.0; k];
                for j in 0..k {
                    let eps = 1e-6 * p.d[j].abs().max(1.0);
                    let mut pp = p.clone();
                    pp.d[j] += eps;
                    let (vp, _, _) = this.eval_optimize(&evaluator, &extra, &pp, 0, h)?;
                    let mut pm = p.clone();
                    pm.d[j] -= eps;
                    let (vm, _, _) = this.eval_optimize(&evaluator, &extra, &pm, 0, h)?;
                    gd[j] = (vp - vm) / (2.0 * eps);
                }
                Mat::row(gd)
            };
            let hm = if let Some(hh) = h_opt {
                hh
            } else {
                let mut hd = vec![0.0; k * k];
                for j in 0..k {
                    let eps = 1e-5 * p.d[j].abs().max(1.0);
                    let mut pp = p.clone();
                    pp.d[j] += eps;
                    let (_, gp, _) = this.eval_optimize(&evaluator, &extra, &pp, 1, h)?;
                    let mut pm = p.clone();
                    pm.d[j] -= eps;
                    let (_, gm2, _) = this.eval_optimize(&evaluator, &extra, &pm, 1, h)?;
                    if let (Some(gp), Some(gm2)) = (gp, gm2) {
                        for i in 0..k {
                            hd[i * k + j] = (gp.d[i] - gm2.d[i]) / (2.0 * eps);
                        }
                    }
                }
                for i in 0..k {
                    for j in (i + 1)..k {
                        let avg = 0.5 * (hd[i * k + j] + hd[j * k + i]);
                        hd[i * k + j] = avg;
                        hd[j * k + i] = avg;
                    }
                }
                Mat { r: k, c: k, d: hd }
            };
            Ok((v0, gm, hm))
        };

        let (mut val, mut gm, mut hm) = eval_full(self, &b, h)?;
        if is_miss(val) || !val.is_finite() {
            return Err(rc_err(430, "initial values not feasible"));
        }
        let mut converged = false;
        let mut iters = 0usize;
        for it in 0..maxiter.max(1) {
            // Maximize `sign * val`: scaled gradient `sg = sign * g`, negated Hessian `nh = -sign * H`.
            let sg: Vec<f64> = gm.d.iter().map(|x| sign * x).collect();
            let mut nh_d: Vec<f64> = hm.d.iter().map(|x| -sign * x).collect();
            let g_norm = sg.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
            if g_norm < 1e-12 {
                converged = true;
                break;
            }
            // Solve `nh * dir = sg` via invsym, falling back to LM damping if non-ascent.
            let mut dir = vec![0.0; k];
            let mut lambda = 0.0_f64;
            for attempt in 0..10 {
                let mut mat_d = nh_d.clone();
                if lambda > 0.0 {
                    for i in 0..k {
                        mat_d[i * k + i] += lambda;
                    }
                }
                let inv = invsym(&Mat { r: k, c: k, d: mat_d })?;
                for i in 0..k {
                    let mut sum = 0.0;
                    for j in 0..k {
                        sum += inv.at(i, j) * sg[j];
                    }
                    dir[i] = sum;
                }
                let dot: f64 = dir.iter().zip(&sg).map(|(d, g)| d * g).sum();
                if dot > 0.0 && dir.iter().all(|x| x.is_finite()) {
                    break;
                }
                if attempt == 9 {
                    dir = sg.clone();
                    break;
                }
                let diag_max = (0..k)
                    .map(|i| nh_d[i * k + i].abs())
                    .fold(1.0_f64, f64::max);
                lambda = if lambda == 0.0 {
                    1e-3 * diag_max
                } else {
                    lambda * 10.0
                };
            }
            let nr: f64 = dir.iter().zip(&sg).map(|(d, g)| d * g).sum();
            if !ignore_nrtol && nr.abs() < nrtol {
                converged = true;
                break;
            }
            let mut step = 1.0_f64;
            let mut accepted = false;
            let mut next_b = b.clone();
            let mut next_val = val;
            for _ in 0..60 {
                let cand = Mat::row(b.d.iter().zip(&dir).map(|(x, d)| x + step * d).collect());
                let (v2, _, _) = self.eval_optimize(&evaluator, &extra, &cand, 0, h)?;
                if !is_miss(v2) && v2.is_finite() && sign * v2 >= sign * val - 1e-15 * val.abs() {
                    next_b = cand;
                    next_val = v2;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            iters = it + 1;
            if !accepted {
                // Already at local optimum if gradient is tiny or step cannot improve.
                if g_norm < 1e-5 {
                    converged = true;
                }
                break;
            }
            let p_diff = next_b
                .d
                .iter()
                .zip(&b.d)
                .map(|(a, c)| (a - c).abs() / (c.abs() + 1e-3))
                .fold(0.0_f64, f64::max);
            let v_diff = (next_val - val).abs() / (val.abs() + 1e-3);
            let (v3, g3, h3) = eval_full(self, &next_b, h)?;
            b = next_b;
            val = v3;
            gm = g3;
            hm = h3;
            if (p_diff <= ptol || v_diff <= vtol) && (ignore_nrtol || nr.abs() <= nrtol) {
                converged = true;
                break;
            }
            nh_d.clear();
        }
        let neg_h = Mat {
            r: hm.r,
            c: hm.c,
            d: hm.d.iter().map(|x| -sign * x).collect(),
        };
        let v_mat = invsym(&neg_h).unwrap_or_else(|_| Mat::filled(k, k, MISSING));
        let mut s = st.borrow_mut();
        s.coefs = Some(b);
        s.v = Some(v_mat);
        s.gradient = Some(gm);
        s.hessian = Some(hm);
        s.converged = converged;
        s.value = val;
        s.iterations = iters;
        s.errorcode = 0;
        s.errortext.clear();
        s.returncode = 0;
        Ok(())
    }

    /// `[M-5] deriv()` numerical differentiation dispatcher.
    pub(super) fn deriv_dispatch(&mut self, name: &str, vals: Vec<Value>, h: &mut dyn Host) -> R<Value> {
        if name == "deriv_init" {
            return Ok(Value::Opt(Rc::new(RefCell::new(MoptState {
                etype: "d".to_string(),
                ..Default::default()
            }))));
        }
        let st = match vals.first() {
            Some(Value::Opt(rc)) => Rc::clone(rc),
            _ => return Err(rc_err(3250, format!("{name}(): deriv handle expected"))),
        };
        match name {
            "deriv_init_evaluator" => {
                if vals.len() == 1 {
                    return Ok(st
                        .borrow()
                        .evaluator
                        .as_ref()
                        .map(|n| Value::Func(n.clone()))
                        .unwrap_or(Value::Ptr(None)));
                }
                match vals.get(1) {
                    Some(Value::Func(f)) => {
                        st.borrow_mut().evaluator = Some(f.clone());
                        Ok(Value::Void)
                    }
                    Some(Value::Str(s)) if s.d.len() == 1 => {
                        st.borrow_mut().evaluator = Some(s.d[0].clone());
                        Ok(Value::Void)
                    }
                    _ => Err(rc_err(3250, "deriv_init_evaluator(): function pointer expected")),
                }
            }
            "deriv_init_evaluatortype" => {
                if vals.len() == 1 {
                    return Ok(Value::string(st.borrow().etype.clone()));
                }
                let t = vals[1].text()?.to_ascii_lowercase();
                st.borrow_mut().etype = t;
                Ok(Value::Void)
            }
            "deriv_init_params" => {
                if vals.len() == 1 {
                    return Ok(Value::Real(st.borrow().b0.clone().unwrap_or_else(Mat::empty)));
                }
                st.borrow_mut().b0 = Some(vals[1].mat()?.clone());
                Ok(Value::Void)
            }
            "deriv_init_argument" => {
                let idx = vals
                    .get(1)
                    .ok_or_else(|| rc_err(3001, "deriv_init_argument(): index missing"))?
                    .num()? as usize;
                if idx == 0 {
                    return Err(rc_err(3300, "deriv_init_argument(): index must be >= 1"));
                }
                if vals.len() == 2 {
                    return Ok(st
                        .borrow()
                        .extra_args
                        .get(idx - 1)
                        .and_then(|x| x.clone())
                        .unwrap_or_else(|| Value::Real(Mat::empty())));
                }
                let mut s = st.borrow_mut();
                if s.extra_args.len() < idx {
                    s.extra_args.resize(idx, None);
                }
                s.extra_args[idx - 1] = Some(vals[2].clone());
                Ok(Value::Void)
            }
            "deriv_init_h"
            | "deriv_init_scale"
            | "deriv_init_bounds"
            | "deriv_init_verbose"
            | "deriv_init_search"
            | "deriv_init_weights" => Ok(Value::Void),
            "deriv" | "_deriv" => {
                let todo = vals.get(1).and_then(|v| v.num().ok()).unwrap_or(1.0) as i32;
                let res = self.deriv_run(&st, todo, h);
                match res {
                    Ok(out) => {
                        if name == "_deriv" {
                            Ok(Value::scalar(0.0))
                        } else {
                            Ok(Value::Real(out))
                        }
                    }
                    Err(e) => {
                        let (msg, code) = crate::errors::split_rc(&e);
                        let rc = code.unwrap_or(3498);
                        {
                            let mut s = st.borrow_mut();
                            s.errorcode = 1;
                            s.errortext = msg.to_string();
                            s.returncode = rc;
                        }
                        if name == "_deriv" {
                            Ok(Value::scalar(1.0))
                        } else {
                            Err(e)
                        }
                    }
                }
            }
            "deriv_result_value" => Ok(Value::Real(
                st.borrow().deriv_val.clone().unwrap_or_else(Mat::empty),
            )),
            "deriv_result_gradient" => Ok(Value::Real(
                st.borrow().gradient.clone().unwrap_or_else(Mat::empty),
            )),
            "deriv_result_Jacobian" | "deriv_result_jacobian" => Ok(Value::Real(
                st.borrow().jacobian.clone().unwrap_or_else(Mat::empty),
            )),
            "deriv_result_Hessian" | "deriv_result_hessian" => Ok(Value::Real(
                st.borrow().hessian.clone().unwrap_or_else(Mat::empty),
            )),
            "deriv_result_errorcode" => Ok(Value::scalar(st.borrow().errorcode as f64)),
            "deriv_result_errortext" => Ok(Value::string(st.borrow().errortext.clone())),
            "deriv_result_returncode" => Ok(Value::scalar(st.borrow().returncode as f64)),
            _ => Err(rc_err(3499, format!("{name}(): not implemented"))),
        }
    }

    fn eval_deriv_fn(
        &mut self,
        evaluator: &str,
        etype: &str,
        extra: &[Value],
        p: &Mat,
        h: &mut dyn Host,
    ) -> R<Mat> {
        let mut args = Vec::with_capacity(2 + extra.len());
        if etype == "d" || etype == "v" {
            // Standard `d` / `v` evaluator: `(params, [extra...], v)` (or if 1st arg is params directly).
            args.push(Value::Real(p.clone()));
            for x in extra {
                args.push(x.clone());
            }
            let v_idx = args.len();
            args.push(Value::Real(Mat::empty()));
            let (_, finals) = self.call_named(evaluator, args, h)?;
            match finals.get(v_idx) {
                Some(Some(Value::Real(m))) => Ok(m.clone()),
                _ => Ok(Mat::empty()),
            }
        } else {
            // `t` (vector-valued) evaluator: `void eval(params, [extra...], v)`
            args.push(Value::Real(p.clone()));
            for x in extra {
                args.push(x.clone());
            }
            let v_idx = args.len();
            args.push(Value::Real(Mat::empty()));
            let (_, finals) = self.call_named(evaluator, args, h)?;
            match finals.get(v_idx) {
                Some(Some(Value::Real(m))) => Ok(m.clone()),
                _ => Ok(Mat::empty()),
            }
        }
    }

    fn deriv_run(&mut self, st: &Rc<RefCell<MoptState>>, todo: i32, h: &mut dyn Host) -> R<Mat> {
        let (evaluator, etype, p, extra) = {
            let s = st.borrow();
            let ev = s
                .evaluator
                .clone()
                .ok_or_else(|| rc_err(3498, "deriv(): evaluator not set"))?;
            let p0 = s
                .b0
                .clone()
                .ok_or_else(|| rc_err(3498, "deriv(): parameters not set"))?;
            let extra: Vec<Value> = s
                .extra_args
                .iter()
                .map(|x| x.clone().unwrap_or_else(|| Value::Real(Mat::empty())))
                .collect();
            (ev, s.etype.clone(), p0, extra)
        };
        let f0 = self.eval_deriv_fn(&evaluator, &etype, &extra, &p, h)?;
        let k = p.d.len();
        let m = f0.d.len();
        if todo <= 0 {
            let mut s = st.borrow_mut();
            s.deriv_val = Some(f0.clone());
            if m == 1 {
                s.value = f0.d[0];
            }
            s.errorcode = 0;
            s.errortext.clear();
            s.returncode = 0;
            return Ok(f0);
        }
        // Central finite-difference Jacobian `J` (m x k): `J[i, j] = df_i / dp_j`
        let mut jac = Mat::filled(m, k, 0.0);
        for j in 0..k {
            let step = (p.d[j].abs() * 1e-6).max(1e-6);
            let mut p_hi = p.clone();
            let mut p_lo = p.clone();
            p_hi.d[j] += step;
            p_lo.d[j] -= step;
            let f_hi = self.eval_deriv_fn(&evaluator, &etype, &extra, &p_hi, h)?;
            let f_lo = self.eval_deriv_fn(&evaluator, &etype, &extra, &p_lo, h)?;
            for i in 0..m {
                let d_ij = if i < f_hi.d.len() && i < f_lo.d.len() {
                    (f_hi.d[i] - f_lo.d[i]) / (2.0 * step)
                } else {
                    MISSING
                };
                jac.d[i * k + j] = d_ij;
            }
        }
        if todo == 1 {
            let mut s = st.borrow_mut();
            s.deriv_val = Some(f0);
            s.jacobian = Some(jac.clone());
            s.gradient = Some(jac.clone());
            s.errorcode = 0;
            s.errortext.clear();
            s.returncode = 0;
            return Ok(jac);
        }
        // `todo >= 2`: central-difference Hessian for scalar evaluator (`m == 1`)
        let mut hess = Mat::filled(k, k, 0.0);
        let steps: Vec<f64> = (0..k).map(|j| (p.d[j].abs() * 1e-4).max(1e-4)).collect();
        for i in 0..k {
            let mut p_hi = p.clone();
            let mut p_lo = p.clone();
            p_hi.d[i] += steps[i];
            p_lo.d[i] -= steps[i];
            let f_hi = self.eval_deriv_fn(&evaluator, &etype, &extra, &p_hi, h)?;
            let f_lo = self.eval_deriv_fn(&evaluator, &etype, &extra, &p_lo, h)?;
            let h_ii = (f_hi.d[0] - 2.0 * f0.d[0] + f_lo.d[0]) / (steps[i] * steps[i]);
            hess.d[i * k + i] = h_ii;
            for j in (i + 1)..k {
                let mut pp = p.clone();
                pp.d[i] += steps[i];
                pp.d[j] += steps[j];
                let mut pm = p.clone();
                pm.d[i] += steps[i];
                pm.d[j] -= steps[j];
                let mut mp = p.clone();
                mp.d[i] -= steps[i];
                mp.d[j] += steps[j];
                let mut mm = p.clone();
                mm.d[i] -= steps[i];
                mm.d[j] -= steps[j];
                let vpp = self.eval_deriv_fn(&evaluator, &etype, &extra, &pp, h)?.d[0];
                let vpm = self.eval_deriv_fn(&evaluator, &etype, &extra, &pm, h)?.d[0];
                let vmp = self.eval_deriv_fn(&evaluator, &etype, &extra, &mp, h)?.d[0];
                let vmm = self.eval_deriv_fn(&evaluator, &etype, &extra, &mm, h)?.d[0];
                let hij = (vpp - vpm - vmp + vmm) / (4.0 * steps[i] * steps[j]);
                hess.d[i * k + j] = hij;
                hess.d[j * k + i] = hij;
            }
        }
        let mut s = st.borrow_mut();
        s.deriv_val = Some(f0);
        s.jacobian = Some(jac);
        s.hessian = Some(hess.clone());
        s.errorcode = 0;
        s.errortext.clear();
        s.returncode = 0;
        Ok(hess)
    }
}
