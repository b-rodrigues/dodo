//! `moptimize()` for user-written d2 evaluators (Newton-Raphson with step halving).

#![allow(clippy::needless_range_loop)]

use std::cell::RefCell;
use std::rc::Rc;

use super::builtins::invsym;
use super::interp::{Host, Mata};
use super::value::{is_miss, Mat, Value, MISSING};
use crate::errors::rc_err;

type R<T> = Result<T, String>;

#[derive(Debug, Default)]
pub struct MoptState {
    pub evaluator: Option<String>,
    pub etype: String,
    pub depvar: Option<Mat>,
    pub indep: Option<Mat>,
    pub noconst: bool,
    pub weight: Option<Mat>,
    pub b0: Option<Mat>,
    pub maxiter: usize,
    pub coefs: Option<Mat>,
    pub v: Option<Mat>,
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
    fn design(&self) -> R<Mat> {
        let y = self
            .depvar
            .as_ref()
            .ok_or_else(|| rc_err(3498, "moptimize(): dependent variable not set"))?;
        let n = y.r;
        let x = match &self.indep {
            Some(x) => x.clone(),
            None => Mat::filled(n, 0, 0.0),
        };
        if x.r != n && !(x.r == 0 && x.c == 0) {
            return Err(rc_err(3200, "moptimize(): depvar and indepvars not conformable"));
        }
        let x = if x.r == 0 && x.c == 0 { Mat::filled(n, 0, 0.0) } else { x };
        if self.noconst {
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

fn check_eq(vals: &[Value], i: usize) -> R<()> {
    let e = vals.get(i).ok_or_else(|| rc_err(3001, "moptimize(): equation number missing"))?.num()?;
    if e as i64 != 1 {
        return Err(rc_err(3498, "moptimize(): only single-equation problems are supported"));
    }
    Ok(())
}

impl Mata {
    pub(super) fn moptimize_dispatch(&mut self, name: &str, vals: Vec<Value>, h: &mut dyn Host) -> R<Value> {
        if name == "moptimize_init" {
            return Ok(Value::Opt(Rc::new(RefCell::new(MoptState {
                etype: "lf".to_string(),
                maxiter: 16000,
                ..Default::default()
            }))));
        }
        let st = state(vals.first().ok_or_else(|| rc_err(3001, format!("{name}(): handle missing")))?)?;
        match name {
            "moptimize_init_evaluator" => {
                st.borrow_mut().evaluator = Some(match vals.get(1) {
                    Some(Value::Func(f)) => f.clone(),
                    Some(Value::Str(s)) if s.d.len() == 1 => s.d[0].clone(),
                    _ => return Err(rc_err(3250, "moptimize_init_evaluator(): function pointer expected")),
                });
                Ok(Value::Void)
            }
            "moptimize_init_evaluatortype" => {
                let t = vals[1].text()?;
                if t != "d2" {
                    return Err(rc_err(3498, format!("moptimize: evaluator type {t} is not implemented (only d2)")));
                }
                st.borrow_mut().etype = t;
                Ok(Value::Void)
            }
            "moptimize_init_depvar" => {
                check_eq(&vals, 1)?;
                st.borrow_mut().depvar = Some(vals[2].mat()?.clone());
                Ok(Value::Void)
            }
            "moptimize_init_eq_indepvars" => {
                check_eq(&vals, 1)?;
                match &vals[2] {
                    Value::Real(m) => st.borrow_mut().indep = Some(m.clone()),
                    _ => return Err(rc_err(3250, "moptimize_init_eq_indepvars(): matrix expected")),
                }
                Ok(Value::Void)
            }
            "moptimize_init_eq_cons" => {
                check_eq(&vals, 1)?;
                st.borrow_mut().noconst = vals[2].text()? == "off";
                Ok(Value::Void)
            }
            "moptimize_init_eq_coefs" => {
                check_eq(&vals, 1)?;
                st.borrow_mut().b0 = Some(vals[2].mat()?.clone());
                Ok(Value::Void)
            }
            "moptimize_init_weight" => {
                st.borrow_mut().weight = Some(vals[1].mat()?.clone());
                Ok(Value::Void)
            }
            "moptimize_init_weighttype" => {
                let t = vals[1].text()?;
                if t != "fweight" && t != "aweight" && t != "pweight" && t != "iweight" {
                    return Err(rc_err(3498, "moptimize_init_weighttype(): invalid weight type"));
                }
                Ok(Value::Void)
            }
            "moptimize_init_conv_maxiter" => {
                st.borrow_mut().maxiter = vals[1].num()? as usize;
                Ok(Value::Void)
            }
            // display-only knobs
            "moptimize_init_tracelevel"
            | "moptimize_init_conv_warning"
            | "moptimize_init_verbose"
            | "moptimize_init_search" => Ok(Value::Void),
            "moptimize" => {
                self.moptimize_run(&st, h)?;
                Ok(Value::Void)
            }
            "moptimize_result_coefs" => Ok(Value::Real(
                st.borrow().coefs.clone().ok_or_else(|| rc_err(3498, "moptimize_result_coefs(): no results"))?,
            )),
            "moptimize_result_V" => Ok(Value::Real(
                st.borrow().v.clone().ok_or_else(|| rc_err(3498, "moptimize_result_V(): no results"))?,
            )),
            "moptimize_result_converged" => Ok(Value::bool(st.borrow().converged)),
            "moptimize_result_value" => Ok(Value::scalar(st.borrow().value)),
            "moptimize_result_iterations" => Ok(Value::scalar(st.borrow().iterations as f64)),
            "moptimize_util_depvar" => {
                check_eq(&vals, 1)?;
                Ok(Value::Real(
                    st.borrow().depvar.clone().ok_or_else(|| rc_err(3498, "moptimize: depvar not set"))?,
                ))
            }
            "moptimize_util_xb" => {
                check_eq(&vals, 2)?;
                let s = st.borrow();
                let x = s.design()?;
                let b = vals[1].mat()?;
                if b.d.len() != x.c {
                    return Err(rc_err(3200, "moptimize_util_xb(): coefficient vector not conformable"));
                }
                let mut out = Vec::with_capacity(x.r);
                for i in 0..x.r {
                    out.push(super::value::fix(x.row_vec(i).iter().zip(&b.d).map(|(a, c)| a * c).sum()));
                }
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
                check_eq(&vals, 1)?;
                let s = st.borrow();
                let x = s.design()?;
                let sc = vals[2].mat()?;
                let w = s.w(x.r);
                let mut out = vec![0.0; x.c];
                for i in 0..x.r {
                    if is_miss(sc.d[i]) {
                        return Ok(Value::Real(Mat::filled(1, x.c, MISSING)));
                    }
                    for j in 0..x.c {
                        out[j] += w[i] * sc.d[i] * x.at(i, j);
                    }
                }
                Ok(Value::Real(Mat::row(out)))
            }
            "moptimize_util_matsum" => {
                check_eq(&vals, 1)?;
                check_eq(&vals, 2)?;
                let s = st.borrow();
                let x = s.design()?;
                let sc = vals[3].mat()?;
                let w = s.w(x.r);
                let k = x.c;
                let mut out = vec![0.0; k * k];
                for i in 0..x.r {
                    if is_miss(sc.d[i]) {
                        return Ok(Value::Real(Mat::filled(k, k, MISSING)));
                    }
                    let ws = w[i] * sc.d[i];
                    for a in 0..k {
                        let xa = x.at(i, a) * ws;
                        for b in 0..k {
                            out[a * k + b] += xa * x.at(i, b);
                        }
                    }
                }
                Ok(Value::Real(Mat { r: k, c: k, d: out }))
            }
            _ => Err(rc_err(3499, format!("{name}(): function not found"))),
        }
    }

    /// Evaluate the evaluator at `b`: returns (lnf, gradient 1xk, Hessian kxk).
    fn eval_opt(
        &mut self,
        st: &Rc<RefCell<MoptState>>,
        evaluator: &str,
        b: &Mat,
        todo: i32,
        h: &mut dyn Host,
    ) -> R<(f64, Option<Mat>, Option<Mat>)> {
        let args = vec![
            Value::Opt(st.clone()),
            Value::scalar(todo as f64),
            Value::Real(b.clone()),
            Value::scalar(MISSING),
            Value::Real(Mat::empty()),
            Value::Real(Mat::empty()),
        ];
        let (_, finals) = self.call_named(evaluator, args, h)?;
        let lnf = match finals.get(3) {
            Some(Some(Value::Real(m))) if m.d.len() == 1 => m.d[0],
            _ => MISSING,
        };
        let g = match finals.get(4) {
            Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
            _ => None,
        };
        let hh = match finals.get(5) {
            Some(Some(Value::Real(m))) if !m.d.is_empty() => Some(m.clone()),
            _ => None,
        };
        Ok((lnf, g, hh))
    }

    fn moptimize_run(&mut self, st: &Rc<RefCell<MoptState>>, h: &mut dyn Host) -> R<()> {
        let (evaluator, k, maxiter, mut b) = {
            let s = st.borrow();
            let ev = s
                .evaluator
                .clone()
                .ok_or_else(|| rc_err(3498, "moptimize(): evaluator not set"))?;
            let k = s.design()?.c;
            let b0 = s.b0.clone().unwrap_or_else(|| Mat::filled(1, k, 0.0));
            if b0.d.len() != k {
                return Err(rc_err(3200, "moptimize(): initial values not conformable"));
            }
            (ev, k, s.maxiter.min(1000), Mat::row(b0.d.clone()))
        };
        let (mut lnf, mut g, mut hess) = self.eval_opt(st, &evaluator, &b, 2, h)?;
        if is_miss(lnf) {
            return Err(rc_err(430, "initial values not feasible"));
        }
        let mut converged = false;
        let mut iters = 0usize;
        let neg_inv = |hm: &Mat| -> R<Mat> {
            // inverse of -H via invsym on the negated Hessian
            let neg = Mat { r: hm.r, c: hm.c, d: hm.d.iter().map(|x| -x).collect() };
            invsym(&neg)
        };
        for it in 0..maxiter.max(1) {
            let gm = g.clone().ok_or_else(|| rc_err(3498, "moptimize(): evaluator did not return a gradient"))?;
            let hm = hess.clone().ok_or_else(|| rc_err(3498, "moptimize(): evaluator did not return a Hessian"))?;
            let vinv = neg_inv(&hm)?;
            // Newton direction: V g'
            let mut dir = vec![0.0; k];
            for i in 0..k {
                for j in 0..k {
                    dir[i] += vinv.at(i, j) * gm.d[j];
                }
            }
            let nr: f64 = dir.iter().zip(&gm.d).map(|(d, g)| d * g).sum();
            if nr.abs() < 1e-12 {
                converged = true;
                break;
            }
            // step halving
            let mut step = 1.0;
            let mut accepted = false;
            for _ in 0..60 {
                let cand = Mat::row(b.d.iter().zip(&dir).map(|(x, d)| x + step * d).collect());
                let (l2, _, _) = self.eval_opt(st, &evaluator, &cand, 0, h)?;
                if !is_miss(l2) && l2 >= lnf - 1e-15 * lnf.abs() {
                    let (l3, g3, h3) = self.eval_opt(st, &evaluator, &cand, 2, h)?;
                    b = cand;
                    lnf = l3;
                    g = g3;
                    hess = h3;
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            iters = it + 1;
            if !accepted {
                break;
            }
        }
        let hm = hess.ok_or_else(|| rc_err(3498, "moptimize(): no Hessian"))?;
        let v = neg_inv(&hm)?;
        let mut s = st.borrow_mut();
        s.coefs = Some(b);
        s.v = Some(v);
        s.converged = converged;
        s.value = lnf;
        s.iterations = iters;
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
