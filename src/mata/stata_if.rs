//! Mata <-> Stata interface functions (`st_view`, `st_data`, `st_store`, `st_matrix`, ...).

use super::interp::{Host, Mata};
use super::value::{ext_missing, is_miss, Mat, SMat, Value, MISSING};
use crate::errors::rc_err;
use crate::matrix::StataMatrix;

type R<T> = Result<T, String>;

fn rows_arg(h: &dyn Host, i: &Value) -> R<Option<Vec<usize>>> {
    match i {
        Value::Real(m) => {
            if m.d.is_empty() {
                if m.r == 0 && m.c == 0 {
                    return Ok(None);
                }
                return Ok(Some(Vec::new()));
            }
            if m.d.len() == 1 && is_miss(m.d[0]) {
                return Ok(None);
            }
            // In Mata `[M-5] st_data()`/`st_store()`/`st_view()`, a `k x 2` matrix
            // (including a `1 x 2` row vector `(start, end)`) specifies inclusive
            // observation ranges; `.` in col 1 means 1 and `.` in col 2 means N.
            if m.c == 2 && m.r >= 1 {
                let nobs = h.nobs();
                let mut out = Vec::new();
                for r in 0..m.r {
                    let raw_a = m.at(r, 0);
                    let raw_b = m.at(r, 1);
                    let a = if is_miss(raw_a) {
                        1usize
                    } else if raw_a < 1.0 {
                        return Err(rc_err(3300, "st_data(): observation number out of range"));
                    } else {
                        raw_a.trunc() as usize
                    };
                    let b = if is_miss(raw_b) {
                        nobs
                    } else if raw_b < 0.0 {
                        return Err(rc_err(3300, "st_data(): observation number out of range"));
                    } else {
                        raw_b.trunc() as usize
                    };
                    if a <= b && b > 0 {
                        if b > nobs {
                            return Err(rc_err(3300, "st_data(): observation number out of range"));
                        }
                        for idx in a..=b {
                            out.push(idx - 1);
                        }
                    }
                }
                return Ok(Some(out));
            }
            let mut out = Vec::with_capacity(m.d.len());
            for &x in &m.d {
                if is_miss(x) || x < 1.0 {
                    return Err(rc_err(3300, "st_data(): observation number out of range"));
                }
                out.push(x as usize - 1);
            }
            Ok(Some(out))
        }
        _ => Err(rc_err(3250, "st_data(): real observation index expected")),
    }
}

fn vars_arg(h: &dyn Host, j: &Value) -> R<Vec<String>> {
    match j {
        Value::Str(s) => {
            let mut out = Vec::new();
            for spec in &s.d {
                out.extend(h.varlist(spec)?);
            }
            Ok(out)
        }
        Value::Real(m) => {
            if m.d.len() == 1 && is_miss(m.d[0]) {
                let nv = h.nvars();
                let mut out = Vec::with_capacity(nv);
                for k in 1..=nv {
                    if let Some(name) = h.var_name(k) {
                        out.push(name);
                    }
                }
                return Ok(out);
            }
            let mut out = Vec::new();
            for &x in &m.d {
                let name = h
                    .var_name(x as usize)
                    .ok_or_else(|| rc_err(3300, "st_data(): variable index out of range"))?;
                out.push(name);
            }
            Ok(out)
        }
        _ => Err(rc_err(3250, "st_data(): varlist expected")),
    }
}

fn select_arg(h: &dyn Host, sel: Option<&Value>) -> R<Option<String>> {
    match sel {
        Some(Value::Str(s)) if s.d.len() == 1 && !s.d[0].is_empty() => Ok(Some(s.d[0].clone())),
        Some(Value::Real(m)) if m.d.len() == 1 && !is_miss(m.d[0]) && m.d[0] >= 1.0 => {
            let idx = m.d[0].trunc() as usize;
            let name = h
                .var_name(idx)
                .ok_or_else(|| rc_err(111, format!("selectvar index {idx} out of range")))?;
            Ok(Some(name))
        }
        _ => Ok(None),
    }
}

fn single_var_name(h: &dyn Host, val: &Value) -> R<String> {
    match val {
        Value::Str(_) => val.text(),
        Value::Real(_) => {
            let idx = val.num()?;
            if is_miss(idx) || idx < 1.0 {
                return Err(rc_err(111, "variable index out of range"));
            }
            h.var_name(idx as usize)
                .ok_or_else(|| rc_err(111, format!("variable index {} not found", idx as usize)))
        }
        _ => Err(rc_err(3250, "variable name or index expected")),
    }
}

pub type ViewArgs = (Option<Vec<usize>>, Vec<String>, Option<String>);

pub fn view_binding_args(
    h: &dyn Host,
    i: &Value,
    j: &Value,
    sel: Option<&Value>,
) -> R<ViewArgs> {
    let rows = rows_arg(h, i)?;
    let vars = vars_arg(h, j)?;
    let select = select_arg(h, sel)?;
    Ok((rows, vars, select))
}

fn matrix_to_mat(m: &StataMatrix) -> Mat {
    Mat {
        r: m.rows,
        c: m.cols,
        d: m.data.iter().map(|&x| if x.is_nan() { MISSING } else { x }).collect(),
    }
}

fn eq_label(s: &str) -> String {
    if s == "_" {
        String::new()
    } else {
        s.to_string()
    }
}

pub(super) fn call(m: &mut Mata, name: &str, vals: Vec<Value>, h: &mut dyn Host) -> R<Value> {
    let v = &vals;
    match name {
        "st_data" | "st_sdata" => {
            if v.len() < 2 {
                return Err(rc_err(3001, format!("{name}(): too few arguments")));
            }
            let rows = rows_arg(h, &v[0])?;
            let vars = vars_arg(h, &v[1])?;
            let select = select_arg(h, v.get(2))?;
            if name == "st_data" {
                Ok(Value::Real(h.st_data(rows.as_deref(), &vars, select.as_deref())?))
            } else {
                Ok(Value::Str(h.st_sdata(rows.as_deref(), &vars, select.as_deref())?))
            }
        }
        "st_store" | "st_sstore" => {
            if v.len() != 3 && v.len() != 4 {
                return Err(rc_err(3001, format!("{name}(): 3 or 4 arguments expected")));
            }
            let rows = rows_arg(h, &v[0])?;
            let vars = vars_arg(h, &v[1])?;
            let (select, data_arg) = if v.len() == 4 {
                (select_arg(h, Some(&v[2]))?, &v[3])
            } else {
                (None, &v[2])
            };
            if name == "st_store" {
                h.st_store(rows.as_deref(), &vars, select.as_deref(), data_arg.mat()?)?;
            } else {
                h.st_sstore(rows.as_deref(), &vars, select.as_deref(), data_arg.smat()?)?;
            }
            Ok(Value::Void)
        }
        "_st_data" | "_st_sdata" => {
            if v.len() != 2 {
                return Err(rc_err(3001, format!("{name}(): 2 arguments expected")));
            }
            let obs = v[0].num()?;
            if is_miss(obs) || obs < 1.0 {
                return Err(rc_err(3300, format!("{name}(): observation number out of range")));
            }
            let row = [obs.trunc() as usize - 1];
            let vname = single_var_name(h, &v[1])?;
            if name == "_st_data" {
                let m = h.st_data(Some(&row), &[vname], None)?;
                Ok(Value::Real(Mat::scalar(m.d.first().copied().unwrap_or(MISSING))))
            } else {
                let m = h.st_sdata(Some(&row), &[vname], None)?;
                Ok(Value::Str(SMat::scalar(m.d.into_iter().next().unwrap_or_default())))
            }
        }
        "_st_store" | "_st_sstore" => {
            if v.len() != 3 {
                return Err(rc_err(3001, format!("{name}(): 3 arguments expected")));
            }
            let obs = v[0].num()?;
            if is_miss(obs) || obs < 1.0 {
                return Err(rc_err(3300, format!("{name}(): observation number out of range")));
            }
            let row = [obs.trunc() as usize - 1];
            let vname = single_var_name(h, &v[1])?;
            if name == "_st_store" {
                let val = v[2].num()?;
                h.st_store(Some(&row), &[vname], None, &Mat::scalar(val))?;
            } else {
                let val = v[2].text()?;
                h.st_sstore(Some(&row), &[vname], None, &SMat::scalar(val))?;
            }
            Ok(Value::Void)
        }
        "st_dir" => {
            if v.len() < 3 || v.len() > 4 {
                return Err(rc_err(3001, "st_dir(): 3 or 4 arguments expected"));
            }
            let scope = v[0].text()?;
            let cat = v[1].text()?;
            let pat = v[2].text()?;
            let names = h.st_dir(&scope, &cat, &pat);
            let r = names.len();
            let c = if r == 0 { 0 } else { 1 };
            Ok(Value::Str(SMat { r, c, d: names }))
        }
        "_st_addvar" | "st_addvar" => {
            if v.len() < 2 || v.len() > 3 {
                return Err(rc_err(3001, format!("{name}(): 2 or 3 arguments expected")));
            }
            let names: Vec<String> = match &v[1] {
                Value::Str(s) => s.d.iter().flat_map(|x| x.split_whitespace().map(str::to_string).collect::<Vec<_>>()).collect(),
                _ => return Err(rc_err(3250, "st_addvar(): names must be strings")),
            };
            let types: Vec<String> = match &v[0] {
                Value::Str(s) => s.d.clone(),
                _ => return Err(rc_err(3250, "st_addvar(): type must be a string")),
            };
            let mut idxs = Vec::new();
            for (k, n) in names.iter().enumerate() {
                let ty = if types.len() == 1 { &types[0] } else { types.get(k).unwrap_or(&types[0]) };
                idxs.push((h.add_var(ty, n)? + 1) as f64);
            }
            Ok(Value::Real(Mat::row(idxs)))
        }
        "st_dropvar" | "_st_dropvar" => {
            if v.len() != 1 {
                return Err(rc_err(3001, format!("{name}(): 1 argument expected")));
            }
            let vars = vars_arg(h, &v[0])?;
            h.drop_vars(&vars)?;
            Ok(Value::Void)
        }
        "st_keepvar" | "_st_keepvar" => {
            if v.len() != 1 {
                return Err(rc_err(3001, format!("{name}(): 1 argument expected")));
            }
            let keep: std::collections::HashSet<String> = vars_arg(h, &v[0])?.into_iter().collect();
            let all = h.varlist("*")?;
            let to_drop: Vec<String> = all.into_iter().filter(|n| !keep.contains(n)).collect();
            h.drop_vars(&to_drop)?;
            Ok(Value::Void)
        }
        "st_matrix" | "st_replacematrix" => {
            if v.len() == 1 {
                let n = v[0].text()?;
                match h.matrix(&n) {
                    Some(mat) => Ok(Value::Real(matrix_to_mat(&mat))),
                    None => Ok(Value::Real(Mat::empty())),
                }
            } else {
                let n = v[0].text()?;
                let src = v[1].mat()?;
                if src.r == 0 || src.c == 0 {
                    h.remove_matrix(&n);
                    return Ok(Value::Void);
                }
                let mut sm = StataMatrix::new(
                    src.r,
                    src.c,
                    src.d.iter().map(|&x| if x.is_nan() { MISSING } else { x }).collect(),
                );
                if let Some(old) = h.matrix(&n) {
                    if old.rows == sm.rows && old.cols == sm.cols {
                        sm.row_names = old.row_names;
                        sm.row_eqs = old.row_eqs;
                        sm.col_names = old.col_names;
                        sm.col_eqs = old.col_eqs;
                    }
                }
                h.set_matrix(&n, sm);
                Ok(Value::Void)
            }
        }
        "st_matrixcolstripe" | "st_matrixrowstripe" => {
            let n = v[0].text()?;
            let col = name == "st_matrixcolstripe";
            if v.len() == 1 {
                let m = h
                    .matrix(&n)
                    .ok_or_else(|| rc_err(3499, format!("{name}(): matrix {n} not found")))?;
                let (names, eqs) = if col { (&m.col_names, &m.col_eqs) } else { (&m.row_names, &m.row_eqs) };
                let mut d = Vec::new();
                for (a, b) in eqs.iter().zip(names) {
                    d.push(eq_label(a));
                    d.push(b.clone());
                }
                Ok(Value::Str(SMat { r: names.len(), c: 2, d }))
            } else {
                let s = v[1].smat()?;
                let mut m = h
                    .matrix(&n)
                    .ok_or_else(|| rc_err(3499, format!("{name}(): matrix {n} not found")))?;
                let k = if col { m.cols } else { m.rows };
                if s.r != k || s.c != 2 {
                    return Err(rc_err(3200, format!("{name}(): stripe must be {k}x2")));
                }
                let (mut names, mut eqs) = (Vec::new(), Vec::new());
                for i in 0..k {
                    let eq: String = s.d[i * 2].split_whitespace().collect();
                    eqs.push(if eq.is_empty() { "_".to_string() } else { eq });
                    let nm: String = s.d[i * 2 + 1].split_whitespace().collect();
                    names.push(nm);
                }
                if col {
                    m.col_names = names;
                    m.col_eqs = eqs;
                } else {
                    m.row_names = names;
                    m.row_eqs = eqs;
                }
                h.set_matrix(&n, m);
                Ok(Value::Void)
            }
        }
        "st_numscalar" => {
            let n = v[0].text()?;
            if v.len() == 1 {
                match h.scalar(&n) {
                    Some(x) => Ok(Value::scalar(if x.is_nan() { MISSING } else { x })),
                    None => Ok(Value::scalar(MISSING)),
                }
            } else {
                let x = v[1].num()?;
                h.set_scalar(&n, if x.is_nan() { MISSING } else { x });
                Ok(Value::Void)
            }
        }
        "st_local" => {
            let n = v[0].text()?;
            if v.len() == 1 {
                Ok(Value::string(h.local(&n).unwrap_or_default()))
            } else {
                h.set_local(&n, &v[1].text()?);
                Ok(Value::Void)
            }
        }
        "st_global" => {
            let n = v[0].text()?;
            if v.len() == 1 {
                Ok(Value::string(h.global_macro(&n).unwrap_or_default()))
            } else {
                h.set_global_macro(&n, &v[1].text()?);
                Ok(Value::Void)
            }
        }
        "st_tempfilename" => {
            if let Some(arg) = v.first() {
                let n = arg.num()?.max(0.0) as usize;
                let names: Vec<String> = (0..n).map(|_| h.temp_filename()).collect();
                Ok(Value::Str(SMat { r: 1, c: n, d: names }))
            } else {
                Ok(Value::string(h.temp_filename()))
            }
        }
        "st_tempname" => {
            if let Some(arg) = v.first() {
                let n = arg.num()?.max(0.0) as usize;
                let names: Vec<String> = (0..n).map(|_| h.temp_name()).collect();
                Ok(Value::Str(SMat { r: 1, c: n, d: names }))
            } else {
                Ok(Value::string(h.temp_name()))
            }
        }
        "findfile" => {
            let n = v[0].text()?;
            if let Some(path_arg) = v.get(1) {
                let path_str = path_arg.text()?;
                if !path_str.trim().is_empty() {
                    let first = n
                        .chars()
                        .next()
                        .map(|c| c.to_ascii_lowercase().to_string());
                    for dir_s in path_str.split(';') {
                        let d = dir_s.trim();
                        if d.is_empty() {
                            continue;
                        }
                        let dir = std::path::Path::new(d);
                        let c1 = dir.join(&n);
                        if c1.is_file() {
                            return Ok(Value::string(c1.display().to_string()));
                        }
                        if let Some(ref f) = first {
                            let c2 = dir.join(f).join(&n);
                            if c2.is_file() {
                                return Ok(Value::string(c2.display().to_string()));
                            }
                        }
                    }
                }
            }
            Ok(Value::string(h.find_file(&n).unwrap_or_default()))
        }
        "st_nobs" => Ok(Value::scalar(h.nobs() as f64)),
        "st_nvar" => Ok(Value::scalar(h.nvars() as f64)),
        "st_frameexists" => {
            let fname = v.first().ok_or_else(|| rc_err(3001, "st_frameexists(): missing argument"))?.text()?;
            Ok(Value::bool(h.frame_exists(fname.trim())))
        }
        "st_framecurrent" => {
            if v.is_empty() {
                Ok(Value::string(h.frame_current()))
            } else {
                let fname = v[0].text()?;
                h.frame_change(fname.trim())?;
                Ok(Value::Void)
            }
        }
        "st_framecreate" => {
            let fname = v.first().ok_or_else(|| rc_err(3001, "st_framecreate(): missing argument"))?.text()?;
            h.frame_create(fname.trim())?;
            Ok(Value::Void)
        }
        "st_framedrop" => {
            let fname = v.first().ok_or_else(|| rc_err(3001, "st_framedrop(): missing argument"))?.text()?;
            h.frame_drop(fname.trim())?;
            Ok(Value::Void)
        }
        "st_dropobsin" => {
            if v.is_empty() {
                return Err(rc_err(3001, "st_dropobsin(): missing argument"));
            }
            let nobs = h.nobs();
            let mut rows = Vec::new();
            let m = v[0].mat()?;
            if (m.r == 1 && m.c == 2) || (m.r == 2 && m.c == 1) {
                let lo = if is_miss(m.d[0]) { 1usize } else { (m.d[0].round() as isize).max(1) as usize };
                let hi = if is_miss(m.d[1]) { nobs } else { (m.d[1].round() as isize).min(nobs as isize).max(0) as usize };
                if lo <= hi {
                    rows.extend(lo..=hi);
                }
            } else {
                for &x in &m.d {
                    if !is_miss(x) {
                        let r = x.round() as isize;
                        if r >= 1 && (r as usize) <= nobs {
                            rows.push(r as usize);
                        }
                    }
                }
            }
            h.drop_obs_in(&rows)?;
            Ok(Value::Void)
        }
        "st_varname" => {
            let m = v[0].mat()?;
            let d: Vec<String> = m
                .d
                .iter()
                .map(|&x| {
                    if is_miss(x) || x < 1.0 {
                        String::new()
                    } else {
                        h.var_name(x.trunc() as usize).unwrap_or_default()
                    }
                })
                .collect();
            Ok(Value::Str(SMat { r: m.r, c: m.c, d }))
        }
        "st_tsrevar" | "_st_tsrevar" => {
            if v.is_empty() {
                return Err(rc_err(3001, format!("{name}(): missing argument")));
            }
            let raw_tokens: Vec<String> = match &v[0] {
                Value::Str(s) => s
                    .d
                    .iter()
                    .flat_map(|x| x.split_whitespace().map(str::to_string).collect::<Vec<_>>())
                    .collect(),
                _ => return Err(rc_err(3250, format!("{name}(): string expected"))),
            };
            let find_idx = |h: &dyn Host, nm: &str| -> f64 {
                (0..h.nvars())
                    .find(|&i| h.var_name(i + 1).as_deref() == Some(nm))
                    .map(|i| (i + 1) as f64)
                    .unwrap_or(MISSING)
            };
            let mut idxs = Vec::new();
            for tok in &raw_tokens {
                if tok.contains('.') {
                    let tname = h.temp_name();
                    let cmd = format!("quietly generate double {tname} = {tok}");
                    h.run_stata(&cmd, m)?;
                    idxs.push(find_idx(h, &tname));
                } else {
                    for vn in h.varlist(tok)? {
                        idxs.push(find_idx(h, &vn));
                    }
                }
            }
            Ok(Value::Real(Mat::row(idxs)))
        }
        "st_varindex" | "_st_varindex" => {
            if let Value::Str(s) = &v[0] {
                if s.r == 1 && s.c == 1 && s.d[0].trim().is_empty() {
                    return Ok(Value::scalar(MISSING));
                }
            }
            let names: Vec<String> = match &v[0] {
                Value::Str(s) => s
                    .d
                    .iter()
                    .flat_map(|x| x.split_whitespace().map(str::to_string).collect::<Vec<_>>())
                    .collect(),
                _ => vars_arg(h, &v[0])?,
            };
            let mut out = Vec::with_capacity(names.len());
            for n in names {
                let idx = (0..h.nvars())
                    .find(|&i| h.var_name(i + 1).as_deref() == Some(n.as_str()))
                    .map(|i| (i + 1) as f64)
                    .unwrap_or(MISSING);
                out.push(idx);
            }
            Ok(Value::Real(Mat::row(out)))
        }
        "st_isnumvar" | "st_isstrvar" => {
            let names = vars_arg(h, &v[0])?;
            let want_str = name == "st_isstrvar";
            let mut out = Vec::new();
            for n in names {
                let is_str = h.var_is_string(&n).unwrap_or(false);
                out.push(if is_str == want_str { 1.0 } else { 0.0 });
            }
            Ok(Value::Real(Mat::col(out)))
        }
        "st_vartype" => {
            let n = single_var_name(h, &v[0])?;
            Ok(Value::string(h.var_type(&n).unwrap_or_default()))
        }
        "st_varformat" => {
            let n = single_var_name(h, &v[0])?;
            if v.len() == 1 {
                Ok(Value::string(h.var_format(&n).unwrap_or_default()))
            } else {
                h.set_var_format(&n, &v[1].text()?);
                Ok(Value::Void)
            }
        }
        "st_varlabel" => {
            let n = single_var_name(h, &v[0])?;
            if v.len() == 1 {
                Ok(Value::string(h.var_label(&n).unwrap_or_default()))
            } else {
                h.set_var_label(&n, &v[1].text()?);
                Ok(Value::Void)
            }
        }
        "st_varvaluelabel" => {
            let n = single_var_name(h, &v[0])?;
            if v.len() == 1 {
                Ok(Value::string(h.var_value_label(&n).unwrap_or_default()))
            } else {
                h.set_var_value_label(&n, &v[1].text()?);
                Ok(Value::Void)
            }
        }
        "st_vlexists" => {
            let n = v[0].text()?;
            Ok(Value::bool(h.vl_exists(&n)))
        }
        "st_vlmodify" => {
            let name = v[0].text()?;
            let vals = v[1].mat()?;
            let texts = v[2].smat()?;
            let n = vals.d.len().min(texts.d.len());
            let mut pairs = Vec::with_capacity(n);
            for i in 0..n {
                if !is_miss(vals.d[i]) {
                    pairs.push((vals.d[i].trunc() as i32, texts.d[i].clone()));
                }
            }
            h.vl_modify(&name, &pairs);
            Ok(Value::Void)
        }
        "st_vldrop" => {
            h.vl_drop(&v[0].text()?);
            Ok(Value::Void)
        }
        "st_vlmap" => {
            if v.len() != 2 {
                return Err(rc_err(3001, "st_vlmap(): 2 arguments expected"));
            }
            let lname = v[0].text()?;
            let vals = v[1].mat()?;
            let entries = h.value_label_entries(lname.trim());
            let mut map = std::collections::HashMap::with_capacity(entries.len());
            for (val, label) in entries {
                if !is_miss(val) {
                    map.insert(val.round() as i64, label);
                }
            }
            let d: Vec<String> = vals
                .d
                .iter()
                .map(|&x| {
                    if is_miss(x) {
                        String::new()
                    } else {
                        map.get(&(x.round() as i64)).cloned().unwrap_or_default()
                    }
                })
                .collect();
            Ok(Value::Str(SMat {
                r: vals.r,
                c: vals.c,
                d,
            }))
        }
        "st_addobs" => {
            let n = v[0].num()? as usize;
            h.add_obs(n)?;
            Ok(Value::Void)
        }
        "st_macroexpand" => {
            let s = v[0].text()?;
            Ok(Value::string(h.macro_expand(&s)))
        }
        "c" => {
            let n = v[0].text()?;
            h.c_value(&n)
        }
        "rseed" | "rngstate" => {
            if v.is_empty() {
                Ok(Value::string(h.rng_seed_get()))
            } else {
                let s = match &v[0] {
                    Value::Str(sm) => sm.d.first().cloned().unwrap_or_default(),
                    Value::Real(rm) => {
                        let x = rm.d.first().copied().unwrap_or(123456789.0);
                        format!("{}", x.trunc() as i64)
                    }
                    _ => return Err(rc_err(3250, "rseed(): string or real scalar expected")),
                };
                h.rng_seed_set(&s)?;
                Ok(Value::Void)
            }
        }
        "stata" | "_stata" => {
            let cmd = v[0].text()?;
            match h.run_stata(&cmd, m) {
                Ok(()) => Ok(if name == "_stata" { Value::scalar(0.0) } else { Value::Void }),
                Err(e) => {
                    if name == "_stata" {
                        Ok(Value::scalar(crate::errors::error_to_rc(&e) as f64))
                    } else {
                        Err(e)
                    }
                }
            }
        }
        "st_rclear" => {
            h.clear_results('r');
            Ok(Value::Void)
        }
        "st_eclear" => {
            h.clear_results('e');
            Ok(Value::Void)
        }
        "st_sclear" => {
            h.clear_results('s');
            Ok(Value::Void)
        }
        "st_isname" => {
            if v.len() != 1 {
                return Err(rc_err(3001, "st_isname(): 1 argument expected"));
            }
            let sm = v[0].smat()?;
            let d: Vec<f64> = sm
                .d
                .iter()
                .map(|s| if is_valid_stata_name(s) { 1.0 } else { 0.0 })
                .collect();
            Ok(Value::Real(Mat { r: sm.r, c: sm.c, d }))
        }
        "st_dropobsif" => {
            if v.len() != 1 {
                return Err(rc_err(3001, "st_dropobsif(): 1 argument expected"));
            }
            let sel = v[0].mat()?;
            let nobs = h.nobs();
            let mut drop = vec![false; nobs];
            if sel.d.len() == 1 {
                let flag = sel.d[0] != 0.0;
                drop.fill(flag);
            } else {
                for (i, d) in drop.iter_mut().enumerate() {
                    if let Some(&val) = sel.d.get(i) {
                        *d = val != 0.0;
                    }
                }
            }
            h.drop_obs_mask(&drop)?;
            Ok(Value::Void)
        }
        "st_updata" => Ok(Value::Void),
        _ => Err(rc_err(3499, format!("{name}(): function not found"))),
    }
}

fn is_valid_stata_name(s: &str) -> bool {
    if s.is_empty() || s.len() > 32 {
        return false;
    }
    let mut chars = s.chars();
    let Some(first) = chars.next() else {
        return false;
    };
    if !(first == '_' || first.is_alphabetic()) {
        return false;
    }
    if !chars.all(|c| c == '_' || c.is_alphanumeric()) {
        return false;
    }
    // Reserved Stata keywords and storage types
    if matches!(
        s,
        "_all"
            | "_b"
            | "byte"
            | "_coef"
            | "_cons"
            | "double"
            | "float"
            | "if"
            | "in"
            | "int"
            | "long"
            | "_n"
            | "_N"
            | "_pi"
            | "_pred"
            | "_rc"
            | "_skip"
            | "strL"
            | "using"
            | "with"
    ) {
        return false;
    }
    if let Some(rest) = s.strip_prefix("str") {
        if !rest.is_empty() && rest.chars().all(|c| c.is_ascii_digit()) {
            if let Ok(n) = rest.parse::<usize>() {
                if (1..=2045).contains(&n) {
                    return false;
                }
            }
        }
    }
    true
}

#[allow(dead_code)]
fn _keep(_: f64) -> f64 {
    ext_missing(1)
}
