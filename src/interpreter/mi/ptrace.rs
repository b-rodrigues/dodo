use super::*;
use crate::output::println;
use std::io::{Read, Write};

const STPTRACE_MAGIC: &[u8] = b"DODO_STPTRACE_V1\n";

#[derive(Debug, Clone)]
pub(super) struct PtraceHeader {
    pub tc: f64,
    pub y_names: Vec<String>,
    pub x_names: Vec<String>,
    pub n_records: usize,
}

pub(super) fn resolve_ptrace_path(cwd: &std::path::Path, raw: &str) -> std::path::PathBuf {
    let cleaned = raw.trim().trim_matches('"').trim_matches('\'');
    let p = std::path::PathBuf::from(cleaned);
    let p = if p.is_absolute() { p } else { cwd.join(p) };
    if p.extension().is_none() {
        p.with_extension("stptrace")
    } else {
        p
    }
}

pub(super) fn write_stptrace_file(
    path: &std::path::Path,
    tc: f64,
    y_names: &[String],
    x_names: &[String],
    records: &[(i64, i64, Vec<Vec<f64>>, Vec<Vec<f64>>)],
) -> Result<(), String> {
    let mut f = std::fs::File::create(path)
        .map_err(|e| format!("cannot create parameter trace file {}: {e}", path.display()))?;
    let header_json = format!(
        "{{\"tc\":{tc:.6},\"y\":[{}],\"x\":[{}],\"records\":{}}}\n",
        y_names
            .iter()
            .map(|s| format!("\"{}\"", s.replace('"', "\\\"")))
            .collect::<Vec<_>>()
            .join(","),
        x_names
            .iter()
            .map(|s| format!("\"{}\"", s.replace('"', "\\\"")))
            .collect::<Vec<_>>()
            .join(","),
        records.len()
    );
    f.write_all(STPTRACE_MAGIC)
        .and_then(|_| f.write_all(header_json.as_bytes()))
        .map_err(|e| format!("error writing parameter trace header: {e}"))?;
    let ny = y_names.len();
    let nx = x_names.len();
    for (m_val, iter_val, beta, sigma) in records {
        f.write_all(&m_val.to_le_bytes())
            .and_then(|_| f.write_all(&iter_val.to_le_bytes()))
            .map_err(|e| format!("error writing parameter trace record: {e}"))?;
        // B is stored in Stata as ny x nx (y rows, x cols); our beta is q x p (x rows, y cols)
        for iy in 0..ny {
            for ix in 0..nx {
                let v = beta.get(ix).and_then(|r| r.get(iy)).copied().unwrap_or(0.0);
                f.write_all(&v.to_le_bytes())
                    .map_err(|e| format!("error writing parameter trace beta: {e}"))?;
            }
        }
        // Lower triangle of symmetric Sigma (iy >= jy)
        for iy in 0..ny {
            for jy in 0..=iy {
                let v = sigma
                    .get(iy)
                    .and_then(|r| r.get(jy))
                    .copied()
                    .unwrap_or(0.0);
                f.write_all(&v.to_le_bytes())
                    .map_err(|e| format!("error writing parameter trace sigma: {e}"))?;
            }
        }
    }
    Ok(())
}

fn parse_json_str_array(json: &str, key: &str) -> Result<Vec<String>, String> {
    let needle = format!("\"{key}\":[");
    let start = json
        .find(&needle)
        .ok_or_else(|| format!("corrupt stptrace header: missing '{key}'"))?
        + needle.len();
    let end = json[start..]
        .find(']')
        .ok_or_else(|| format!("corrupt stptrace header: unterminated '{key}'"))?
        + start;
    let body = json[start..end].trim();
    if body.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    for part in body.split(',') {
        let s = part.trim().trim_matches('"').replace("\\\"", "\"");
        out.push(s);
    }
    Ok(out)
}

fn parse_json_number(json: &str, key: &str) -> Result<f64, String> {
    let needle = format!("\"{key}\":");
    let start = json
        .find(&needle)
        .ok_or_else(|| format!("corrupt stptrace header: missing '{key}'"))?
        + needle.len();
    let rest = &json[start..];
    let end = rest.find([',', '}']).unwrap_or(rest.len());
    rest[..end]
        .trim()
        .parse::<f64>()
        .map_err(|_| format!("corrupt stptrace header: invalid '{key}'"))
}

pub(super) fn read_stptrace_file(
    path: &std::path::Path,
) -> Result<(PtraceHeader, Vec<(i64, i64, Vec<f64>, Vec<f64>)>), String> {
    let mut buf = Vec::new();
    std::fs::File::open(path)
        .map_err(|_| rc_err(601, format!("file {} not found", path.display())))?
        .read_to_end(&mut buf)
        .map_err(|e| format!("error reading {}: {e}", path.display()))?;
    if !buf.starts_with(STPTRACE_MAGIC) {
        return Err(rc_err(
            610,
            format!("file {} is not a valid .stptrace file", path.display()),
        ));
    }
    let after_magic = &buf[STPTRACE_MAGIC.len()..];
    let nl = after_magic
        .iter()
        .position(|&b| b == b'\n')
        .ok_or_else(|| "corrupt stptrace file: missing header newline".to_string())?;
    let header_str = std::str::from_utf8(&after_magic[..nl])
        .map_err(|_| "corrupt stptrace header encoding".to_string())?;
    let tc = parse_json_number(header_str, "tc")?;
    let y_names = parse_json_str_array(header_str, "y")?;
    let x_names = parse_json_str_array(header_str, "x")?;
    let n_records = parse_json_number(header_str, "records")? as usize;

    let ny = y_names.len();
    let nx = x_names.len();
    let nb = ny * nx;
    let nv = ny * (ny + 1) / 2;
    let mut cursor = &after_magic[nl + 1..];
    let mut rows = Vec::with_capacity(n_records);
    for _ in 0..n_records {
        if cursor.len() < 16 + (nb + nv) * 8 {
            return Err("corrupt stptrace file: truncated record".to_string());
        }
        let m_val = i64::from_le_bytes(cursor[0..8].try_into().unwrap());
        let iter_val = i64::from_le_bytes(cursor[8..16].try_into().unwrap());
        cursor = &cursor[16..];
        let mut b_vals = Vec::with_capacity(nb);
        for _ in 0..nb {
            b_vals.push(f64::from_le_bytes(cursor[0..8].try_into().unwrap()));
            cursor = &cursor[8..];
        }
        let mut v_vals = Vec::with_capacity(nv);
        for _ in 0..nv {
            v_vals.push(f64::from_le_bytes(cursor[0..8].try_into().unwrap()));
            cursor = &cursor[8..];
        }
        rows.push((m_val, iter_val, b_vals, v_vals));
    }
    Ok((
        PtraceHeader {
            tc,
            y_names,
            x_names,
            n_records,
        },
        rows,
    ))
}

fn resolve_index(tok: &str, names: &[String], label: &str) -> Result<Vec<usize>, String> {
    let t = tok.trim();
    if t == "*" {
        return Ok((0..names.len()).collect());
    }
    if let Ok(n) = t.parse::<usize>() {
        if n >= 1 && n <= names.len() {
            return Ok(vec![n - 1]);
        }
        return Err(rc_err(198, format!("invalid {label} index: {t}")));
    }
    if let Some(idx) = names.iter().position(|n| n.eq_ignore_ascii_case(t)) {
        return Ok(vec![idx]);
    }
    Err(rc_err(111, format!("{label} variable '{t}' not found")))
}

fn parse_select_specs(
    spec: &str,
    y_names: &[String],
    x_names: &[String],
) -> Result<(Vec<(usize, usize)>, Vec<(usize, usize)>), String> {
    let ny = y_names.len();
    let trimmed = spec.trim();
    if trimmed.is_empty() {
        let b_all: Vec<(usize, usize)> = (0..ny)
            .flat_map(|iy| (0..x_names.len()).map(move |ix| (iy, ix)))
            .collect();
        let v_all: Vec<(usize, usize)> = (0..ny)
            .flat_map(|iy| (0..=iy).map(move |jy| (iy, jy)))
            .collect();
        return Ok((b_all, v_all));
    }
    let mut b_sel = Vec::new();
    let mut v_sel = Vec::new();
    // Split tokens preserving [...] groups
    let mut toks = Vec::new();
    let mut cur = String::new();
    let mut depth = 0usize;
    for ch in trimmed.chars() {
        if ch == '[' {
            depth += 1;
            cur.push(ch);
        } else if ch == ']' {
            depth = depth.saturating_sub(1);
            cur.push(ch);
        } else if ch.is_ascii_whitespace() && depth == 0 {
            if !cur.trim().is_empty() {
                toks.push(cur.trim().to_string());
            }
            cur.clear();
        } else {
            cur.push(ch);
        }
    }
    if !cur.trim().is_empty() {
        toks.push(cur.trim().to_string());
    }

    for tok in toks {
        let tl = tok.to_ascii_lowercase();
        if tl.starts_with("b[") && tl.ends_with(']') {
            let orig_inner = &tok[2..tok.len() - 1];
            let (a, b) = orig_inner
                .split_once(',')
                .ok_or_else(|| rc_err(198, format!("invalid select() spec: {tok}")))?;
            let ys = resolve_index(a, y_names, "y")?;
            let xs = resolve_index(b, x_names, "x")?;
            for iy in ys {
                for &ix in &xs {
                    let pair = (iy, ix);
                    if !b_sel.contains(&pair) {
                        b_sel.push(pair);
                    }
                }
            }
        } else if tl.starts_with("v[") && tl.ends_with(']') {
            let orig_inner = &tok[2..tok.len() - 1];
            let (a, b) = orig_inner
                .split_once(',')
                .ok_or_else(|| rc_err(198, format!("invalid select() spec: {tok}")))?;
            let ys1 = resolve_index(a, y_names, "y")?;
            let bt = b.trim();
            if matches!(bt, "<" | "<=" | "=" | ">=" | ">") {
                for iy in ys1 {
                    for jy in 0..ny {
                        let ok = match bt {
                            "<" => jy < iy,
                            "<=" => jy <= iy,
                            "=" => jy == iy,
                            ">=" => jy >= iy,
                            ">" => jy > iy,
                            _ => false,
                        };
                        if ok {
                            let pair = (iy, jy);
                            if !v_sel.contains(&pair) {
                                v_sel.push(pair);
                            }
                        }
                    }
                }
            } else {
                let ys2 = resolve_index(bt, y_names, "y")?;
                for iy in ys1 {
                    for &jy in &ys2 {
                        let pair = (iy, jy);
                        if !v_sel.contains(&pair) {
                            v_sel.push(pair);
                        }
                    }
                }
            }
        } else {
            return Err(rc_err(198, format!("invalid select() item: {tok}")));
        }
    }
    Ok((b_sel, v_sel))
}

impl Interpreter {
    pub(super) fn exec_mi_ptrace(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        let sub_lc = sub.to_ascii_lowercase();
        match sub_lc.as_str() {
            "describe" | "des" | "d" => {
                let mut target = after.trim();
                let (w1, w1_rest) = split_word(target);
                if w1.eq_ignore_ascii_case("using") {
                    target = w1_rest.trim();
                }
                if target.is_empty() {
                    return Err(rc_err(198, "mi ptrace describe requires a filename"));
                }
                let path = resolve_ptrace_path(&self.cwd, target);
                let (hdr, _) = read_stptrace_file(&path)?;
                let ny = hdr.y_names.len();
                let nx = hdr.x_names.len();
                let nb = ny * nx;
                let nv = ny * (ny + 1) / 2;
                let display_name = path.file_name().and_then(|s| s.to_str()).unwrap_or(target);
                self.r_results.clear();
                self.r_matrices.clear();
                self.r_results
                    .insert("tc".to_string(), Cell::Number(hdr.tc));
                self.r_results
                    .insert("nx".to_string(), Cell::Number(nx as f64));
                self.r_results
                    .insert("ny".to_string(), Cell::Number(ny as f64));
                self.r_results
                    .insert("x".to_string(), Cell::String(hdr.x_names.join(" ")));
                self.r_results
                    .insert("y".to_string(), Cell::String(hdr.y_names.join(" ")));
                if !quiet {
                    println!(
                        "  file {display_name} contains {} records (obs) on",
                        hdr.n_records
                    );
                    println!("      m                  1 variable");
                    println!("      iter               1 variable");
                    println!("      b[y, x]            {nb} variables ({ny} x {nx})");
                    println!("      v[y, y]            {nv} variables ({ny} x {ny}, symmetric)");
                    println!("  where y and x are");
                    let y_list = hdr
                        .y_names
                        .iter()
                        .enumerate()
                        .map(|(i, n)| format!("({}) {n}", i + 1))
                        .collect::<Vec<_>>()
                        .join("  ");
                    let x_list = hdr
                        .x_names
                        .iter()
                        .enumerate()
                        .map(|(i, n)| format!("({}) {n}", i + 1))
                        .collect::<Vec<_>>()
                        .join("  ");
                    println!("      y: {y_list}");
                    println!("      x: {x_list}");
                }
                Ok(())
            }
            "use" => {
                let (fname, opts_str) = split_comma(after.trim());
                let fname = fname.trim();
                if fname.is_empty() {
                    return Err(rc_err(198, "mi ptrace use requires a filename"));
                }
                let mut clear = false;
                let mut use_double = false;
                let mut select_str = String::new();
                for opt in split_option_tokens(opts_str) {
                    if opt.eq_ignore_ascii_case("clear") {
                        clear = true;
                    } else if opt.eq_ignore_ascii_case("double") {
                        use_double = true;
                    } else if let Some(inner) = parse_paren_option(&opt, &["select"]) {
                        select_str = inner;
                    } else {
                        return Err(rc_err(
                            198,
                            format!("option {opt} not allowed in mi ptrace use"),
                        ));
                    }
                }
                if !clear && self.dataset.as_ref().is_some_and(|d| d.row_count() > 0) {
                    return Err(rc_err(
                        4,
                        "no; data in memory would be lost (use clear option)",
                    ));
                }
                let path = resolve_ptrace_path(&self.cwd, fname);
                let (hdr, records) = read_stptrace_file(&path)?;
                let (b_sel, v_sel) = parse_select_specs(&select_str, &hdr.y_names, &hdr.x_names)?;
                let stype = if use_double {
                    VariableType::Double
                } else {
                    VariableType::Float
                };
                let mut ds = Dataset::empty();
                ds.rows = vec![Vec::new(); records.len()];
                let m_col: Vec<Cell> = records.iter().map(|r| Cell::Number(r.0 as f64)).collect();
                let it_col: Vec<Cell> = records.iter().map(|r| Cell::Number(r.1 as f64)).collect();
                ds.add_variable("m".to_string(), VariableType::Long, m_col)?;
                ds.add_variable("iter".to_string(), VariableType::Long, it_col)?;
                let nx = hdr.x_names.len();
                let ny = hdr.y_names.len();
                for (iy, ix) in b_sel {
                    let vname = format!("b_y{}x{}", iy + 1, ix + 1);
                    let flat_idx = iy * nx + ix;
                    let vals: Vec<Cell> = records
                        .iter()
                        .map(|r| Cell::Number(r.2[flat_idx]))
                        .collect();
                    ds.add_variable(vname.clone(), stype, vals)?;
                    if let Some(vi) = ds.variable_index(&vname) {
                        ds.variables[vi].label =
                            format!("{}, {}", hdr.y_names[iy], hdr.x_names[ix]);
                    }
                }
                for (iy, jy) in v_sel {
                    let vname = format!("v_y{}y{}", iy + 1, jy + 1);
                    let (ri, cj) = if iy >= jy { (iy, jy) } else { (jy, iy) };
                    let flat_idx = ri * (ri + 1) / 2 + cj;
                    let _ = ny;
                    let vals: Vec<Cell> = records
                        .iter()
                        .map(|r| Cell::Number(r.3[flat_idx]))
                        .collect();
                    ds.add_variable(vname.clone(), stype, vals)?;
                    if let Some(vi) = ds.variable_index(&vname) {
                        ds.variables[vi].label =
                            format!("{}, {}", hdr.y_names[iy], hdr.y_names[jy]);
                    }
                }
                self.dataset = Some(ds);
                self.mi.reset();
                Ok(())
            }
            other => Err(subcommand_err("mi ptrace", other)),
        }
    }
}
