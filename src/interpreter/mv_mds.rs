//! Multidimensional scaling: mds, mdslong, mdsmat and postestimation.

use super::*;
use super::mv_cmds::parse_matrix_arg;
use crate::mv::*;
use crate::output::{print, println};

#[derive(Clone)]
pub(super) struct MdsFit {
    pub method: String,
    pub measure: String,
    pub loss: String,
    pub transform: String,
    pub normalize: String,
    pub n: usize,
    pub dim: usize,
    pub obs_names: Vec<String>,
    pub dist: Mat,
    pub eigvals: Vec<f64>,
    pub config: Mat, // n x dim
    pub eigvecs: Mat,
    pub mardia1: f64,
    pub mardia2: f64,
    pub critval: f64,
    pub positive: usize,
    pub long: bool,
    pub ids: Vec<String>,
    pub orig_pair_dist: Vec<f64>,
}

fn measure_names_default() -> &'static str { "L2" }

fn normalize_measure(m: &str) -> String {
    let l = m.trim().to_ascii_lowercase();
    if l == "l2" || l == "euclidean" || l == "euclid" || l == "euc" || l == "e" { "L2".into() }
    else if l == "l1" || l == "abs" || l == "absolute" || l == "manhattan" { "L1".into() }
    else if l == "linf" || l == "max" || l == "chebyshev" { "Linf".into() }
    else if l.starts_with("corr") || l == "correlation" { "correlation".into() }
    else if l.starts_with("match") { "matching".into() }
    else if l.starts_with("jacc") { "Jaccard".into() }
    else if l.starts_with("dice") { "Dice".into() }
    else if l.starts_with("cos") { "cosine".into() }
    else if l.starts_with("canb") { "canberra".into() }
    else { m.trim().to_string() }
}

fn pair_dist(a: &[f64], b: &[f64], measure: &str) -> f64 {
    let p = a.len();
    match measure {
        "L1" => a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum(),
        "Linf" => a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max),
        "correlation" => {
            let ma = a.iter().sum::<f64>() / p as f64;
            let mb = b.iter().sum::<f64>() / p as f64;
            let mut sxy = 0.0; let mut sxx = 0.0; let mut syy = 0.0;
            for i in 0..p {
                let x = a[i] - ma; let y = b[i] - mb;
                sxy += x * y; sxx += x * x; syy += y * y;
            }
            if sxx > 0.0 && syy > 0.0 { sxy / (sxx * syy).sqrt() } else { 0.0 }
        }
        "cosine" => {
            let dot: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
            let na: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
            let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
            if na > 0.0 && nb > 0.0 { dot / (na * nb) } else { 0.0 }
        }
        "matching" | "Jaccard" | "Dice" => {
            let mut aa = 0.0; let mut ab = 0.0;
            for i in 0..p {
                let x = a[i] != 0.0; let y = b[i] != 0.0;
                if x && y { aa += 1.0; } else if x != y { ab += 1.0; }
            }
            if measure == "Jaccard" { if aa + ab > 0.0 { aa / (aa + ab) } else { 0.0 } }
            else if measure == "Dice" { if 2.0 * aa + ab > 0.0 { 2.0 * aa / (2.0 * aa + ab) } else { 0.0 } }
            else if p > 0 { 1.0 - ab / p as f64 } else { 0.0 }
        }
        "canberra" => a.iter().zip(b).map(|(x, y)| {
            let d = x.abs() + y.abs();
            if d > 0.0 { (x - y).abs() / d } else { 0.0 }
        }).sum(),
        _ => a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt(),
    }
}

fn is_similarity(measure: &str) -> bool {
    matches!(measure, "correlation" | "cosine" | "matching" | "Jaccard" | "Dice")
}

fn dbl_center_square(dist: &Mat) -> Mat {
    let n = dist.len();
    let mut d2 = zeros(n, n);
    for i in 0..n { for j in 0..n { d2[i][j] = dist[i][j] * dist[i][j]; } }
    let mut row = vec![0.0; n];
    let mut total = 0.0;
    for i in 0..n {
        let s: f64 = d2[i].iter().sum();
        row[i] = s / n as f64;
        total += s;
    }
    total /= (n * n) as f64;
    let mut b = zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            b[i][j] = -0.5 * (d2[i][j] - row[i] - row[j] + total);
        }
    }
    b
}

fn classical_mds(dist: &Mat, dim: usize) -> (Vec<f64>, Mat, Mat, f64, f64, usize) {
    let n = dist.len();
    let b = dbl_center_square(dist);
    let (evals, evecs) = eigen_symmetric(&b);
    let positive = evals.iter().filter(|&&v| v > 1e-12).count();
    let total_pos: f64 = evals.iter().filter(|&&v| v > 1e-12).sum();
    let total_sq: f64 = evals.iter().filter(|&&v| v > 1e-12).map(|v| v * v).sum();
    let d = dim.min(n);
    let top_sum: f64 = evals.iter().take(d).filter(|&&v| v > 1e-12).sum();
    let top_sq: f64 = evals.iter().take(d).filter(|&&v| v > 1e-12).map(|v| v * v).sum();
    let mardia1 = if total_pos > 0.0 { top_sum / total_pos } else { 0.0 };
    let mardia2 = if total_sq > 0.0 { top_sq / total_sq } else { 0.0 };
    let mut config = zeros(n, d);
    for i in 0..n {
        for k in 0..d {
            let ev = evals.get(k).copied().unwrap_or(0.0).max(0.0);
            config[i][k] = evecs[i][k] * ev.sqrt();
        }
    }
    // canonicalize sign: largest absolute coordinate per dimension positive
    for k in 0..d {
        let mut mi = 0; let mut mv = 0.0;
        for i in 0..n { if config[i][k].abs() > mv { mv = config[i][k].abs(); mi = i; } }
        if config[mi][k] < 0.0 {
            for i in 0..n { config[i][k] = -config[i][k]; }
        }
    }
    (evals, evecs, config, mardia1, mardia2, positive)
}

fn dist_from_config(x: &Mat) -> Mat {
    let n = x.len();
    let mut d = zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            let s: f64 = x[i].iter().zip(&x[j]).map(|(a, b)| (a - b).powi(2)).sum();
            d[i][j] = s.sqrt();
        }
    }
    d
}

fn stress_raw(orig: &Mat, fitted: &Mat) -> f64 {
    let n = orig.len();
    let mut num = 0.0;
    let mut den = 0.0;
    for i in 0..n { for j in (i + 1)..n {
        let d = orig[i][j];
        num += (fitted[i][j] - d).powi(2);
        den += d * d;
    }}
    if den > 0.0 { num / den } else { 0.0 }
}

fn parse_common_mds_options(options: &str) -> (String, String, String, String, usize, bool, Option<String>, Option<String>, bool, usize) {
    let mut method = String::new();
    let mut loss = String::new();
    let mut transform = String::new();
    let mut normalize = "principal".to_string();
    let mut dim = 2usize;
    let mut noplot = false;
    let mut id1 = None;
    let mut id2 = None;
    let mut std = false;
    let mut neigen = 10usize;
    let mut init: Option<String> = None;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["method", "meth", "m"]) { method = inner.trim().to_ascii_lowercase(); }
        else if let Some(inner) = parse_paren_option(&opt, &["loss", "l"]) { loss = inner.trim().to_ascii_lowercase(); }
        else if let Some(inner) = parse_paren_option(&opt, &["transform", "trans", "tr"]) { transform = inner.trim().to_ascii_lowercase(); }
        else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) { normalize = inner.trim().to_ascii_lowercase(); }
        else if let Some(inner) = parse_paren_option(&opt, &["dimension", "dim", "d"]) { dim = inner.trim().parse().unwrap_or(2); }
        else if let Some(inner) = parse_paren_option(&opt, &["measure", "meas"]) { /* handled elsewhere */ let _ = inner; }
        else if let Some(inner) = parse_paren_option(&opt, &["id"]) {
            let parts: Vec<String> = inner.split_whitespace().map(|s| s.to_string()).collect();
            if parts.len() >= 1 { id1 = Some(parts[0].clone()); }
            if parts.len() >= 2 { id2 = Some(parts[1].clone()); }
        }
        else if let Some(inner) = parse_paren_option(&opt, &["neigen"]) { neigen = inner.trim().parse().unwrap_or(10); }
        else if let Some(inner) = parse_paren_option(&opt, &["initialize", "init"]) { init = Some(inner.trim().to_string()); }
        else if low.starts_with("noplot") { noplot = true; }
        else if low == "std" || low.starts_with("std(") { std = true; }
        else if low == "unit" || low.starts_with("unit(") { std = true; }
        else if low.starts_with("s2d") || low.starts_with("config") || low == "nolog" || low == "log" || low.starts_with("iterate") || low.starts_with("tolerance") || low.starts_with("ltolerance") || low.starts_with("protect") || low.starts_with("addconstant") || low.starts_with("force") || low.starts_with("weight") || low.starts_with("sdprotect") || low == "trace" || low == "gradient" {
        }
    }
    let _ = init;
    let mut method_out = method;
    if method_out.is_empty() {
        if !loss.is_empty() || !transform.is_empty() { method_out = "modern".into(); }
        else { method_out = "classical".into(); }
    }
    if loss.is_empty() {
        loss = if method_out == "nonmetric" { "stress".into() } else if method_out == "modern" { "stress".into() } else { String::new() };
    }
    if transform.is_empty() {
        transform = if method_out == "nonmetric" { "monotonic".into() } else if method_out == "modern" { "identity".into() } else { String::new() };
    }
    if method_out == "nonmetric" { loss = "stress".into(); }
    (method_out, loss, transform, normalize, dim, noplot, id1, id2, std, neigen)
}

fn mds_store(
    interp: &mut Interpreter,
    fit: &MdsFit,
    cmdline: &str,
    cmd: &str,
) {
    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String(cmd.into()));
    e.insert("cmdline".into(), Cell::String(cmdline.into()));
    e.insert("N".into(), Cell::Number(fit.n as f64));
    e.insert("p".into(), Cell::Number(fit.dim as f64));
    e.insert("np".into(), Cell::Number(fit.positive as f64));
    e.insert("mardia1".into(), Cell::Number(fit.mardia1));
    e.insert("mardia2".into(), Cell::Number(fit.mardia2));
    e.insert("critval".into(), Cell::Number(fit.critval));
    e.insert("method".into(), Cell::String(fit.method.clone()));
    e.insert("loss".into(), Cell::String(fit.loss.clone()));
    e.insert("transform".into(), Cell::String(fit.transform.clone()));
    e.insert("measure".into(), Cell::String(fit.measure.clone()));
    e.insert("normalize".into(), Cell::String(fit.normalize.clone()));
    e.insert("predict".into(), Cell::String("mdspredict".into()));
    e.insert("estat_cmd".into(), Cell::String("mds_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    let k = fit.eigvals.len();
    interp.e_matrices.insert("Ev".into(), to_stata_matrix(1, k, &vec![fit.eigvals.clone()]));
    let mut x = fit.config.clone();
    // Stata e(X) n x dim with row names
    let mut sx = to_stata_matrix(fit.n, fit.dim, &x);
    if !fit.obs_names.is_empty() { sx.row_names = fit.obs_names.clone(); }
    sx.col_names = (0..fit.dim).map(|k| format!("Dim{}", k + 1)).collect();
    interp.e_matrices.insert("X".into(), sx);
    let _ = &mut x;
    interp.e_matrices.insert("D".into(), to_stata_matrix(fit.n, fit.n, &fit.dist));
    interp.mv_state.last_mds = Some(fit.clone());
}

fn print_classical(fit: &MdsFit, quiet: bool, neigen: usize, measure_label: &str, sim_label: Option<&str>) {
    if quiet { return; }
    if fit.method == "classical" {
        println!("Classical metric multidimensional scaling");
    } else if fit.method == "nonmetric" {
        println!("Modern multidimensional scaling");
    } else {
        println!("Modern multidimensional scaling");
    }
    if let Some(sl) = sim_label {
        println!("Similarity: {}, computed on variables", sl);
        println!("Dissimilarity: sqrt(2(1-similarity))");
    } else {
        println!("Dissimilarity: {}, computed on variables", measure_label);
    }
    println!("                                                                                    Number of obs        = {:>10}", fit.n);
    println!("          Eigenvalues > 0                = {:>10}                    Mardia fit measure 1 = {:>10.4}", fit.positive, fit.mardia1);
    println!("          Retained dimensions            = {:>10}                    Mardia fit measure 2 = {:>10.4}", fit.dim, fit.mardia2);
    if fit.method != "classical" {
        println!("                                                                                    Dimensions           = {:>10}", fit.dim);
        println!("          Normalization: {:<20}                                 Loss criterion       = {:>10.4}", fit.normalize, fit.critval);
        if fit.loss == "stress" || fit.loss == "sammon" {
            println!("          Loss criterion: {} = raw_stress/norm(distances)", fit.loss);
            println!("          Transformation: {} (no transformation)", fit.transform);
        }
    }
    println!();
    println!("                                                                    abs(eigenvalue)                                   (eigenvalue)^2");
    println!("             Dimension      Eigenvalue                             Percent    Cumul.                                Percent    Cumul.");
    println!();
    let total_abs: f64 = fit.eigvals.iter().filter(|&&v| v > 1e-12).sum();
    let total_sq: f64 = fit.eigvals.iter().filter(|&&v| v > 1e-12).map(|v| v * v).sum();
    let mut cum_p = 0.0;
    let mut cum_s = 0.0;
    for (k, &ev) in fit.eigvals.iter().enumerate().take(neigen) {
        let p = if total_abs > 0.0 { ev / total_abs * 100.0 } else { 0.0 };
        let sq = if total_sq > 0.0 { ev * ev / total_sq * 100.0 } else { 0.0 };
        cum_p += p; cum_s += sq;
        println!("             {:>10}        {:>12.5}                                {:>8.2}      {:>8.2}                          {:>8.2}     {:>8.2}",
            k + 1, ev, p, cum_p, sq, cum_s);
    }
}

pub(super) fn exec_mds_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let (method, loss, transform, normalize, dim, _noplot, id1, _id2, std, neigen) = parse_common_mds_options(options);
    let idvar = id1.ok_or_else(|| rc_err(198, "option id() is required"))?;
    // measure
    let mut measure = measure_names_default().to_string();
    let mut s2d = "standard".to_string();
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["measure", "meas"]) {
            measure = normalize_measure(&inner);
        } else if let Some(inner) = parse_paren_option(&opt, &["s2d"]) {
            s2d = inner.trim().to_ascii_lowercase();
        }
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let cols = expand_varlist_columns(ds, &var_part)?;
    if cols.is_empty() { return Err(rc_err(100, "varlist required")); }
    let idcol = ds.column_index(&idvar)?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let mut names = Vec::new();
    let mut rows: Vec<Vec<f64>> = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] { continue; }
        let id = match &ds.rows[r][idcol] {
            Cell::Number(v) => format!("{}", v),
            Cell::String(s) => s.trim().to_string(),
            _ => continue,
        };
        let mut vals = Vec::with_capacity(cols.len());
        let mut ok = true;
        for &c in &cols {
            if let Some(v) = ds.rows[r][c].as_number() { vals.push(v); } else { ok = false; break; }
        }
        if ok { names.push(id); rows.push(vals); }
    }
    let n = rows.len();
    if n < 2 { return Err(rc_err(2001, "insufficient observations")); }
    // Optional standardize variables
    let mut data = rows.clone();
    if std {
        for j in 0..data[0].len() {
            let m: f64 = data.iter().map(|r| r[j]).sum::<f64>() / n as f64;
            let sd: f64 = (data.iter().map(|r| (r[j] - m).powi(2)).sum::<f64>() / (n as f64 - 1.0)).sqrt();
            for r in data.iter_mut() { r[j] = if sd > 0.0 { (r[j] - m) / sd } else { 0.0 }; }
        }
    }
    let mut dist = zeros(n, n);
    let sim = is_similarity(&measure);
    if sim {
        let mut simmat = zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                let v = if i == j {
                    match measure.as_str() {
                        "correlation" | "cosine" => 1.0,
                        "matching" | "Jaccard" | "Dice" => 1.0,
                        _ => 1.0,
                    }
                } else { pair_dist(&data[i], &data[j], &measure) };
                simmat[i][j] = v;
            }
        }
        for i in 0..n {
            for j in 0..n {
                let d = if s2d.starts_with("onem") { 1.0 - simmat[i][j] }
                    else { (simmat[i][i] + simmat[j][j] - 2.0 * simmat[i][j]).max(0.0).sqrt() };
                dist[i][j] = d.max(0.0);
            }
        }
    } else {
        for i in 0..n {
            for j in 0..n {
                let d = if i == j { 0.0 } else { pair_dist(&data[i], &data[j], &measure) };
                dist[i][j] = d;
            }
        }
    }
    let (eigvals, eigvecs, config, mardia1, mardia2, positive) = classical_mds(&dist, dim);
    let critval = if method == "classical" { 0.0 } else {
        let fitted = dist_from_config(&config);
        let raw = stress_raw(&dist, &fitted);
        if method == "nonmetric" { raw.sqrt() } else { raw.sqrt() }
    };
    let fit = MdsFit {
        method: method.clone(),
        measure: measure.clone(),
        loss: loss.clone(),
        transform: transform.clone(),
        normalize: normalize.clone(),
        n,
        dim,
        obs_names: names,
        dist: dist.clone(),
        eigvals: eigvals.clone(),
        config: config.clone(),
        eigvecs,
        mardia1,
        mardia2,
        critval,
        positive,
        long: false,
        ids: Vec::new(),
        orig_pair_dist: Vec::new(),
    };
    mds_store(interp, &fit, &format!("mds {rest}"), "mds");
    let sim_label = if sim { Some(measure.as_str()) } else { None };
    print_classical(&fit, quiet, neigen, &measure, sim_label);
    Ok(())
}

fn build_dist_matrix_from_long(
    interp: &Interpreter,
    depvar: &str,
    id1: &str,
    id2: &str,
    qualifiers: &Qualifiers,
    similarity: bool,
    s2d: &str,
    force: bool,
    weight: Option<&(WeightKind, String)>,
) -> Result<(Vec<String>, Mat, Vec<f64>), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let dcol = ds.column_index(depvar)?;
    let c1 = ds.column_index(id1)?;
    let c2 = ds.column_index(id2)?;
    let wcol = match weight { Some((_, v)) => Some(ds.column_index(v)?), None => None };
    let mask = interp.selected_mask(ds, qualifiers)?;
    let mut obj_names: Vec<String> = Vec::new();
    let mut entries: Vec<(String, String, f64)> = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] { continue; }
        let a = match &ds.rows[r][c1] { Cell::Number(v) => format!("{}", v), Cell::String(s) => s.clone(), _ => continue };
        let b = match &ds.rows[r][c2] { Cell::Number(v) => format!("{}", v), Cell::String(s) => s.clone(), _ => continue };
        let val = match ds.rows[r][dcol].as_number() { Some(v) => v, None => continue };
        let w = if let Some(wc) = wcol { ds.rows[r][wc].as_number().unwrap_or(1.0) } else { 1.0 };
        let _ = w;
        if !obj_names.contains(&a) { obj_names.push(a.clone()); }
        if !obj_names.contains(&b) { obj_names.push(b.clone()); }
        entries.push((a, b, val));
    }
    obj_names.sort_by(|a, b| {
        match (a.parse::<f64>(), b.parse::<f64>()) { (Ok(x), Ok(y)) => x.total_cmp(&y), _ => a.cmp(b) }
    });
    let n = obj_names.len();
    let mut prox = vec![vec![f64::NAN; n]; n];
    let mut simdiag = vec![1.0; n];
    let mut pairs: Vec<f64> = Vec::new();
    // Check diagonal and unit similarity
    for (a, b, val) in &entries {
        let i = obj_names.iter().position(|x| x == a).unwrap();
        let j = obj_names.iter().position(|x| x == b).unwrap();
        if i == j {
            if similarity && (val - 1.0).abs() > 1e-6 && !force {
                return Err(rc_err(198, "objects should have unit similarity to themselves"));
            }
            simdiag[i] = *val;
        } else {
            if prox[i][j].is_finite() {
                if !force {
                    return Err(rc_err(198, "multiple measurements for pair"));
                }
                prox[i][j] = (prox[i][j] + *val) / 2.0;
            } else {
                prox[i][j] = *val;
            }
            if force && !prox[j][i].is_finite() { prox[j][i] = *val; }
            pairs.push(*val);
        }
    }
    let mut dist = zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            if i == j { dist[i][j] = 0.0; continue; }
            let mut v = prox[i][j];
            if !v.is_finite() { v = prox[j][i]; }
            if !v.is_finite() { return Err(rc_err(198, "missing proximity pair")); }
            let d = if similarity {
                if s2d.starts_with("onem") { 1.0 - v }
                else { (simdiag[i] + simdiag[j] - 2.0 * v).max(0.0).sqrt() }
            } else { v };
            dist[i][j] = d.max(0.0);
        }
    }
    Ok((obj_names, dist, pairs))
}

pub(super) fn exec_mdslong_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (main, qualifiers) = split_qualifiers(&main_nw)?;
    let depvar = main.trim().split_whitespace().next().unwrap_or("").to_string();
    if depvar.is_empty() { return Err(rc_err(198, "mdslong requires depvar")); }
    let (method, loss, transform, normalize, dim, _noplot, id1, id2, _std, neigen) = parse_common_mds_options(options);
    let id1 = id1.ok_or_else(|| rc_err(198, "option id(var1 var2) is required"))?;
    let id2 = id2.ok_or_else(|| rc_err(198, "option id(var1 var2) is required"))?;
    let mut s2d = "standard".to_string();
    let mut force = false;
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["s2d"]) { s2d = inner.trim().to_ascii_lowercase(); }
        if opt.eq_ignore_ascii_case("force") || opt.eq_ignore_ascii_case("fo") { force = true; }
    }
    // similarity if s2d given or method nonmetric? Default mdslong treats depvar as dissimilarity unless s2d present
    let has_s2d = options.to_ascii_lowercase().contains("s2d");
    let similarity = has_s2d;
    let (names, dist, pairs) = build_dist_matrix_from_long(interp, &depvar, &id1, &id2, &qualifiers, similarity, &s2d, force, weight.as_ref())?;
    let (eigvals, eigvecs, config, mardia1, mardia2, positive) = classical_mds(&dist, dim);
    let fitted = dist_from_config(&config);
    let critval = if method == "classical" { 0.0 } else { stress_raw(&dist, &fitted).sqrt() };
    let n = names.len();
    let fit = MdsFit {
        method: method.clone(), measure: if similarity { "similarity".into() } else { "dissimilarity".into() },
        loss, transform, normalize, n, dim, obs_names: names, dist, eigvals, config, eigvecs,
        mardia1, mardia2, critval, positive, long: true, ids: vec![id1, id2], orig_pair_dist: pairs,
    };
    mds_store(interp, &fit, &format!("mdslong {rest}"), "mdslong");
    if !quiet {
        if fit.method == "classical" { println!("Classical metric multidimensional scaling"); }
        else { println!("Modern multidimensional scaling"); }
        println!("Similarity variable: {} in long format", depvar);
        println!("Dissimilarity: sqrt(2(1-similarity))");
        println!("                                                                 Number of obs        = {:>10}", fit.n);
        println!("             Eigenvalues > 0          = {:>10}             Mardia fit measure 1 = {:>10.4}", fit.positive, fit.mardia1);
        println!("             Retained dimensions      = {:>10}             Mardia fit measure 2 = {:>10.4}", fit.dim, fit.mardia2);
        println!();
        let total_abs: f64 = fit.eigvals.iter().filter(|&&v| v > 1e-12).sum();
        let total_sq: f64 = fit.eigvals.iter().filter(|&&v| v > 1e-12).map(|v| v * v).sum();
        let mut cp = 0.0; let mut cs = 0.0;
        println!("                                                        abs(eigenvalue)           (eigenvalue)^2");
        println!("               Dimension        Eigenvalue             Percent    Cumul.        Percent    Cumul.");
        for (k, &ev) in fit.eigvals.iter().enumerate().take(neigen) {
            let p = if total_abs > 0.0 { ev / total_abs * 100.0 } else { 0.0 };
            let sq = if total_sq > 0.0 { ev * ev / total_sq * 100.0 } else { 0.0 };
            cp += p; cs += sq;
            println!("                         {:>2}        {:>10.7}             {:>7.2}  {:>9.2}        {:>7.2}  {:>9.2}", k + 1, ev, p, cp, sq, cs);
        }
    }
    Ok(())
}

pub(super) fn exec_mdsmat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let matname = main.trim().split_whitespace().next().unwrap_or("").to_string();
    if matname.is_empty() { return Err(rc_err(198, "mdsmat requires matrix name")); }
    let raw = parse_matrix_arg(interp, &matname)?;
    let sm = interp.matrices.get(&matname).cloned();
    let (method, loss, transform, normalize, dim, _noplot, _id1, _id2, _std, neigen) = parse_common_mds_options(options);
    let mut shape = "full".to_string();
    let mut names_opt: Vec<String> = Vec::new();
    let mut s2d = "standard".to_string();
    let mut force = false;
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["shape"]) { shape = inner.trim().to_ascii_lowercase(); }
        else if let Some(inner) = parse_paren_option(&opt, &["names", "name"]) { names_opt = split_names(&inner); }
        else if let Some(inner) = parse_paren_option(&opt, &["s2d"]) { s2d = inner.trim().to_ascii_lowercase(); }
        else if opt.eq_ignore_ascii_case("force") { force = true; }
    }
    let n = if shape == "full" {
        if raw.len() != raw.first().map_or(0, Vec::len) { return Err(rc_err(503, "matrix must be square")); }
        raw.len()
    } else {
        let len = raw.len() * raw.first().map_or(0, Vec::len);
        let strict = shape == "llower" || shape == "uupper";
        let p = if strict {
            ((1.0 + 8.0 * len as f64).sqrt() - 1.0) / 2.0
        } else {
            ((8.0 * len as f64 + 1.0).sqrt() - 1.0) / 2.0
        };
        p.round() as usize
    };
    let mut d = zeros(n, n);
    if shape == "full" {
        for i in 0..n { for j in 0..n { d[i][j] = raw[i][j]; } }
    } else {
        let flat: Vec<f64> = raw.iter().flatten().copied().collect();
        let mut k = 0;
        let strict = shape == "llower" || shape == "uupper";
        if shape.starts_with('l') {
            for i in 0..n {
                let start = if strict { 0 } else { 0 };
                for j in start..(if strict { i } else { i + 1 }) {
                    let v = flat.get(k).copied().unwrap_or(0.0); k += 1;
                    d[i][j] = v; d[j][i] = v;
                }
            }
        } else {
            for i in 0..n {
                for j in (if strict { i + 1 } else { i })..n {
                    let v = flat.get(k).copied().unwrap_or(0.0); k += 1;
                    d[i][j] = v; d[j][i] = v;
                }
            }
        }
    }
    let names: Vec<String> = if !names_opt.is_empty() { names_opt }
        else if let Some(m) = sm.as_ref().filter(|m| !m.row_names.is_empty()) { m.row_names.clone() }
        else { (1..=n).map(|i| format!("{}", i)).collect() };
    let similarity = options.to_ascii_lowercase().contains("s2d");
    if similarity {
        let mut dist = zeros(n, n);
        for i in 0..n { for j in 0..n {
            let v = d[i][j];
            dist[i][j] = if i == j { 0.0 } else if s2d.starts_with("onem") { (1.0 - v).max(0.0) } else { (d[i][i] + d[j][j] - 2.0 * v).max(0.0).sqrt() };
        }}
        d = dist;
    }
    let _ = force;
    let (eigvals, eigvecs, config, mardia1, mardia2, positive) = classical_mds(&d, dim);
    let fitted = dist_from_config(&config);
    let critval = if method == "classical" { 0.0 } else { stress_raw(&d, &fitted).sqrt() };
    let fit = MdsFit {
        method, measure: "matrix".into(), loss, transform, normalize, n, dim, obs_names: names, dist: d,
        eigvals, config, eigvecs, mardia1, mardia2, critval, positive, long: false, ids: Vec::new(), orig_pair_dist: Vec::new(),
    };
    mds_store(interp, &fit, &format!("mdsmat {rest}"), "mdsmat");
    if !quiet {
        if fit.method == "classical" { println!("Classical metric multidimensional scaling"); }
        else { println!("Modern multidimensional scaling"); }
        println!("Dissimilarity matrix: {}", matname);
        println!("                                                                                 Number of obs        = {:>10}", fit.n);
        println!("          Eigenvalues > 0                = {:>10}                   Mardia fit measure 1 = {:>10.4}", fit.positive, fit.mardia1);
        println!("          Retained dimensions            = {:>10}                   Mardia fit measure 2 = {:>10.4}", fit.dim, fit.mardia2);
        let _ = neigen;
    }
    Ok(())
}

pub(super) fn exec_mds_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_mds.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let newvars = split_names(&spec);
    if newvars.is_empty() { return Err(rc_err(198, "predict requires new variables")); }
    let low = options.to_ascii_lowercase();
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; newvars.len()];
    if low.contains("config") {
        // write configuration coordinates aligned with observation order
        for r in 0..ds.row_count() {
            if !mask[r] { continue; }
            let row_idx = r.min(fit.n.saturating_sub(1));
            for k in 0..newvars.len().min(fit.dim) {
                cols[k][r] = Cell::Number(fit.config[row_idx][k]);
            }
        }
    } else {
        // pairwise dissimilarity predictions: eudist and resid using current dataset distances? approximate
        // For each observation, if id variables match long objects compute distances
        for r in 0..ds.row_count() {
            if !mask[r] { continue; }
            let idx = r % fit.n;
            let mut eud = vec![0.0; fit.n];
            for j in 0..fit.n {
                eud[j] = fit.config[idx].iter().zip(&fit.config[j]).map(|(a,b)| (a-b).powi(2)).sum::<f64>().sqrt();
            }
            if let Some(v0) = cols.get_mut(0) { v0[r] = Cell::Number(eud.get(idx).copied().unwrap_or(0.0)); }
            if let Some(v1) = cols.get_mut(1) { v1[r] = Cell::Number(fit.dist.get(idx).and_then(|row| row.get(idx)).copied().unwrap_or(0.0) - eud.get(idx).copied().unwrap_or(0.0)); }
        }
    }
    {
        let ds = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        for (k, nv) in newvars.iter().enumerate() {
            ds.add_variable(nv.clone(), VariableType::Float, cols[k].clone())?;
        }
    }
    if let Some(name) = split_option_tokens(options).iter().find_map(|opt| parse_paren_option(opt, &["saving", "sav", "sa"])) {
        let fname = strip_quotes(name.trim()).to_string();
        let mut pth = interp.resolve_path(&fname)?;
        if pth.extension().is_none() {
            pth.set_extension("dta");
        }
        if let Some(d) = interp.dataset.as_ref() {
            d.to_dta(&pth)?;
        }
    }
    Ok(())
}

pub(super) fn exec_mds_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_mds.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, _opts) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    if low.starts_with("config") {
        if !quiet {
            println!("Configuration");
            print!("{:>16}", "Object");
            for k in 0..fit.dim { print!("{:>12}", format!("Dim{}", k + 1)); }
            println!();
            for i in 0..fit.n {
                print!("{:>16}", fit.obs_names.get(i).map(|s| s.as_str()).unwrap_or(""));
                for k in 0..fit.dim { print!("{:>12.6}", fit.config[i][k]); }
                println!();
            }
        }
        return Ok(());
    }
    if low.starts_with("stress") {
        if !quiet { println!("Loss criterion = {:>10.4}", fit.critval); }
        return Ok(());
    }
    if low.starts_with("quant") || low.starts_with("corr") {
        return Ok(());
    }
    if low.starts_with("load") || low.starts_with("fit") {
        return Ok(());
    }
    Err(format!("estat {main} is not valid after mds"))
}
