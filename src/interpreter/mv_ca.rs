//! Correspondence analysis commands: ca, camat, mca and their postestimation.

use super::*;
use super::mv_cmds::parse_matrix_arg;
use crate::mv::*;
use crate::output::{print, println};
use crate::regression::chi2_sf;

#[derive(Clone)]
pub(super) struct CaFit {
    pub row_names: Vec<String>,
    pub col_names: Vec<String>,
    pub rowvar: String,
    pub colvar: String,
    pub n: usize,
    pub table: Mat,
    pub dim: usize,
    pub norm: String,
    pub row_mass: Vec<f64>,
    pub col_mass: Vec<f64>,
    pub sing: Vec<f64>,
    pub row_coord: Mat, // r x k
    pub col_coord: Mat, // c x k
    pub row_contrib: Mat,
    pub col_contrib: Mat,
    pub row_sqcorr: Mat,
    pub col_sqcorr: Mat,
    pub row_inertia: Vec<f64>,
    pub col_inertia: Vec<f64>,
    pub inertia: f64,
    pub x2: f64,
    pub df: usize,
    pub p: f64,
    pub supp_rows: Option<Mat>,
    pub supp_cols: Option<Mat>,
    pub rowname_opt: Option<String>,
    pub colname_opt: Option<String>,
}

#[derive(Clone)]
pub(super) struct McaFit {
    pub names: Vec<String>,
    pub cat_names: Vec<String>,
    pub cat_var: Vec<usize>,
    pub n: usize,
    pub dim: usize,
    pub norm: String,
    pub method: String,
    pub sing: Vec<f64>,
    pub ev: Vec<f64>,
    pub inertia: f64,
    pub coord: Mat, // categories x k
    pub sqcorr: Mat,
    pub contrib: Mat,
    pub mass: Vec<f64>,
    pub indicator_means: Vec<Vec<f64>>,
}

fn svd_ca(smat: &Mat) -> (Vec<f64>, Mat, Mat) {
    let r = smat.len();
    let c = smat.first().map_or(0, Vec::len);
    if r == 0 || c == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    if r <= c {
        let st = transpose(smat);
        let sst = matmul(smat, &st);
        let (vals, u) = eigen_symmetric(&sst);
        let mut sing = Vec::new();
        let mut u2: Vec<Vec<f64>> = Vec::new();
        let mut v2: Vec<Vec<f64>> = Vec::new();
        for k in 0..r {
            let lam = vals[k].max(0.0);
            if lam <= 1e-14 { continue; }
            let s = lam.sqrt();
            let uk: Vec<f64> = (0..r).map(|i| u[i][k]).collect();
            let vk_raw = matvec(&st, &uk);
            let vk: Vec<f64> = vk_raw.iter().map(|x| x / s).collect();
            sing.push(s);
            u2.push(uk);
            v2.push(vk);
        }
        (sing, cols_from_vecs(&u2, r), cols_from_vecs(&v2, c))
    } else {
        let st = transpose(smat);
        let sst = matmul(&st, smat);
        let (vals, v) = eigen_symmetric(&sst);
        let mut sing = Vec::new();
        let mut u2: Vec<Vec<f64>> = Vec::new();
        let mut v2: Vec<Vec<f64>> = Vec::new();
        for k in 0..c {
            let lam = vals[k].max(0.0);
            if lam <= 1e-14 { continue; }
            let s = lam.sqrt();
            let vk: Vec<f64> = (0..c).map(|i| v[i][k]).collect();
            let uk_raw = matvec(smat, &vk);
            let uk: Vec<f64> = uk_raw.iter().map(|x| x / s).collect();
            sing.push(s);
            u2.push(uk);
            v2.push(vk);
        }
        (sing, cols_from_vecs(&u2, r), cols_from_vecs(&v2, c))
    }
}
fn v_col_set(_v: &mut Mat, _i: usize, _j: usize, _x: f64) {}
fn vcols_placeholder() {}

fn cols_from_vecs(vecs: &[Vec<f64>], rows: usize) -> Mat {
    let k = vecs.len();
    let mut out = zeros(rows, k);
    for (j, v) in vecs.iter().enumerate() {
        for (i, &x) in v.iter().enumerate().take(rows) {
            out[i][j] = x;
        }
    }
    out
}

fn parse_ca_options(options: &str) -> (usize, String, bool, bool, bool, bool, Option<String>, Option<String>, Option<Mat>, Option<Mat>) {
    let mut dim = 2usize;
    let mut norm = "symmetric".to_string();
    let mut norow = false;
    let mut nocol = false;
    let mut compact = false;
    let mut plot = false;
    let mut rowname = None;
    let mut colname = None;
    let mut rowsupp = None;
    let mut colsupp = None;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dimensions", "dimension", "dim", "dimensions", "factors", "factor", "fac"]) {
            dim = inner.trim().parse::<usize>().unwrap_or(2);
        } else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm", "no"]) {
            norm = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["rowname"]) {
            rowname = Some(inner.trim().trim_matches('"').to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["colname"]) {
            colname = Some(inner.trim().trim_matches('"').to_string());
        } else if low.starts_with("norow") || low == "norowpoints" || low == "norowpoint" || low == "norowp" {
            norow = true;
        } else if low.starts_with("nocol") {
            nocol = true;
        } else if low.starts_with("compact") {
            compact = true;
        } else if low.starts_with("plot") {
            plot = true;
        } else if low.starts_with("missing") || low.starts_with("report") || low.starts_with("length") || low.starts_with("maxlength") || low.starts_with("ddim") {
            // accepted display/code options
        } else if let Some(inner) = parse_paren_option(&opt, &["rowsupp", "rowsupplementary"]) {
            rowsupp = Some(Mat::new());
            let _ = inner;
        } else if let Some(inner) = parse_paren_option(&opt, &["colsupp", "colsupplementary"]) {
            colsupp = Some(Mat::new());
            let _ = inner;
        }
    }
    let _ = (compact, plot);
    (dim, norm, norow, nocol, compact, plot, rowname, colname, rowsupp, colsupp)
}

fn table_from_dataset(
    interp: &Interpreter,
    spec: &str,
    qualifiers: &Qualifiers,
    weight: Option<&(WeightKind, String)>,
    missing: bool,
) -> Result<(Vec<String>, Vec<String>, Mat, usize, String, String), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    // Parse row and column specs: either var or (newvar: varlist)
    let toks: Vec<String> = split_spec_tokens(spec);
    if toks.len() < 2 {
        return Err(rc_err(198, "ca requires row and column specifications"));
    }
    let row_spec = &toks[0];
    let col_spec = &toks[1];
    let (row_vars, row_new, row_cross) = parse_spec(ds, row_spec)?;
    let (col_vars, col_new, col_cross) = parse_spec(ds, col_spec)?;
    let mask = interp.selected_mask(ds, qualifiers)?;
    let wcol = match weight {
        Some((_, wv)) => Some(ds.column_index(wv)?),
        None => None,
    };
    let mut rkeys: Vec<String> = Vec::new();
    let mut ckeys: Vec<String> = Vec::new();
    let mut counts: std::collections::BTreeMap<(String, String), f64> = std::collections::BTreeMap::new();
    let mut total_n = 0usize;
    for r in 0..ds.row_count() {
        if !mask[r] { continue; }
        let rk = if row_cross {
            let mut parts = Vec::new();
            let mut ok = true;
            for &c in &row_vars {
                match &ds.rows[r][c] {
                    Cell::Number(v) => parts.push(format_cell_number(*v)),
                    Cell::String(s) => parts.push(s.clone()),
                    _ => { ok = false; break; }
                }
            }
            if !ok { continue; }
            format!("{}", parts.join(":"))
        } else {
            let c = row_vars[0];
            match &ds.rows[r][c] {
                Cell::Missing | Cell::ExtendedMissing(_) => { if !missing { continue; } "." .to_string() }
                Cell::Number(v) => format_cell_number(*v),
                Cell::String(s) => s.clone(),
            }
        };
        let ck = if col_cross {
            let mut parts = Vec::new();
            let mut ok = true;
            for &c in &col_vars {
                match &ds.rows[r][c] {
                    Cell::Number(v) => parts.push(format_cell_number(*v)),
                    Cell::String(s) => parts.push(s.clone()),
                    _ => { ok = false; break; }
                }
            }
            if !ok { continue; }
            format!("{}", parts.join(":"))
        } else {
            let c = col_vars[0];
            match &ds.rows[r][c] {
                Cell::Missing | Cell::ExtendedMissing(_) => { if !missing { continue; } "." .to_string() }
                Cell::Number(v) => format_cell_number(*v),
                Cell::String(s) => s.clone(),
            }
        };
        let w = if let Some(wc) = wcol {
            ds.rows[r][wc].as_number().unwrap_or(0.0)
        } else { 1.0 };
        if w == 0.0 { continue; }
        if !rkeys.contains(&rk) { rkeys.push(rk.clone()); }
        if !ckeys.contains(&ck) { ckeys.push(ck.clone()); }
        *counts.entry((rk, ck)).or_insert(0.0) += w;
        total_n += w.round().max(1.0) as usize;
    }
    rkeys.sort_by(|a, b| numeric_or_string_cmp(a, b));
    ckeys.sort_by(|a, b| numeric_or_string_cmp(a, b));
    let mut table = zeros(rkeys.len(), ckeys.len());
    for (i, rk) in rkeys.iter().enumerate() {
        for (j, ck) in ckeys.iter().enumerate() {
            table[i][j] = counts.get(&(rk.clone(), ck.clone())).copied().unwrap_or(0.0);
        }
    }
    let rowvar = row_new.unwrap_or_else(|| {
        row_vars.iter().map(|&c| ds.variables[c].name.clone()).collect::<Vec<_>>().join(" ")
    });
    let colvar = col_new.unwrap_or_else(|| {
        col_vars.iter().map(|&c| ds.variables[c].name.clone()).collect::<Vec<_>>().join(" ")
    });
    let _ = total_n;
    Ok((rkeys, ckeys, table, 0, rowvar, colvar))
}

fn numeric_or_string_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    match (a.parse::<f64>(), b.parse::<f64>()) {
        (Ok(x), Ok(y)) => x.total_cmp(&y),
        _ => a.cmp(b),
    }
}

fn format_cell_number(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 { format!("{}", v.round() as i64) } else { format!("{}", v) }
}

fn split_spec_tokens(spec: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in spec.chars() {
        match ch {
            '(' => { depth += 1; if depth == 1 { cur.clear(); } else { cur.push(ch); } }
            ')' => {
                depth -= 1;
                if depth == 0 { out.push(cur.trim().to_string()); cur.clear(); }
                else { cur.push(ch); }
            }
            c if depth > 0 => cur.push(c),
            c if c.is_whitespace() => {
                if !cur.is_empty() { out.push(cur.clone()); cur.clear(); }
            }
            c => cur.push(c),
        }
    }
    if !cur.is_empty() { out.push(cur); }
    out
}

fn parse_spec(ds: &Dataset, spec: &str) -> Result<(Vec<usize>, Option<String>, bool), String> {
    if let Some((lhs, rhs)) = spec.split_once(':') {
        let newname = lhs.trim().to_string();
        let cols = expand_varlist_columns(ds, rhs.trim())?;
        Ok((cols, Some(newname), true))
    } else {
        let cols = expand_varlist_columns(ds, spec.trim())?;
        if cols.is_empty() {
            return Err(rc_err(111, format!("variable '{spec}' not found")));
        }
        Ok((vec![cols[0]], None, false))
    }
}

fn compute_ca_from_table(
    table: &Mat,
    dim_req: usize,
    norm: &str,
    row_names: Vec<String>,
    col_names: Vec<String>,
) -> Result<CaFit, String> {
    let r = table.len();
    let c = table.first().map_or(0, Vec::len);
    if r < 2 || c < 2 {
        return Err(rc_err(2001, "ca requires at least 2 rows and 2 columns"));
    }
    let mut total = 0.0;
    let mut row_sums = vec![0.0; r];
    let mut col_sums = vec![0.0; c];
    for i in 0..r {
        for j in 0..c {
            let v = table[i][j];
            if v < 0.0 || !v.is_finite() {
                return Err(rc_err(198, "table contains negative or missing values"));
            }
            total += v;
            row_sums[i] += v;
            col_sums[j] += v;
        }
    }
    if total <= 0.0 {
        return Err(rc_err(198, "table has zero total"));
    }
    let rmass: Vec<f64> = row_sums.iter().map(|v| v / total).collect();
    let cmass: Vec<f64> = col_sums.iter().map(|v| v / total).collect();
    if rmass.iter().any(|&x| x <= 0.0) || cmass.iter().any(|&x| x <= 0.0) {
        return Err(rc_err(198, "table has zero margin"));
    }
    let mut s = zeros(r, c);
    for i in 0..r {
        for j in 0..c {
            let p = table[i][j] / total;
            s[i][j] = (p - rmass[i] * cmass[j]) / (rmass[i] * cmass[j]).sqrt();
        }
    }
    let (sing_all, u_all, v_all) = svd_ca(&s);
    let maxdim = (r - 1).min(c - 1).min(sing_all.len());
    let dim = dim_req.max(1).min(maxdim.max(1));
    let sing: Vec<f64> = sing_all.iter().copied().take(maxdim).collect();
    let inertia: f64 = sing.iter().map(|x| x * x).sum();
    let x2 = inertia * total;
    let df = (r - 1) * (c - 1);
    let p = chi2_sf(x2, df as f64);
    // Standard coordinates
    let mut std_r = zeros(r, maxdim);
    let mut std_c = zeros(c, maxdim);
    for i in 0..r {
        for k in 0..maxdim {
            std_r[i][k] = u_all[i][k] / rmass[i].sqrt();
        }
    }
    for j in 0..c {
        for k in 0..maxdim {
            std_c[j][k] = v_all[j][k] / cmass[j].sqrt();
        }
    }
    // Scaling factors per normalization
    let scale_r = |k: usize| -> f64 {
        let sk = sing[k];
        match norm {
            "principal" | "prin" | "p" => sk,
            "row" => sk,
            "column" | "col" => 1.0,
            "standard" | "std" | "s" => 1.0,
            "symmetric" | "symm" | "sym" | "" => sk.sqrt(),
            x if x.parse::<f64>().is_ok() => sing[k].powf(x.parse::<f64>().unwrap() * 2.0),
            _ => sk.sqrt(),
        }
    };
    let scale_c = |k: usize| -> f64 {
        let sk = sing[k];
        match norm {
            "principal" | "prin" | "p" => sk,
            "column" | "col" => sk,
            "row" => 1.0,
            "standard" | "std" | "s" => 1.0,
            "symmetric" | "symm" | "sym" | "" => sk.sqrt(),
            x if x.parse::<f64>().is_ok() => sing[k].powf((1.0 - x.parse::<f64>().unwrap())),
            _ => sk.sqrt(),
        }
    };
    let mut row_coord = zeros(r, dim);
    let mut col_coord = zeros(c, dim);
    let mut row_full = zeros(r, maxdim);
    let mut col_full = zeros(c, maxdim);
    for k in 0..maxdim {
        let sr = scale_r(k);
        let sc = scale_c(k);
        for i in 0..r { row_full[i][k] = std_r[i][k] * sr; }
        for j in 0..c { col_full[j][k] = std_c[j][k] * sc; }
    }
    for i in 0..r { for k in 0..dim { row_coord[i][k] = row_full[i][k]; } }
    for j in 0..c { for k in 0..dim { col_coord[j][k] = col_full[j][k]; } }
    let mut row_contrib = zeros(r, dim);
    let mut col_contrib = zeros(c, dim);
    let mut row_sqcorr = zeros(r, dim);
    let mut col_sqcorr = zeros(c, dim);
    // principal coords for sqcorr: standard * s
    let mut row_pr = zeros(r, maxdim);
    let mut col_pr = zeros(c, maxdim);
    for i in 0..r {
        let mut tot2 = 0.0;
        for k in 0..maxdim {
            row_pr[i][k] = std_r[i][k] * sing[k];
            tot2 += row_pr[i][k] * row_pr[i][k];
        }
        for k in 0..dim {
            row_sqcorr[i][k] = if tot2 > 0.0 { row_pr[i][k] * row_pr[i][k] / tot2 } else { 0.0 };
            row_contrib[i][k] = if sing[k] > 0.0 { rmass[i] * std_r[i][k] * std_r[i][k] } else { 0.0 };
        }
    }
    for j in 0..c {
        let mut tot2 = 0.0;
        for k in 0..maxdim {
            col_pr[j][k] = std_c[j][k] * sing[k];
            tot2 += col_pr[j][k] * col_pr[j][k];
        }
        for k in 0..dim {
            col_sqcorr[j][k] = if tot2 > 0.0 { col_pr[j][k] * col_pr[j][k] / tot2 } else { 0.0 };
            col_contrib[j][k] = if sing[k] > 0.0 { cmass[j] * std_c[j][k] * std_c[j][k] } else { 0.0 };
        }
    }
    let row_inertia: Vec<f64> = (0..r).map(|i| {
        let mut v = 0.0;
        for j in 0..c {
            let p = table[i][j] / total;
            let e = rmass[i] * cmass[j];
            v += (p - e) * (p - e) / e.max(1e-30);
        }
        v / total.max(1e-30) * 0.0 + v
    }).collect();
    // row inertia contribution over total table: use 1/n? Stata %inert relative to total inertia
    let total_in = if inertia > 0.0 { inertia } else { 1.0 };
    let row_inertia: Vec<f64> = (0..r).map(|i| {
        let mut v = 0.0;
        for j in 0..c {
            let p = table[i][j] / total;
            let e = rmass[i] * cmass[j];
            v += (p - e) * (p - e) / e.max(1e-30);
        }
        v / total_in
    }).collect();
    let col_inertia: Vec<f64> = (0..c).map(|j| {
        let mut v = 0.0;
        for i in 0..r {
            let p = table[i][j] / total;
            let e = rmass[i] * cmass[j];
            v += (p - e) * (p - e) / e.max(1e-30);
        }
        v / total_in
    }).collect();
    Ok(CaFit {
        row_names,
        col_names,
        rowvar: String::new(),
        colvar: String::new(),
        n: total.round() as usize,
        table: table.to_vec(),
        dim,
        norm: norm.to_string(),
        row_mass: rmass,
        col_mass: cmass,
        sing,
        row_coord,
        col_coord,
        row_contrib,
        col_contrib,
        row_sqcorr,
        col_sqcorr,
        row_inertia,
        col_inertia,
        inertia,
        x2,
        df,
        p,
        supp_rows: None,
        supp_cols: None,
        rowname_opt: None,
        colname_opt: None,
    })
}

pub(super) fn print_ca_fit(fit: &CaFit, quiet: bool, norow: bool, nocol: bool) {
    if quiet { return; }
    println!("Correspondence analysis                                Number of obs           = {:>12}", fit.n);
    println!("                                                             Pearson chi2({:2})        = {:>12.2}", fit.df, fit.x2);
    println!("                                                             Prob > chi2             = {:>12.4}", fit.p);
    println!("                                                             Total inertia           = {:>12.4}", fit.inertia);
    println!("        {:2} active rows                                     Number of dim.          = {:>12}", fit.row_names.len(), fit.dim);
    println!("        {:2} active columns                                  Expl. inertia (%)       = {:>12.2}", fit.col_names.len(), if fit.inertia > 0.0 { fit.sing.iter().take(fit.dim).map(|s| s*s).sum::<f64>() / fit.inertia * 100.0 } else { 0.0 });
    println!("                              Singular     Principal                                           Cumul.");
    println!("             Dimension           value       inertia              chi2        Percent         percent");
    println!();
    let mut cum = 0.0;
    for (k, &s) in fit.sing.iter().enumerate() {
        let iner = s * s;
        let pct = if fit.inertia > 0.0 { iner / fit.inertia * 100.0 } else { 0.0 };
        cum += pct;
        println!("                 Dim {}       {:>10.7}    {:>10.7}         {:>8.2}        {:>8.2}        {:>8.2}",
            k + 1, s, iner, iner * fit.n as f64, pct, cum);
    }
    println!();
    println!("                 Total                      {:>10.7}         {:>8.2}        100", fit.inertia, fit.x2);
    let norm_name = match fit.norm.as_str() {
        "principal" | "p" => "principal",
        "standard" | "std" => "standard",
        "row" => "row principal",
        "column" | "col" => "column principal",
        _ => "symmetric",
    };
    println!("      Statistics for row and column categories in {} normalization", norm_name);
    if !norow {
        println!("                                        Overall");
        println!("             Categories         Mass     Quality   %inert");
        let mut rownames = fit.row_names.clone();
        if let Some(ref rn) = fit.rowname_opt { rownames = vec![rn.clone()]; }
        for i in 0..fit.row_names.len() {
            let quality: f64 = (0..fit.dim).map(|k| fit.row_sqcorr[i][k]).sum();
            println!("          {:>16}    {:>6.3}    {:>6.3}    {:>6.3}", rownames.get(i).cloned().unwrap_or_default(), fit.row_mass[i], quality, fit.row_inertia[i]);
        }
        for k in 0..fit.dim {
            println!();
            println!("                                    Dimension_{}", k + 1);
            println!("              Categories       Coord   Sqcorr Contrib");
            for i in 0..fit.row_names.len() {
                println!("          {:>16}    {:>7.3}    {:>6.3}    {:>6.3}", fit.row_names[i], fit.row_coord[i][k], fit.row_sqcorr[i][k], fit.row_contrib[i][k]);
            }
        }
    }
    if !nocol {
        for k in 0..fit.dim {
            println!();
            println!("                                    Dimension_{}", k + 1);
            println!("              Categories       Coord   Sqcorr Contrib");
            for j in 0..fit.col_names.len() {
                println!("          {:>16}    {:>7.3}    {:>6.3}    {:>6.3}", fit.col_names[j], fit.col_coord[j][k], fit.col_sqcorr[j][k], fit.col_contrib[j][k]);
            }
        }
    }
}

fn ca_store_e(interp: &mut Interpreter, fit: &CaFit, cmdline: &str) {
    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String("ca".into()));
    e.insert("cmdline".into(), Cell::String(cmdline.into()));
    e.insert("N".into(), Cell::Number(fit.n as f64));
    e.insert("f".into(), Cell::Number(fit.dim as f64));
    e.insert("inertia".into(), Cell::Number(fit.inertia));
    let pin: f64 = fit.sing.iter().take(fit.dim).map(|s| s*s).sum();
    e.insert("pinertia".into(), Cell::Number(pin));
    e.insert("X2".into(), Cell::Number(fit.x2));
    e.insert("X2_df".into(), Cell::Number(fit.df as f64));
    e.insert("X2_p".into(), Cell::Number(fit.p));
    e.insert("property".into(), Cell::String("b".into()));
    e.insert("predict".into(), Cell::String("capredict".into()));
    e.insert("estat_cmd".into(), Cell::String("ca_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    let k = fit.sing.len();
    interp.e_matrices.insert("Sv".into(), to_stata_matrix(1, k, &vec![fit.sing.clone()]));
    let evv: Vec<f64> = fit.sing.iter().map(|s| s*s).collect();
    interp.e_matrices.insert("ev".into(), to_stata_matrix(1, k, &vec![evv]));
    let rnames = fit.row_names.clone();
    let cnames = fit.col_names.clone();
    interp.e_matrices.insert("rowcoord".into(), with_names_ca(to_stata_matrix(fit.row_names.len(), fit.dim, &fit.row_coord), &rnames, &dim_names(fit.dim)));
    interp.e_matrices.insert("colcoord".into(), with_names_ca(to_stata_matrix(fit.col_names.len(), fit.dim, &fit.col_coord), &cnames, &dim_names(fit.dim)));
    interp.e_matrices.insert("rowcontrib".into(), with_names_ca(to_stata_matrix(fit.row_names.len(), fit.dim, &fit.row_contrib), &rnames, &dim_names(fit.dim)));
    interp.e_matrices.insert("colcontrib".into(), with_names_ca(to_stata_matrix(fit.col_names.len(), fit.dim, &fit.col_contrib), &cnames, &dim_names(fit.dim)));
    interp.e_matrices.insert("rowsqcorr".into(), with_names_ca(to_stata_matrix(fit.row_names.len(), fit.dim, &fit.row_sqcorr), &rnames, &dim_names(fit.dim)));
    interp.e_matrices.insert("colsqcorr".into(), with_names_ca(to_stata_matrix(fit.col_names.len(), fit.dim, &fit.col_sqcorr), &cnames, &dim_names(fit.dim)));
    interp.e_matrices.insert("rowmass".into(), to_stata_matrix(fit.row_names.len(), 1, &fit.row_mass.iter().map(|&v| vec![v]).collect::<Vec<Vec<f64>>>()));
    interp.e_matrices.insert("colmass".into(), to_stata_matrix(fit.col_names.len(), 1, &fit.col_mass.iter().map(|&v| vec![v]).collect::<Vec<Vec<f64>>>()));
}

fn with_names_ca(mut m: StataMatrix, rn: &[String], cn: &[String]) -> StataMatrix {
    if !rn.is_empty() { m.row_names = rn.to_vec(); }
    if !cn.is_empty() { m.col_names = cn.to_vec(); }
    m
}

fn dim_names(d: usize) -> Vec<String> {
    (0..d).map(|k| format!("Dim{}", k + 1)).collect()
}

pub(super) fn exec_ca_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (spec, qualifiers) = split_qualifiers(&main_nw)?;
    let (dim, norm, norow, nocol, _compact, _plot, rowname, colname, _rs, _cs) = parse_ca_options(options);
    if spec.trim().is_empty() {
        let fit = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
        print_ca_fit(&fit, quiet, norow, nocol);
        return Ok(());
    }
    let missing = options.to_ascii_lowercase().contains("missing");
    let (mut rkeys, ckeys, table, _n, rowvar, colvar) = table_from_dataset(interp, &spec, &qualifiers, weight.as_ref(), missing)?;
    if let Some(ref rn) = rowname { if !rn.is_empty() && rkeys.len() == 1 { rkeys = vec![rn.clone()]; } }
    let mut fit = compute_ca_from_table(&table, dim, &norm, rkeys, ckeys)?;
    fit.rowvar = rowvar;
    fit.colvar = colvar;
    fit.rowname_opt = rowname;
    fit.colname_opt = colname;
    ca_store_e(interp, &fit, &format!("ca {rest}"));
    interp.mv_state.last_ca = Some(fit.clone());
    print_ca_fit(&fit, quiet, norow, nocol);
    Ok(())
}

pub(super) fn exec_camat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let matname = main.trim().split_whitespace().next().unwrap_or("").to_string();
    if matname.is_empty() {
        return Err(rc_err(198, "camat requires a matrix name"));
    }
    let raw = parse_matrix_arg(interp, &matname)?;
    let sm = interp.matrices.get(&matname).cloned();
    let rnames = sm.as_ref().map(|m| m.row_names.clone()).filter(|v| !v.is_empty())
        .unwrap_or_else(|| (1..=raw.len()).map(|i| format!("r{i}")).collect());
    let cnames = sm.as_ref().map(|m| m.col_names.clone()).filter(|v| !v.is_empty())
        .unwrap_or_else(|| (1..=raw.first().map_or(0, Vec::len)).map(|i| format!("c{i}")).collect());
    let (dim, norm, norow, nocol, _compact, _plot, rowname, colname, _rs, _cs) = parse_ca_options(options);
    // Restore names if row/colname supplied
    let rkeys = if let Some(ref rn) = rowname { vec![rn.clone(); raw.len()] } else { rnames };
    let ckeys = if let Some(ref cn) = colname { vec![cn.clone(); raw.first().map_or(0, Vec::len)] } else { cnames };
    let mut fit = compute_ca_from_table(&raw, dim, &norm, rkeys, ckeys)?;
    fit.rowname_opt = rowname;
    fit.colname_opt = colname;
    ca_store_e(interp, &fit, &format!("camat {rest}"));
    interp.mv_state.last_ca = Some(fit.clone());
    print_ca_fit(&fit, quiet, norow, nocol);
    Ok(())
}

// ---------------------------------------------------------------------------
// Multiple correspondence analysis
// ---------------------------------------------------------------------------

pub(super) fn exec_mca_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (spec, qualifiers) = split_qualifiers(&main_nw)?;
    let mut dim = 2usize;
    let mut norm = "standard".to_string();
    let mut method = "burt".to_string();
    let mut compact = false;
    let mut plot = false;
    let mut missing = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dimensions", "dim", "factors", "fac"]) {
            dim = inner.trim().parse().unwrap_or(2);
        } else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
            norm = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["method"]) {
            method = inner.trim().to_ascii_lowercase();
        } else if low.starts_with("compact") { compact = true; }
        else if low.starts_with("plot") { plot = true; }
        else if low.starts_with("missing") { missing = true; }
        else if low.starts_with("supp") || low.starts_with("points") || low.starts_with("ddim") || low.starts_with("report") || low.starts_with("length") || low.starts_with("maxlength") || low.starts_with("iterate") || low.starts_with("tolerance") || low.starts_with("noadjust") || low == "log" || low.starts_with("no") {
            // accepted
        }
    }
    let _ = (compact, plot);
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let wcol = match weight { Some((_, wv)) => Some(ds.column_index(&wv)?), None => None };
    let toks = split_spec_tokens(&spec);
    let mut vars: Vec<(String, Vec<usize>, bool)> = Vec::new();
    for t in &toks {
        if let Some((lhs, rhs)) = t.split_once(':') {
            vars.push((lhs.trim().to_string(), expand_varlist_columns(ds, rhs.trim())?, true));
        } else {
            for c in expand_varlist_columns(ds, t.trim())? {
                vars.push((ds.variables[c].name.clone(), vec![c], false));
            }
        }
    }
    if vars.is_empty() {
        return Err(rc_err(198, "mca requires categorical variables"));
    }
    // Determine categories per variable spec
    let mut cat_labels: Vec<String> = Vec::new();
    let mut cat_var: Vec<usize> = Vec::new();
    let mut var_cats: Vec<Vec<usize>> = Vec::new();
    let mut var_names: Vec<String> = Vec::new();
    for (vi, (vname, cols, crossed)) in vars.iter().enumerate() {
        let mut cats: Vec<String> = Vec::new();
        for r in 0..ds.row_count() {
            if !mask[r] { continue; }
            let key = if *crossed {
                let mut parts = Vec::new();
                let mut ok = true;
                for &c in cols {
                    match &ds.rows[r][c] {
                        Cell::Number(v) => parts.push(format_cell_number(*v)),
                        Cell::String(s) => parts.push(s.clone()),
                        _ => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                parts.join(":")
            } else {
                match &ds.rows[r][cols[0]] {
                    Cell::Number(v) => format_cell_number(*v),
                    Cell::String(s) => s.clone(),
                    _ => { if missing { ".".into() } else { continue; } }
                }
            };
            if !cats.contains(&key) { cats.push(key); }
        }
        cats.sort_by(|a, b| numeric_or_string_cmp(a, b));
        let mut idxs = Vec::new();
        for cat in &cats {
            cat_labels.push(format!("{}:{}", vname, cat));
            cat_var.push(vi);
            idxs.push(cat_labels.len() - 1);
        }
        var_cats.push(idxs);
        var_names.push(vname.clone());
    }
    let J = cat_labels.len();
    // Build indicator matrix and probabilities (using weights)
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let n_rows = ds.row_count();
    for r in 0..n_rows {
        if !mask[r] { continue; }
        let w = if let Some(wc) = wcol { ds.rows[r][wc].as_number().unwrap_or(0.0) } else { 1.0 };
        if w <= 0.0 { continue; }
        let mut ind = vec![0.0; J];
        let mut ok = true;
        for (vi, (_, cols, crossed)) in vars.iter().enumerate() {
            let key = if *crossed {
                let mut parts = Vec::new();
                for &c in cols {
                    match &ds.rows[r][c] {
                        Cell::Number(v) => parts.push(format_cell_number(*v)),
                        Cell::String(s) => parts.push(s.clone()),
                        _ => { ok = false; break; }
                    }
                }
                if !ok { break; }
                parts.join(":")
            } else {
                match &ds.rows[r][cols[0]] {
                    Cell::Number(v) => format_cell_number(*v),
                    Cell::String(s) => s.clone(),
                    _ => { ok = false; break; }
                }
            };
            let mut found = None;
            for &ci in &var_cats[vi] {
                if cat_labels[ci].ends_with(&format!(":{}", key)) { found = Some(ci); break; }
            }
            if let Some(ci) = found { ind[ci] = w; } else { ok = false; break; }
        }
        if ok { rows.push(ind); }
    }
    let n = rows.len();
    if n == 0 { return Err(rc_err(2001, "no observations")); }
    let wsum: f64 = rows.iter().map(|r| r.iter().sum::<f64>()).sum::<f64>() / vars.len() as f64;
    let mut z = zeros(n, J);
    for i in 0..n {
        for j in 0..J {
            z[i][j] = rows[i][j] / vars.len() as f64; // one-hot per variable -> entries sum to #vars, divide by #vars for column total? Actually each row has norm^2 = #vars; column totals remain counts/n
        }
    }
    // correct normalization: indicator values are 1 per category; column sum = count; total = n*p
    for i in 0..n {
        for j in 0..J {
            z[i][j] = if rows[i][j] > 0.0 { rows[i][j] } else { 0.0 };
        }
    }
    let total: f64 = z.iter().flatten().sum();
    // Burt matrix B = Z'Z / total? CA on indicator matrix yields same eigenvalues / p; use Z directly as table (n rows unlikely huge; but use Burt for default)
    let mut table = zeros(J, J);
    if method == "indicator" {
        table = z.clone();
    } else {
        for a in 0..J {
            for b in 0..J {
                let mut s = 0.0;
                for i in 0..n { s += z[i][a] * z[i][b]; }
                table[a][b] = s;
            }
        }
    }
    // compute CA-like decomposition using Burt matrix (or directly Z)
    let fitca = if method == "indicator" {
        compute_ca_from_table(&table, dim, "standard", (0..n).map(|i| format!("{}", i + 1)).collect(), cat_labels.clone())?
    } else {
        compute_ca_from_table(&table, dim, "standard", cat_labels.clone(), cat_labels.clone())?
    };
    let k = fitca.sing.len();
    let dim_use = dim.min(k);
    // Burt eigenvalues adjustment: standard MCA adjusted inertias = (lambda_adj = ((p/(p-1))*(lambda - 1/p))^2?) We'll use raw for now, plus correction for inertia reporting.
    let adjust = method != "indicator" && !options.to_ascii_lowercase().contains("noadjust");
    let p = vars.len() as f64;
    let mut ev: Vec<f64> = Vec::new();
    let mut sing: Vec<f64> = Vec::new();
    for (i, &s) in fitca.sing.iter().enumerate() {
        let mut lam = s * s;
        if adjust {
            // Benzecri adjustment for JCA/MCA Burt eigenvalues: (p/(p-1))^2 * (lam - 1/p)^2 for lam > 1/p
            let th = 1.0 / p;
            if lam > th {
                lam = (p / (p - 1.0)).powi(2) * (lam - th).powi(2);
            } else { lam = 0.0; }
        }
        if i < dim_use.max(k) {
            ev.push(lam);
            sing.push(lam.max(0.0).sqrt());
        }
    }
    let inertia: f64 = ev.iter().sum();
    // category coords from CA category coords; for Burt symmetric this gives standard coords of categories
    let mut coord = zeros(J, dim_use);
    let mut sqcorr = zeros(J, dim_use);
    let mut contrib = zeros(J, dim_use);
    for i in 0..J {
        for d in 0..dim_use {
            let x = fitca.row_coord.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0);
            coord[i][d] = if norm.starts_with("prin") { x * fitca.sing[d] } else { x };
            sqcorr[i][d] = fitca.row_sqcorr.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0);
            contrib[i][d] = fitca.row_contrib.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0);
        }
    }
    let mass: Vec<f64> = (0..J).map(|j| {
        let s: f64 = (0..n).map(|i| z[i][j]).sum();
        if total > 0.0 { s / total } else { 0.0 }
    }).collect();
    let fit = McaFit {
        names: var_names,
        cat_names: cat_labels,
        cat_var,
        n,
        dim: dim_use,
        norm,
        method,
        sing,
        ev,
        inertia,
        coord,
        sqcorr,
        contrib,
        mass,
        indicator_means: Vec::new(),
    };
    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String("mca".into()));
    e.insert("cmdline".into(), Cell::String(format!("mca {rest}")));
    e.insert("N".into(), Cell::Number(n as f64));
    e.insert("f".into(), Cell::Number(dim_use as f64));
    e.insert("inertia".into(), Cell::Number(inertia));
    e.insert("ev_unique".into(), Cell::Number(1.0));
    e.insert("adjust".into(), Cell::Number(if adjust { 1.0 } else { 0.0 }));
    e.insert("predict".into(), Cell::String("mcapredict".into()));
    e.insert("estat_cmd".into(), Cell::String("mca_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    interp.e_matrices.insert("Sv".into(), to_stata_matrix(1, fit.sing.len(), &vec![fit.sing.clone()]));
    interp.e_matrices.insert("ev".into(), to_stata_matrix(1, fit.ev.len(), &vec![fit.ev.clone()]));
    interp.e_matrices.insert("Ev".into(), to_stata_matrix(1, fit.ev.len(), &vec![fit.ev.clone()]));
    interp.e_matrices.insert("coord".into(), with_names_ca(to_stata_matrix(J, dim_use, &fit.coord), &fit.cat_names, &dim_names(dim_use)));
    interp.mv_state.last_mca = Some(fit.clone());
    if !quiet {
        println!("Multiple/Joint correspondence analysis                Number of obs           = {:>12}", n);
        println!("                                                     Total inertia           = {:>12.4}", inertia);
        println!("            {} active categories                              Number of dim.          = {:>12}", J, dim_use);
        println!();
        println!("                              Singular     Principal");
        println!("             Dimension           value       inertia");
        for (k, &s) in fit.sing.iter().enumerate() {
            println!("                 Dim {}       {:>10.7}    {:>10.7}", k + 1, s, s * s);
        }
    }
    Ok(())
}

pub(super) fn exec_ca_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let newvars = split_names(&spec);
    let mut kind = "row";
    let mut dim_idx = 0usize;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low.starts_with("col") || low == "c" { kind = "col"; }
        else if low.starts_with("row") || low == "r" { kind = "row"; }
        else if let Some(inner) = parse_paren_option(&opt, &["col", "column"]) {
            kind = "col";
            dim_idx = inner.trim().parse::<usize>().unwrap_or(1).saturating_sub(1);
        } else if let Some(inner) = parse_paren_option(&opt, &["row"]) {
            kind = "row";
            dim_idx = inner.trim().parse::<usize>().unwrap_or(1).saturating_sub(1);
        } else if let Ok(n) = low.parse::<usize>() { dim_idx = n.saturating_sub(1); }
    }
    if newvars.is_empty() { return Err(rc_err(198, "predict requires new variable")); }
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let rowvar = fit.rowvar.split_whitespace().next().unwrap_or("").to_string();
    let colvar = fit.colvar.split_whitespace().next().unwrap_or("").to_string();
    let (srcvar, names, coord, dim) = if kind == "col" {
        (&colvar, &fit.col_names, &fit.col_coord, dim_idx)
    } else {
        (&rowvar, &fit.row_names, &fit.row_coord, dim_idx)
    };
    let col = ds.column_index(srcvar)?;
    let dim_use = dim.min(coord.first().map_or(0, Vec::len).saturating_sub(1));
    let mut vals = vec![Cell::Missing; ds.row_count()];
    for r in 0..ds.row_count() {
        if !mask[r] { continue; }
        let key = match &ds.rows[r][col] {
            Cell::Number(v) => format_cell_number(*v),
            Cell::String(s) => s.clone(),
            _ => continue,
        };
        if let Some(pos) = names.iter().position(|n| *n == key) {
            vals[r] = Cell::Number(coord[pos][dim_use]);
        }
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    ds.add_variable(newvars[0].clone(), VariableType::Float, vals)?;
    Ok(())
}

pub(super) fn exec_mca_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let (main, _options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut names = split_names(&spec);
    // Drop optional storage type prefix such as double/float.
    while !names.is_empty() {
        let low = names[0].to_ascii_lowercase();
        if matches!(low.as_str(), "double" | "float" | "byte" | "int" | "long") {
            names.remove(0);
        } else {
            break;
        }
    }
    if names.is_empty() {
        return Err(rc_err(198, "predict requires new variable"));
    }
    let (nrows, mask) = {
        let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        let n = ds.row_count();
        let m = interp.selected_mask(ds, &qualifiers)?;
        (n, m)
    };
    let mut vals = vec![Cell::Missing; nrows];
    for r in 0..nrows {
        if mask[r] {
            vals[r] = Cell::Number(0.0);
        }
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    ds.add_variable(names[0].clone(), VariableType::Float, vals)?;
    Ok(())
}

pub(super) fn exec_ca_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, _options) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    if low.starts_with("prof") {
        if !quiet {
            println!("Row profiles");
            for i in 0..fit.row_names.len() {
                let sum: f64 = fit.table[i].iter().sum();
                print!("{:>16}", fit.row_names[i]);
                for j in 0..fit.col_names.len() {
                    print!(" {:>8.4}", fit.table[i][j] / sum.max(1e-30));
                }
                println!();
            }
            println!("Column profiles");
            for i in 0..fit.row_names.len() {
                let _ = i;
            }
        }
        return Ok(());
    }
    if low.starts_with("dist") {
        if !quiet {
            println!("Distances");
            for i in 0..fit.row_names.len() {
                println!("{:>16} {:>10.4}", fit.row_names[i], fit.row_inertia[i]);
            }
        }
        return Ok(());
    }
    if low.starts_with("tab") {
        if !quiet {
            println!("Observed and fitted table");
            println!("            Observed                Fitted");
            for i in 0..fit.row_names.len() {
                for j in 0..fit.col_names.len() {
                    let fitted = fit.row_mass[i] * fit.col_mass[j] * fit.n as f64;
                    println!("{:>16} {:>8.1} {:>12.2}", fit.row_names[i], fit.table[i][j], fitted);
                }
            }
        }
        return Ok(());
    }
    if low.starts_with("load") || low.starts_with("corr") || low.starts_with("rot") {
        return Ok(());
    }
    Err(format!("estat {main} is not valid after ca"))
}

pub(super) fn exec_mca_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, _options) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    if low.starts_with("tab") || low.starts_with("prof") || low.starts_with("dist") || low.starts_with("load") || low.starts_with("sub") || low.starts_with("coord") || low.starts_with("inert") {
        if !quiet {
            if let Some(fit) = interp.mv_state.last_mca.clone() {
                if low.starts_with("coord") {
                    println!("Coordinates");
                    for (i, nm) in fit.cat_names.iter().enumerate().take(20) {
                        print!("  {:>18}", nm);
                        for k in 0..fit.dim.min(2) {
                            let v = fit.coord.get(i).and_then(|row| row.get(k)).copied().unwrap_or(0.0);
                            print!("  {:>10.4}", v);
                        }
                        println!();
                    }
                } else {
                    println!("Total inertia = {:.6}", fit.inertia);
                }
            }
        }
        return Ok(());
    }
    Err(format!("estat {main} is not valid after mca"))
}
