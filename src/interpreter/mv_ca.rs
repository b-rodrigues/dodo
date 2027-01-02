#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]
//! Correspondence analysis commands: ca, camat, mca and their postestimation.
//!
//! Reference:
//! - <https://www.stata.com/manuals/mvca.pdf>
//! - <https://www.stata.com/manuals/mvcapostestimation.pdf>
//! - <https://www.stata.com/manuals/mvmca.pdf>
//! - <https://www.stata.com/manuals/mvmcapostestimation.pdf>

use super::*;
use super::mv_cmds::parse_matrix_arg;
use crate::mv::*;
use crate::output::{print, println};
use crate::regression::chi2_sf;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct CaFit {
    pub row_names: Vec<String>,
    pub col_names: Vec<String>,
    pub rowvar: String,
    pub colvar: String,
    #[serde(default)]
    pub row_src_cols: Vec<String>,
    #[serde(default)]
    pub col_src_cols: Vec<String>,
    pub n: usize,
    pub total: f64,
    pub table: Mat,
    pub dim: usize,
    pub norm: String,
    pub row_mass: Vec<f64>,
    pub col_mass: Vec<f64>,
    pub sing: Vec<f64>,
    pub std_r: Mat, // r x maxdim (standard coordinates)
    pub std_c: Mat, // c x maxdim
    pub row_coord: Mat, // r x dim (normalized coordinates)
    pub col_coord: Mat, // c x dim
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
    pub supp_row_names: Vec<String>,
    pub supp_col_names: Vec<String>,
    pub supp_row_mass: Vec<f64>,
    pub supp_col_mass: Vec<f64>,
    pub supp_row_coord: Mat,
    pub supp_col_coord: Mat,
    pub supp_row_pr: Mat,
    pub supp_col_pr: Mat,
    pub supp_row_sqcorr: Mat,
    pub supp_col_sqcorr: Mat,
    pub rowname_opt: Option<String>,
    pub colname_opt: Option<String>,
    pub from_matrix: bool,
    pub sample_mask: Vec<bool>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct McaVarSpec {
    pub name: String,
    pub cols: Vec<usize>,
    pub crossed: bool,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct McaFit {
    pub names: Vec<String>,
    pub var_specs: Vec<McaVarSpec>,
    pub cat_names: Vec<String>,
    pub cat_keys: Vec<String>,
    pub cat_var: Vec<usize>,
    pub var_cats: Vec<Vec<usize>>,
    pub n: usize,
    pub total_w: f64,
    pub dim: usize,
    pub norm: String,
    pub method: String,
    pub adjust: bool,
    pub missing: bool,
    pub phi: Vec<f64>,   // Burt eigenvalues (singular values of S)
    pub sing: Vec<f64>,  // sqrt(ev)
    pub ev: Vec<f64>,    // principal inertias (adjusted/unadjusted/indicator)
    pub inertia: f64,
    pub std_coord: Mat,  // n_cats x n_modes (standard coordinates A)
    pub coord: Mat,      // n_cats x dim (normalized coordinates)
    pub sqcorr: Mat,     // n_cats x dim
    pub contrib: Mat,    // n_cats x dim
    pub mass: Vec<f64>,
    pub col_inertia: Vec<f64>,
    pub subinertia: Option<Mat>, // q x q for JCA
    pub sample_mask: Vec<bool>,
    #[serde(default)]
    pub supp_names: Vec<String>,
    #[serde(default)]
    pub supp_var_specs: Vec<McaVarSpec>,
    #[serde(default)]
    pub supp_cat_names: Vec<String>,
    #[serde(default)]
    pub supp_cat_keys: Vec<String>,
    #[serde(default)]
    pub supp_cat_var: Vec<usize>,
    #[serde(default)]
    pub supp_var_cats: Vec<Vec<usize>>,
    #[serde(default)]
    pub supp_mass: Vec<f64>,
    #[serde(default)]
    pub supp_std_coord: Mat,
    #[serde(default)]
    pub supp_prin_coord: Mat,
    #[serde(default)]
    pub supp_coord: Mat,
    #[serde(default)]
    pub supp_sqcorr: Mat,
}

/// Canonicalize column signs of U/V: first entry with |x| > 1e-12 is positive.
fn canonicalize_first_nonzero(u: &mut Mat, v: &mut Mat) {
    let k = u.first().map_or(0, Vec::len);
    for j in 0..k {
        let mut sign = 1.0;
        for row in u.iter() {
            if row[j].abs() > 1e-12 {
                if row[j] < 0.0 {
                    sign = -1.0;
                }
                break;
            }
        }
        if sign < 0.0 {
            for row in u.iter_mut() {
                row[j] = -row[j];
            }
            for row in v.iter_mut() {
                if j < row.len() {
                    row[j] = -row[j];
                }
            }
        }
    }
}

fn svd_ca(smat: &Mat) -> (Vec<f64>, Mat, Mat) {
    let r = smat.len();
    let c = smat.first().map_or(0, Vec::len);
    if r == 0 || c == 0 {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let (sing, mut u, mut v) = if r <= c {
        let st = transpose(smat);
        let sst = matmul(smat, &st);
        let (vals, u_eig) = eigen_symmetric(&sst);
        let mut sing = Vec::new();
        let mut u2: Vec<Vec<f64>> = Vec::new();
        let mut v2: Vec<Vec<f64>> = Vec::new();
        for k in 0..r {
            let lam = vals[k].max(0.0);
            if lam <= 1e-14 {
                continue;
            }
            let s = lam.sqrt();
            let uk: Vec<f64> = (0..r).map(|i| u_eig[i][k]).collect();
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
        let (vals, v_eig) = eigen_symmetric(&sst);
        let mut sing = Vec::new();
        let mut u2: Vec<Vec<f64>> = Vec::new();
        let mut v2: Vec<Vec<f64>> = Vec::new();
        for k in 0..c {
            let lam = vals[k].max(0.0);
            if lam <= 1e-14 {
                continue;
            }
            let s = lam.sqrt();
            let vk: Vec<f64> = (0..c).map(|i| v_eig[i][k]).collect();
            let uk_raw = matvec(smat, &vk);
            let uk: Vec<f64> = uk_raw.iter().map(|x| x / s).collect();
            sing.push(s);
            u2.push(uk);
            v2.push(vk);
        }
        (sing, cols_from_vecs(&u2, r), cols_from_vecs(&v2, c))
    };
    canonicalize_first_nonzero(&mut u, &mut v);
    (sing, u, v)
}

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

fn normalize_ca_norm(raw: &str) -> String {
    let low = raw.trim().to_ascii_lowercase();
    match low.as_str() {
        "" | "symmetric" | "symm" | "sym" => "symmetric".to_string(),
        "principal" | "prin" | "p" => "principal".to_string(),
        "standard" | "std" | "s" => "standard".to_string(),
        "rprincipal" | "rowprincipal" | "row" | "r" => "rprincipal".to_string(),
        "cprincipal" | "colprincipal" | "columnprincipal" | "column" | "col" | "c" => {
            "cprincipal".to_string()
        }
        other => other.to_string(),
    }
}

fn ca_scale_pair(norm: &str, sk: f64) -> (f64, f64) {
    match norm {
        "principal" => (sk, sk),
        "rprincipal" => (sk, 1.0),
        "cprincipal" => (1.0, sk),
        "standard" => (1.0, 1.0),
        "symmetric" => (sk.sqrt(), sk.sqrt()),
        x => {
            if let Ok(q) = x.parse::<f64>() {
                (sk.powf(q), sk.powf(1.0 - q))
            } else {
                (sk.sqrt(), sk.sqrt())
            }
        }
    }
}

struct CaOptions {
    dim: usize,
    norm: String,
    norow: bool,
    nocol: bool,
    compact: bool,
    plot: bool,
    missing: bool,
    rowname: Option<String>,
    colname: Option<String>,
    rowsupp: Option<String>,
    colsupp: Option<String>,
}

fn parse_ca_options(options: &str) -> CaOptions {
    let mut opts = CaOptions {
        dim: 2,
        norm: "symmetric".to_string(),
        norow: false,
        nocol: false,
        compact: false,
        plot: false,
        missing: false,
        rowname: None,
        colname: None,
        rowsupp: None,
        colsupp: None,
    };
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dimensions", "dimension", "dim", "factors", "factor", "fac"]) {
            opts.dim = inner.trim().parse::<usize>().unwrap_or(2);
        } else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm", "no"]) {
            opts.norm = normalize_ca_norm(&inner);
        } else if let Some(inner) = parse_paren_option(&opt, &["rowname"]) {
            opts.rowname = Some(inner.trim().trim_matches('"').to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["colname"]) {
            opts.colname = Some(inner.trim().trim_matches('"').to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["rowsupp", "rowsupplementary"]) {
            let name = inner.trim().to_string();
            if !name.is_empty() {
                opts.rowsupp = Some(name);
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["colsupp", "colsupplementary"]) {
            let name = inner.trim().to_string();
            if !name.is_empty() {
                opts.colsupp = Some(name);
            }
        } else if low.starts_with("norow") {
            opts.norow = true;
        } else if low.starts_with("nocol") {
            opts.nocol = true;
        } else if low.starts_with("compact") {
            opts.compact = true;
        } else if low.starts_with("plot") {
            opts.plot = true;
        } else if low.starts_with("missing") {
            opts.missing = true;
        } else if low.starts_with("report") || low.starts_with("length") || low.starts_with("maxlength") || low.starts_with("ddim") {
            // accepted display/code options
        }
    }
    opts
}

fn cell_key(cell: &Cell, missing: bool) -> Option<String> {
    match cell {
        Cell::Missing | Cell::ExtendedMissing(_) => {
            if missing {
                Some(".".to_string())
            } else {
                None
            }
        }
        Cell::Number(v) => Some(format_cell_number(*v)),
        Cell::String(s) => Some(s.clone()),
    }
}

fn row_spec_key(ds: &Dataset, row: usize, vars: &[usize], crossed: bool, missing: bool) -> Option<String> {
    if crossed {
        let mut parts = Vec::with_capacity(vars.len());
        for &c in vars {
            parts.push(cell_key(&ds.rows[row][c], missing)?);
        }
        Some(parts.join(":"))
    } else {
        cell_key(&ds.rows[row][vars[0]], missing)
    }
}

fn table_from_dataset(
    interp: &Interpreter,
    spec: &str,
    qualifiers: &Qualifiers,
    weight: Option<&(WeightKind, String)>,
    missing: bool,
) -> Result<(Vec<String>, Vec<String>, Mat, String, String, Vec<String>, Vec<String>, Vec<bool>), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let toks: Vec<String> = split_spec_tokens(spec);
    if toks.len() < 2 {
        return Err(rc_err(198, "ca requires row and column specifications"));
    }
    let (row_vars, row_new, row_cross) = parse_spec(ds, &toks[0])?;
    let (col_vars, col_new, col_cross) = parse_spec(ds, &toks[1])?;
    let mask = interp.selected_mask(ds, qualifiers)?;
    let wcol = match weight {
        Some((_, wv)) => Some(ds.column_index(wv)?),
        None => None,
    };
    let mut rkeys: Vec<String> = Vec::new();
    let mut ckeys: Vec<String> = Vec::new();
    let mut counts: std::collections::BTreeMap<(String, String), f64> = std::collections::BTreeMap::new();
    let mut used = vec![false; ds.row_count()];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let Some(rk) = row_spec_key(ds, r, &row_vars, row_cross, missing) else {
            continue;
        };
        let Some(ck) = row_spec_key(ds, r, &col_vars, col_cross, missing) else {
            continue;
        };
        let w = if let Some(wc) = wcol {
            match ds.rows[r][wc].as_number() {
                Some(v) => v,
                None => continue,
            }
        } else {
            1.0
        };
        if w < 0.0 || !w.is_finite() {
            return Err(rc_err(402, "negative weights encountered"));
        }
        if w == 0.0 {
            continue;
        }
        used[r] = true;
        if !rkeys.contains(&rk) {
            rkeys.push(rk.clone());
        }
        if !ckeys.contains(&ck) {
            ckeys.push(ck.clone());
        }
        *counts.entry((rk, ck)).or_insert(0.0) += w;
    }
    rkeys.sort_by(|a, b| numeric_or_string_cmp(a, b));
    ckeys.sort_by(|a, b| numeric_or_string_cmp(a, b));
    let mut table = zeros(rkeys.len(), ckeys.len());
    for (i, rk) in rkeys.iter().enumerate() {
        for (j, ck) in ckeys.iter().enumerate() {
            table[i][j] = counts.get(&(rk.clone(), ck.clone())).copied().unwrap_or(0.0);
        }
    }
    let row_src_cols: Vec<String> = row_vars.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let col_src_cols: Vec<String> = col_vars.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let rowvar = row_new.unwrap_or_else(|| row_src_cols.join(" "));
    let colvar = col_new.unwrap_or_else(|| col_src_cols.join(" "));
    Ok((rkeys, ckeys, table, rowvar, colvar, row_src_cols, col_src_cols, used))
}

fn numeric_or_string_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    match (a.parse::<f64>(), b.parse::<f64>()) {
        (Ok(x), Ok(y)) => x.total_cmp(&y),
        _ => a.cmp(b),
    }
}

fn format_cell_number(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{}", v)
    }
}

fn split_spec_tokens(spec: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in spec.chars() {
        match ch {
            '(' => {
                depth += 1;
                if depth == 1 {
                    cur.clear();
                } else {
                    cur.push(ch);
                }
            }
            ')' => {
                depth -= 1;
                if depth == 0 {
                    out.push(cur.trim().to_string());
                    cur.clear();
                } else {
                    cur.push(ch);
                }
            }
            c if depth > 0 => cur.push(c),
            c if c.is_whitespace() => {
                if !cur.is_empty() {
                    out.push(cur.clone());
                    cur.clear();
                }
            }
            c => cur.push(c),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

fn parse_spec(ds: &Dataset, spec: &str) -> Result<(Vec<usize>, Option<String>, bool), String> {
    if let Some((lhs, rhs)) = spec.split_once(':') {
        let newname = lhs.trim().to_string();
        let cols = expand_varlist_columns(ds, rhs.trim())?;
        if cols.is_empty() {
            return Err(rc_err(111, format!("variables '{rhs}' not found")));
        }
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
    let sing: Vec<f64> = sing_all.iter().copied().take(maxdim).collect();
    let dim = if maxdim == 0 { 0 } else { dim_req.max(1).min(maxdim) };
    let inertia: f64 = sing.iter().map(|x| x * x).sum();
    let x2 = inertia * total;
    let df = (r - 1) * (c - 1);
    let p = chi2_sf(x2, df as f64);

    let mut std_r = zeros(r, maxdim);
    let mut std_c = zeros(c, maxdim);
    for k in 0..maxdim {
        for i in 0..r {
            std_r[i][k] = u_all[i][k] / rmass[i].sqrt();
        }
        for j in 0..c {
            std_c[j][k] = v_all[j][k] / cmass[j].sqrt();
        }
    }

    let mut row_coord = zeros(r, dim);
    let mut col_coord = zeros(c, dim);
    for k in 0..dim {
        let (sr, sc) = ca_scale_pair(norm, sing[k]);
        for i in 0..r {
            row_coord[i][k] = std_r[i][k] * sr;
        }
        for j in 0..c {
            col_coord[j][k] = std_c[j][k] * sc;
        }
    }

    let mut row_contrib = zeros(r, dim);
    let mut col_contrib = zeros(c, dim);
    let mut row_sqcorr = zeros(r, dim);
    let mut col_sqcorr = zeros(c, dim);
    for i in 0..r {
        let mut tot2 = 0.0;
        for k in 0..maxdim {
            let pr = std_r[i][k] * sing[k];
            tot2 += pr * pr;
        }
        for k in 0..dim {
            let pr = std_r[i][k] * sing[k];
            row_sqcorr[i][k] = if tot2 > 0.0 { pr * pr / tot2 } else { 0.0 };
            row_contrib[i][k] = if sing[k] > 0.0 { rmass[i] * std_r[i][k] * std_r[i][k] } else { 0.0 };
        }
    }
    for j in 0..c {
        let mut tot2 = 0.0;
        for k in 0..maxdim {
            let pr = std_c[j][k] * sing[k];
            tot2 += pr * pr;
        }
        for k in 0..dim {
            let pr = std_c[j][k] * sing[k];
            col_sqcorr[j][k] = if tot2 > 0.0 { pr * pr / tot2 } else { 0.0 };
            col_contrib[j][k] = if sing[k] > 0.0 { cmass[j] * std_c[j][k] * std_c[j][k] } else { 0.0 };
        }
    }

    let total_in = if inertia > 0.0 { inertia } else { 1.0 };
    let row_inertia: Vec<f64> = (0..r)
        .map(|i| {
            let mut v = 0.0;
            for j in 0..c {
                let p_ij = table[i][j] / total;
                let e_ij = rmass[i] * cmass[j];
                v += (p_ij - e_ij) * (p_ij - e_ij) / e_ij.max(1e-30);
            }
            v / total_in
        })
        .collect();
    let col_inertia: Vec<f64> = (0..c)
        .map(|j| {
            let mut v = 0.0;
            for i in 0..r {
                let p_ij = table[i][j] / total;
                let e_ij = rmass[i] * cmass[j];
                v += (p_ij - e_ij) * (p_ij - e_ij) / e_ij.max(1e-30);
            }
            v / total_in
        })
        .collect();

    Ok(CaFit {
        row_names,
        col_names,
        rowvar: String::new(),
        colvar: String::new(),
        row_src_cols: Vec::new(),
        col_src_cols: Vec::new(),
        n: total.round() as usize,
        total,
        table: table.to_vec(),
        dim,
        norm: norm.to_string(),
        row_mass: rmass,
        col_mass: cmass,
        sing,
        std_r,
        std_c,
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
        supp_row_names: Vec::new(),
        supp_col_names: Vec::new(),
        supp_row_mass: Vec::new(),
        supp_col_mass: Vec::new(),
        supp_row_coord: Vec::new(),
        supp_col_coord: Vec::new(),
        supp_row_pr: Vec::new(),
        supp_col_pr: Vec::new(),
        supp_row_sqcorr: Vec::new(),
        supp_col_sqcorr: Vec::new(),
        rowname_opt: None,
        colname_opt: None,
        from_matrix: false,
        sample_mask: Vec::new(),
    })
}

fn project_supp_rows(interp: &Interpreter, fit: &mut CaFit, matname: &str) -> Result<(), String> {
    let raw = parse_matrix_arg(interp, matname)?;
    let nc = fit.col_names.len();
    let rs_cols = raw.first().map_or(0, Vec::len);
    if rs_cols != nc {
        return Err(rc_err(503, format!("rowsupp({matname}) must have {nc} columns, got {rs_cols}")));
    }
    let sm = interp.matrices.get(matname);
    let rnames: Vec<String> = sm
        .filter(|m| !m.row_names.is_empty())
        .map(|m| m.row_names.clone())
        .unwrap_or_else(|| (1..=raw.len()).map(|i| format!("sr{i}")).collect());
    let maxdim = fit.sing.len();
    let mut pr_all = zeros(raw.len(), maxdim);
    let mut norm_c = zeros(raw.len(), fit.dim);
    let mut sqcorr = zeros(raw.len(), fit.dim);
    let mut masses = Vec::with_capacity(raw.len());
    for (i, row) in raw.iter().enumerate() {
        let rsum: f64 = row.iter().sum();
        if rsum <= 0.0 || row.iter().any(|&v| v < 0.0 || !v.is_finite()) {
            return Err(rc_err(198, "supplementary row must be nonnegative with positive sum"));
        }
        masses.push(rsum / fit.total);
        // Full chi-squared distance squared from supplementary row profile to active column centroid.
        let d2_full: f64 = (0..nc)
            .map(|j| {
                let p = row[j] / rsum;
                let diff = p - fit.col_mass[j];
                diff * diff / fit.col_mass[j].max(1e-30)
            })
            .sum();
        for k in 0..maxdim {
            let mut pr = 0.0;
            for j in 0..nc {
                pr += (row[j] / rsum) * fit.std_c[j][k];
            }
            pr_all[i][k] = pr;
        }
        for k in 0..fit.dim {
            let (sr, _) = ca_scale_pair(&fit.norm, fit.sing[k]);
            let std_val = if fit.sing[k] > 0.0 { pr_all[i][k] / fit.sing[k] } else { 0.0 };
            norm_c[i][k] = std_val * sr;
            sqcorr[i][k] = if d2_full > 0.0 { pr_all[i][k] * pr_all[i][k] / d2_full } else { 0.0 };
        }
    }
    fit.supp_row_names = rnames;
    fit.supp_row_mass = masses;
    fit.supp_row_pr = pr_all.into_iter().map(|r| r.into_iter().take(fit.dim).collect()).collect();
    fit.supp_row_coord = norm_c;
    fit.supp_row_sqcorr = sqcorr;
    Ok(())
}

fn project_supp_cols(interp: &Interpreter, fit: &mut CaFit, matname: &str) -> Result<(), String> {
    let raw = parse_matrix_arg(interp, matname)?;
    let nr = fit.row_names.len();
    if raw.len() != nr {
        return Err(rc_err(503, format!("colsupp({matname}) must have {nr} rows, got {}", raw.len())));
    }
    let cs_n = raw.first().map_or(0, Vec::len);
    let sm = interp.matrices.get(matname);
    let cnames: Vec<String> = sm
        .filter(|m| !m.col_names.is_empty())
        .map(|m| m.col_names.clone())
        .unwrap_or_else(|| (1..=cs_n).map(|j| format!("sc{j}")).collect());
    let maxdim = fit.sing.len();
    let mut pr_all = zeros(cs_n, maxdim);
    let mut norm_c = zeros(cs_n, fit.dim);
    let mut sqcorr = zeros(cs_n, fit.dim);
    let mut masses = Vec::with_capacity(cs_n);
    for j in 0..cs_n {
        let csum: f64 = (0..nr).map(|i| raw[i][j]).sum();
        if csum <= 0.0 || (0..nr).any(|i| raw[i][j] < 0.0 || !raw[i][j].is_finite()) {
            return Err(rc_err(198, "supplementary column must be nonnegative with positive sum"));
        }
        masses.push(csum / fit.total);
        // Full chi-squared distance squared from supplementary column profile to active row centroid.
        let d2_full: f64 = (0..nr)
            .map(|i| {
                let p = raw[i][j] / csum;
                let diff = p - fit.row_mass[i];
                diff * diff / fit.row_mass[i].max(1e-30)
            })
            .sum();
        for k in 0..maxdim {
            let mut pr = 0.0;
            for i in 0..nr {
                pr += (raw[i][j] / csum) * fit.std_r[i][k];
            }
            pr_all[j][k] = pr;
        }
        for k in 0..fit.dim {
            let (_, sc) = ca_scale_pair(&fit.norm, fit.sing[k]);
            let std_val = if fit.sing[k] > 0.0 { pr_all[j][k] / fit.sing[k] } else { 0.0 };
            norm_c[j][k] = std_val * sc;
            sqcorr[j][k] = if d2_full > 0.0 { pr_all[j][k] * pr_all[j][k] / d2_full } else { 0.0 };
        }
    }
    fit.supp_col_names = cnames;
    fit.supp_col_mass = masses;
    fit.supp_col_pr = pr_all.into_iter().map(|r| r.into_iter().take(fit.dim).collect()).collect();
    fit.supp_col_coord = norm_c;
    fit.supp_col_sqcorr = sqcorr;
    Ok(())
}

pub(super) fn print_ca_fit(fit: &CaFit, quiet: bool, norow: bool, nocol: bool) {
    if quiet {
        return;
    }
    let expl_pct = if fit.inertia > 0.0 {
        fit.sing.iter().take(fit.dim).map(|s| s * s).sum::<f64>() / fit.inertia * 100.0
    } else {
        0.0
    };
    println!("Correspondence analysis                                Number of obs           = {:>12}", fit.n);
    println!("                                                             Pearson chi2({:2})        = {:>12.2}", fit.df, fit.x2);
    println!("                                                             Prob > chi2             = {:>12.4}", fit.p);
    println!("                                                             Total inertia           = {:>12.4}", fit.inertia);
    println!("        {:2} active rows                                     Number of dim.          = {:>12}", fit.row_names.len(), fit.dim);
    println!("        {:2} active columns                                  Expl. inertia (%)       = {:>12.2}", fit.col_names.len(), expl_pct);
    println!("                              Singular     Principal                                           Cumul.");
    println!("             Dimension           value       inertia              chi2        Percent         percent");
    println!();
    let mut cum = 0.0;
    for (k, &s) in fit.sing.iter().enumerate() {
        let iner = s * s;
        let pct = if fit.inertia > 0.0 { iner / fit.inertia * 100.0 } else { 0.0 };
        cum += pct;
        println!(
            "                 Dim {}       {:>10.7}    {:>10.7}         {:>8.2}        {:>8.2}        {:>8.2}",
            k + 1,
            s,
            iner,
            iner * fit.total,
            pct,
            cum
        );
    }
    println!();
    println!("                 Total                      {:>10.7}         {:>8.2}        100", fit.inertia, fit.x2);
    let norm_name = match fit.norm.as_str() {
        "principal" => "principal",
        "standard" => "standard",
        "rprincipal" => "row principal",
        "cprincipal" => "column principal",
        _ => "symmetric",
    };
    println!("      Statistics for row and column categories in {} normalization", norm_name);
    let row_title = fit.rowname_opt.as_deref().unwrap_or(if fit.rowvar.is_empty() { "rows" } else { &fit.rowvar });
    let col_title = fit.colname_opt.as_deref().unwrap_or(if fit.colvar.is_empty() { "columns" } else { &fit.colvar });
    if !norow {
        println!();
        println!("                                        Overall");
        println!("  {:>18}         Mass     Quality   %inert", row_title);
        for i in 0..fit.row_names.len() {
            let quality: f64 = (0..fit.dim).map(|k| fit.row_sqcorr[i][k]).sum();
            println!(
                "  {:>18}    {:>6.3}    {:>6.3}    {:>6.3}",
                fit.row_names[i], fit.row_mass[i], quality, fit.row_inertia[i]
            );
        }
        for k in 0..fit.dim {
            println!();
            println!("                                    Dimension_{}", k + 1);
            println!("  {:>18}       Coord   Sqcorr Contrib", row_title);
            for i in 0..fit.row_names.len() {
                println!(
                    "  {:>18}    {:>7.3}    {:>6.3}    {:>6.3}",
                    fit.row_names[i], fit.row_coord[i][k], fit.row_sqcorr[i][k], fit.row_contrib[i][k]
                );
            }
            if !fit.supp_row_names.is_empty() {
                println!("  Supplementary rows:");
                for i in 0..fit.supp_row_names.len() {
                    println!(
                        "  {:>18}    {:>7.3}    {:>6.3}         .",
                        fit.supp_row_names[i], fit.supp_row_coord[i][k], fit.supp_row_sqcorr[i][k]
                    );
                }
            }
        }
    }
    if !nocol {
        for k in 0..fit.dim {
            println!();
            println!("                                    Dimension_{}", k + 1);
            println!("  {:>18}       Coord   Sqcorr Contrib", col_title);
            for j in 0..fit.col_names.len() {
                println!(
                    "  {:>18}    {:>7.3}    {:>6.3}    {:>6.3}",
                    fit.col_names[j], fit.col_coord[j][k], fit.col_sqcorr[j][k], fit.col_contrib[j][k]
                );
            }
            if !fit.supp_col_names.is_empty() {
                println!("  Supplementary columns:");
                for j in 0..fit.supp_col_names.len() {
                    println!(
                        "  {:>18}    {:>7.3}    {:>6.3}         .",
                        fit.supp_col_names[j], fit.supp_col_coord[j][k], fit.supp_col_sqcorr[j][k]
                    );
                }
            }
        }
    }
}

fn ca_store_e(interp: &mut Interpreter, fit: &CaFit, cmdline: &str) {
    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String("ca".into()));
    e.insert("cmdline".into(), Cell::String(cmdline.into()));
    e.insert("N".into(), Cell::Number(fit.total));
    e.insert("f".into(), Cell::Number(fit.dim as f64));
    e.insert("inertia".into(), Cell::Number(fit.inertia));
    let pin: f64 = fit.sing.iter().take(fit.dim).map(|s| s * s).sum();
    e.insert("pinertia".into(), Cell::Number(pin));
    e.insert("X2".into(), Cell::Number(fit.x2));
    e.insert("X2_df".into(), Cell::Number(fit.df as f64));
    e.insert("X2_p".into(), Cell::Number(fit.p));
    e.insert("norm".into(), Cell::String(fit.norm.clone()));
    e.insert("properties".into(), Cell::String("nob noV eigen".into()));
    e.insert("predict".into(), Cell::String("capredict".into()));
    e.insert("estat_cmd".into(), Cell::String("ca_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    let k = fit.sing.len();
    let dnames = dim_names(fit.dim);
    let rnames = &fit.row_names;
    let cnames = &fit.col_names;
    interp.e_matrices.insert("Sv".into(), with_names_ca(to_stata_matrix(1, k, std::slice::from_ref(&fit.sing)), &["".into()], &dim_names(k)));
    let evv: Vec<f64> = fit.sing.iter().map(|s| s * s).collect();
    interp.e_matrices.insert("ev".into(), with_names_ca(to_stata_matrix(1, k, std::slice::from_ref(&evv)), &["".into()], &dim_names(k)));
    interp.e_matrices.insert("P".into(), with_names_ca(to_stata_matrix(rnames.len(), cnames.len(), &fit.table), rnames, cnames));
    let tr = with_names_ca(to_stata_matrix(rnames.len(), fit.dim, &fit.row_coord), rnames, &dnames);
    let tc = with_names_ca(to_stata_matrix(cnames.len(), fit.dim, &fit.col_coord), cnames, &dnames);
    interp.e_matrices.insert("TR".into(), tr.clone());
    interp.e_matrices.insert("TC".into(), tc.clone());
    interp.e_matrices.insert("rowcoord".into(), tr);
    interp.e_matrices.insert("colcoord".into(), tc);
    // Standard coordinates e(R), e(C)
    let r_std: Mat = fit.std_r.iter().map(|row| row.iter().copied().take(fit.dim).collect()).collect();
    let c_std: Mat = fit.std_c.iter().map(|row| row.iter().copied().take(fit.dim).collect()).collect();
    interp.e_matrices.insert("R".into(), with_names_ca(to_stata_matrix(rnames.len(), fit.dim, &r_std), rnames, &dnames));
    interp.e_matrices.insert("C".into(), with_names_ca(to_stata_matrix(cnames.len(), fit.dim, &c_std), cnames, &dnames));
    interp.e_matrices.insert("rowcontrib".into(), with_names_ca(to_stata_matrix(rnames.len(), fit.dim, &fit.row_contrib), rnames, &dnames));
    interp.e_matrices.insert("colcontrib".into(), with_names_ca(to_stata_matrix(cnames.len(), fit.dim, &fit.col_contrib), cnames, &dnames));
    interp.e_matrices.insert("rowsqcorr".into(), with_names_ca(to_stata_matrix(rnames.len(), fit.dim, &fit.row_sqcorr), rnames, &dnames));
    interp.e_matrices.insert("colsqcorr".into(), with_names_ca(to_stata_matrix(cnames.len(), fit.dim, &fit.col_sqcorr), cnames, &dnames));
    let rm: Mat = fit.row_mass.iter().map(|&v| vec![v]).collect();
    let cm: Mat = fit.col_mass.iter().map(|&v| vec![v]).collect();
    interp.e_matrices.insert("r".into(), with_names_ca(to_stata_matrix(rnames.len(), 1, &rm), rnames, &["mass".into()]));
    interp.e_matrices.insert("c".into(), with_names_ca(to_stata_matrix(cnames.len(), 1, &cm), cnames, &["mass".into()]));
    if !fit.supp_row_names.is_empty() {
        interp.e_matrices.insert("TR_supp".into(), with_names_ca(to_stata_matrix(fit.supp_row_names.len(), fit.dim, &fit.supp_row_coord), &fit.supp_row_names, &dnames));
        interp.e_matrices.insert("PR_supp".into(), with_names_ca(to_stata_matrix(fit.supp_row_names.len(), fit.dim, &fit.supp_row_pr), &fit.supp_row_names, &dnames));
    }
    if !fit.supp_col_names.is_empty() {
        interp.e_matrices.insert("TC_supp".into(), with_names_ca(to_stata_matrix(fit.supp_col_names.len(), fit.dim, &fit.supp_col_coord), &fit.supp_col_names, &dnames));
        interp.e_matrices.insert("PC_supp".into(), with_names_ca(to_stata_matrix(fit.supp_col_names.len(), fit.dim, &fit.supp_col_pr), &fit.supp_col_names, &dnames));
    }
    if !fit.sample_mask.is_empty() {
        interp.e_sample = Some(fit.sample_mask.clone());
    }
}

fn with_names_ca(mut m: StataMatrix, rn: &[String], cn: &[String]) -> StataMatrix {
    if !rn.is_empty() {
        m.row_names = rn.to_vec();
    }
    if !cn.is_empty() {
        m.col_names = cn.to_vec();
    }
    m
}

fn dim_names(d: usize) -> Vec<String> {
    (0..d).map(|k| format!("Dim{}", k + 1)).collect()
}

pub(super) fn exec_ca_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (spec, qualifiers) = split_qualifiers(&main_nw)?;
    let opts = parse_ca_options(options);
    if spec.trim().is_empty() {
        let fit = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
        print_ca_fit(&fit, quiet, opts.norow, opts.nocol);
        return Ok(());
    }
    let _ = opts.compact;
    let (rkeys, ckeys, table, rowvar, colvar, row_src_cols, col_src_cols, used) =
        table_from_dataset(interp, &spec, &qualifiers, weight.as_ref(), opts.missing)?;
    let mut fit = compute_ca_from_table(&table, opts.dim, &opts.norm, rkeys, ckeys)?;
    fit.rowvar = rowvar;
    fit.colvar = colvar;
    fit.row_src_cols = row_src_cols;
    fit.col_src_cols = col_src_cols;
    fit.rowname_opt = opts.rowname;
    fit.colname_opt = opts.colname;
    fit.from_matrix = false;
    fit.sample_mask = used;
    if let Some(ref rs) = opts.rowsupp {
        project_supp_rows(interp, &mut fit, rs)?;
    }
    if let Some(ref cs) = opts.colsupp {
        project_supp_cols(interp, &mut fit, cs)?;
    }
    ca_store_e(interp, &fit, &format!("ca {rest}"));
    interp.mv_state.last_ca = Some(fit.clone());
    print_ca_fit(&fit, quiet, opts.norow, opts.nocol);
    if opts.plot {
        super::mv_cmds::exec_mv_plot(interp, "cabiplot", "", true)?;
    }
    Ok(())
}

pub(super) fn exec_camat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let matname = main.split_whitespace().next().unwrap_or("").to_string();
    if matname.is_empty() {
        return Err(rc_err(198, "camat requires a matrix name"));
    }
    let raw = parse_matrix_arg(interp, &matname)?;
    let sm = interp.matrices.get(&matname).cloned();
    let rnames = sm
        .as_ref()
        .map(|m| m.row_names.clone())
        .filter(|v| !v.is_empty())
        .unwrap_or_else(|| (1..=raw.len()).map(|i| format!("r{i}")).collect());
    let cnames = sm
        .as_ref()
        .map(|m| m.col_names.clone())
        .filter(|v| !v.is_empty())
        .unwrap_or_else(|| (1..=raw.first().map_or(0, Vec::len)).map(|i| format!("c{i}")).collect());
    let opts = parse_ca_options(options);
    let _ = (opts.compact, opts.plot);
    let mut fit = compute_ca_from_table(&raw, opts.dim, &opts.norm, rnames, cnames)?;
    fit.rowname_opt = opts.rowname;
    fit.colname_opt = opts.colname;
    fit.from_matrix = true;
    if let Some(ref rs) = opts.rowsupp {
        project_supp_rows(interp, &mut fit, rs)?;
    }
    if let Some(ref cs) = opts.colsupp {
        project_supp_cols(interp, &mut fit, cs)?;
    }
    ca_store_e(interp, &fit, &format!("camat {rest}"));
    interp.mv_state.last_ca = Some(fit.clone());
    print_ca_fit(&fit, quiet, opts.norow, opts.nocol);
    if opts.plot {
        super::mv_cmds::exec_mv_plot(interp, "cabiplot", "", true)?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Multiple and joint correspondence analysis (MCA / JCA)
// ---------------------------------------------------------------------------

/// Compute symmetric Burt CA: eigendecomposition of S = D(c)^{-1/2}(P - c c')D(c)^{-1/2}.
/// Returns (phi, std_coord A = D(c)^{-1/2} V, c, total_b, col_inertia_unadj).
fn burt_eigen(bmat: &Mat) -> Result<(Vec<f64>, Mat, Vec<f64>, f64, Vec<f64>), String> {
    let n_cats = bmat.len();
    let mut col_sums = vec![0.0; n_cats];
    let mut total_b = 0.0;
    for i in 0..n_cats {
        for j in 0..n_cats {
            let v = bmat[i][j];
            if !v.is_finite() {
                return Err(rc_err(498, "non-finite entry in Burt matrix"));
            }
            col_sums[j] += v;
            total_b += v;
        }
    }
    if total_b <= 0.0 {
        return Err(rc_err(198, "Burt matrix has zero total"));
    }
    let c: Vec<f64> = col_sums.iter().map(|&s| s / total_b).collect();
    if c.iter().any(|&v| v <= 0.0) {
        return Err(rc_err(198, "Burt matrix has zero margin"));
    }
    let mut s = zeros(n_cats, n_cats);
    for i in 0..n_cats {
        for j in 0..n_cats {
            let p_ij = bmat[i][j] / total_b;
            s[i][j] = (p_ij - c[i] * c[j]) / (c[i] * c[j]).sqrt();
        }
    }
    let col_in: Vec<f64> = (0..n_cats)
        .map(|j| (0..n_cats).map(|i| s[i][j] * s[i][j]).sum())
        .collect();
    let (evals, mut evecs) = eigen_symmetric(&s);
    // Keep non-trivial positive eigenvalues (drop the zero mass mode).
    let mut phi = Vec::new();
    let mut cols: Vec<Vec<f64>> = Vec::new();
    for k in 0..n_cats {
        let ev = evals[k];
        if ev <= 1e-12 {
            continue;
        }
        let mut col: Vec<f64> = (0..n_cats).map(|i| evecs[i][k]).collect();
        // Canonical sign: first nonzero entry positive
        for &val in &col {
            if val.abs() > 1e-12 {
                if val < 0.0 {
                    for x in &mut col {
                        *x = -*x;
                    }
                }
                break;
            }
        }
        phi.push(ev);
        cols.push(col);
    }
    let _ = &mut evecs;
    let m = phi.len();
    let mut std_a = zeros(n_cats, m);
    for k in 0..m {
        for i in 0..n_cats {
            std_a[i][k] = cols[k][i] / c[i].sqrt();
        }
    }
    Ok((phi, std_a, c, total_b, col_in))
}

pub(super) fn exec_mca_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (spec, qualifiers) = split_qualifiers(&main_nw)?;
    let mut dim = 2usize;
    let mut norm = "standard".to_string();
    let mut method = "burt".to_string();
    let mut missing = false;
    let mut noadjust = false;
    let mut max_iter = 250usize;
    let mut tol = 1e-5_f64;
    let mut show_log = false;
    let mut supp_spec_opt: Option<String> = None;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dimensions", "dimension", "dim", "factors", "fac"]) {
            dim = inner.trim().parse().unwrap_or(2);
        } else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
            let nl = inner.trim().to_ascii_lowercase();
            norm = if nl.starts_with("prin") || nl == "p" {
                "principal".to_string()
            } else {
                "standard".to_string()
            };
        } else if let Some(inner) = parse_paren_option(&opt, &["method", "meth"]) {
            let ml = inner.trim().to_ascii_lowercase();
            method = if ml.starts_with("ind") {
                "indicator".to_string()
            } else if ml.starts_with("j") {
                "joint".to_string()
            } else {
                "burt".to_string()
            };
        } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
            max_iter = inner.trim().parse().unwrap_or(250);
        } else if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
            tol = inner.trim().parse().unwrap_or(1e-5);
        } else if let Some(inner) = parse_paren_option(&opt, &["supplementary", "supplem", "supp"]) {
            supp_spec_opt = Some(inner.trim().to_string());
        } else if low.starts_with("noadjust") {
            noadjust = true;
        } else if low.starts_with("missing") {
            missing = true;
        } else if low == "log" {
            show_log = true;
        } else if low.starts_with("compact")
            || low.starts_with("plot")
            || low.starts_with("supp")
            || low.starts_with("points")
            || low.starts_with("ddim")
            || low.starts_with("report")
            || low.starts_with("length")
            || low.starts_with("maxlength")
            || low == "nolog"
        {
            // accepted display/code options
        }
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let wcol = match weight {
        Some((_, wv)) => Some(ds.column_index(&wv)?),
        None => None,
    };
    let toks = split_spec_tokens(&spec);
    let mut var_specs: Vec<McaVarSpec> = Vec::new();
    for t in &toks {
        if let Some((lhs, rhs)) = t.split_once(':') {
            let cols = expand_varlist_columns(ds, rhs.trim())?;
            if cols.is_empty() {
                return Err(rc_err(111, format!("variables '{rhs}' not found")));
            }
            var_specs.push(McaVarSpec {
                name: lhs.trim().to_string(),
                cols,
                crossed: true,
            });
        } else {
            for c in expand_varlist_columns(ds, t.trim())? {
                var_specs.push(McaVarSpec {
                    name: ds.variables[c].name.clone(),
                    cols: vec![c],
                    crossed: false,
                });
            }
        }
    }
    if var_specs.is_empty() {
        return Err(rc_err(198, "mca requires categorical variables"));
    }
    let q = var_specs.len();
    // Collect active observations (listwise across active vars unless missing)
    let mut active_obs: Vec<(usize, f64, Vec<String>)> = Vec::new();
    let mut used = vec![false; ds.row_count()];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let w = if let Some(wc) = wcol {
            match ds.rows[r][wc].as_number() {
                Some(v) => v,
                None => continue,
            }
        } else {
            1.0
        };
        if w < 0.0 || !w.is_finite() {
            return Err(rc_err(402, "negative weights encountered"));
        }
        if w == 0.0 {
            continue;
        }
        let mut keys = Vec::with_capacity(q);
        let mut ok = true;
        for vs in &var_specs {
            if let Some(k) = row_spec_key(ds, r, &vs.cols, vs.crossed, missing) {
                keys.push(k);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            used[r] = true;
            active_obs.push((r, w, keys));
        }
    }
    let n_obs = active_obs.len();
    if n_obs == 0 {
        return Err(rc_err(2001, "no observations"));
    }
    let total_w: f64 = active_obs.iter().map(|(_, w, _)| *w).sum();

    // Build category dictionary per variable
    let mut cat_names: Vec<String> = Vec::new();
    let mut cat_keys: Vec<String> = Vec::new();
    let mut cat_var: Vec<usize> = Vec::new();
    let mut var_cats: Vec<Vec<usize>> = Vec::new();
    let mut var_names: Vec<String> = Vec::new();
    let mut cat_lookup: Vec<HashMap<String, usize>> = Vec::new();
    for (vi, vs) in var_specs.iter().enumerate() {
        let mut cats: Vec<String> = Vec::new();
        for (_, _, keys) in &active_obs {
            if !cats.contains(&keys[vi]) {
                cats.push(keys[vi].clone());
            }
        }
        cats.sort_by(|a, b| numeric_or_string_cmp(a, b));
        let mut idxs = Vec::with_capacity(cats.len());
        let mut lmap = HashMap::new();
        for cat in &cats {
            let idx = cat_names.len();
            cat_names.push(format!("{}:{}", vs.name, cat));
            cat_keys.push(cat.clone());
            cat_var.push(vi);
            idxs.push(idx);
            lmap.insert(cat.clone(), idx);
        }
        var_cats.push(idxs);
        cat_lookup.push(lmap);
        var_names.push(vs.name.clone());
    }
    let n_cats = cat_names.len();

    // Build weighted Burt matrix B = Z' D(w) Z (each obs contributes w once, NOT w^2!)
    let mut burt = zeros(n_cats, n_cats);
    let mut col_w = vec![0.0; n_cats];
    for (_, w, keys) in &active_obs {
        let idxs: Vec<usize> = (0..q).map(|vi| cat_lookup[vi][&keys[vi]]).collect();
        for &a in &idxs {
            col_w[a] += *w;
            for &b in &idxs {
                burt[a][b] += *w;
            }
        }
    }
    let mass: Vec<f64> = col_w.iter().map(|&cw| cw / (total_w * q as f64)).collect();

    let (phi_raw, std_raw, _c_raw, _total_b, col_in_raw) = burt_eigen(&burt)?;
    let n_modes_all = phi_raw.len();
    let max_dim = n_cats.saturating_sub(q).min(n_modes_all);
    let dim_use = if max_dim == 0 { 0 } else { dim.max(1).min(max_dim) };

    let adjust = method == "burt" && !noadjust && q > 1;
    let mut phi = phi_raw.clone();
    let mut std_coord = std_raw.clone();
    let mut ev: Vec<f64> = Vec::new();
    let total_inertia: f64;
    let col_inertia: Vec<f64>;
    let mut subinertia: Option<Mat> = None;
    let mut jca_tot2: Option<Vec<f64>> = None;

    if method == "joint" && q > 1 && dim_use > 0 {
        // Greenacre (1988, 2006) ALS modification of diagonal blocks of Burt matrix.
        let mut b_cur = burt.clone();
        let mut b_prev;
        let mut converged = false;
        for it in 1..=max_iter {
            b_prev = b_cur.clone();
            let (p_it, a_it, c_it, tb_it, _) = burt_eigen(&b_cur)?;
            let f_use = dim_use.min(p_it.len());
            // Replace diagonal blocks with f-dimensional Burt approximation
            for h in 0..n_cats {
                for k in 0..n_cats {
                    if cat_var[h] == cat_var[k] {
                        let mut sum_t = 0.0;
                        for t in 0..f_use {
                            sum_t += p_it[t] * a_it[h][t] * a_it[k][t];
                        }
                        b_cur[h][k] = tb_it * c_it[h] * c_it[k] * (1.0 + sum_t);
                    }
                }
            }
            let mut max_diff = 0.0_f64;
            for h in 0..n_cats {
                for k in 0..n_cats {
                    let d = (b_cur[h][k] - b_prev[h][k]).abs();
                    if d > max_diff {
                        max_diff = d;
                    }
                }
            }
            if show_log && !quiet {
                println!("Iteration {it}: max diff = {max_diff:.8}");
            }
            if max_diff < tol {
                converged = true;
                break;
            }
        }
        let _ = converged;
        // Recompute eigendecomposition on the final converged modified Burt matrix b_cur
        // so cur_phi, cur_std, cur_c, and tb_cur are strictly consistent with b_cur.
        let (cur_phi, cur_std, cur_c, tb_cur, col_in_fin) = burt_eigen(&b_cur)?;
        jca_tot2 = Some(
            (0..n_cats)
                .map(|h| if cur_c[h] > 0.0 { col_in_fin[h] / cur_c[h] } else { 0.0 })
                .collect(),
        );
        // Compute unscaled subinertia matrix (q x q) from converged modified Burt matrix b_cur,
        // including diagonal blocks (v1 == v2) per Greenacre (2006) & Stata 19 `[MV] mca`.
        // Total inertia of the modified Burt matrix equals sum_{v1, v2} sub_m[v1][v2] = sum_t phi_t^2.
        let mut sub_m = zeros(q, q);
        let mut total_in = 0.0;
        for v1 in 0..q {
            for v2 in 0..q {
                let mut blk = 0.0;
                for &h in &var_cats[v1] {
                    for &k in &var_cats[v2] {
                        let p_hk = b_cur[h][k] / tb_cur;
                        let e_hk = cur_c[h] * cur_c[k];
                        blk += (p_hk - e_hk) * (p_hk - e_hk) / e_hk.max(1e-30);
                    }
                }
                sub_m[v1][v2] = blk;
                total_in += blk;
            }
        }
        total_inertia = total_in;
        subinertia = Some(sub_m);
        // Principal inertias for JCA are phi_t^2 (for the f fitted axes)
        phi = cur_phi;
        std_coord = cur_std;
        ev = phi.iter().take(dim_use).map(|&pt| pt * pt).collect();
        // Column inertias from converged modified Burt matrix b_cur
        col_inertia = (0..n_cats)
            .map(|h| {
                let mut s = 0.0;
                for k in 0..n_cats {
                    let p_hk = b_cur[h][k] / tb_cur;
                    let e_hk = cur_c[h] * cur_c[k];
                    s += (p_hk - e_hk) * (p_hk - e_hk) / e_hk.max(1e-30);
                }
                if total_inertia > 0.0 {
                    s / total_inertia
                } else {
                    0.0
                }
            })
            .collect();
    } else if method == "indicator" {
        for &pt in &phi {
            ev.push(pt);
        }
        total_inertia = ev.iter().sum();
        // Unadjusted indicator column inertia: sum_h (p_hh - m_h^2)/m_h etc.
        let tot_in = if total_inertia > 0.0 { total_inertia } else { 1.0 };
        col_inertia = (0..n_cats)
            .map(|h| ((1.0 / q as f64) - mass[h]) / tot_in)
            .collect();
    } else if adjust {
        let qf = q as f64;
        let th = 1.0 / qf;
        let sum_phi2: f64 = phi.iter().map(|&pt| pt * pt).sum();
        total_inertia = ((qf / (qf - 1.0)) * (sum_phi2 - (n_cats as f64 - qf) / (qf * qf))).max(0.0);
        for &pt in &phi {
            if pt > th {
                let lam = (qf / (qf - 1.0)).powi(2) * (pt - th).powi(2);
                ev.push(lam);
            }
        }
        let raw_tot: f64 = col_in_raw.iter().sum::<f64>().max(1e-30);
        col_inertia = col_in_raw.iter().map(|&v| v / raw_tot).collect();
    } else {
        // Burt unadjusted
        for &pt in &phi {
            ev.push(pt * pt);
        }
        total_inertia = ev.iter().sum();
        let raw_tot: f64 = col_in_raw.iter().sum::<f64>().max(1e-30);
        col_inertia = col_in_raw.iter().map(|&v| v / raw_tot).collect();
    }

    let sing: Vec<f64> = ev.iter().map(|&l| l.max(0.0).sqrt()).collect();
    let n_ev = ev.len();
    let dim_use = dim_use.min(n_ev);

    let mut coord = zeros(n_cats, dim_use);
    let mut sqcorr = zeros(n_cats, dim_use);
    let mut contrib = zeros(n_cats, dim_use);
    let is_prin = norm.starts_with("prin");
    for i in 0..n_cats {
        let tot2 = if let Some(ref jt2) = jca_tot2 {
            jt2[i]
        } else {
            let mut s = 0.0;
            for d in 0..n_ev {
                let a = std_coord.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0);
                let f_val = a * sing[d];
                s += f_val * f_val;
            }
            s
        };
        for d in 0..dim_use {
            let a = std_coord.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0);
            let f_val = a * sing[d];
            coord[i][d] = if is_prin { f_val } else { a };
            sqcorr[i][d] = if tot2 > 0.0 { f_val * f_val / tot2 } else { 0.0 };
            contrib[i][d] = mass[i] * a * a;
        }
    }

    // Project supplementary (passive) variables via CA transition formulas on active_obs
    // without altering active inertia, eigenvalues, or coordinates.
    let mut supp_var_specs: Vec<McaVarSpec> = Vec::new();
    if let Some(ref sspec) = supp_spec_opt {
        for t in split_spec_tokens(sspec) {
            if let Some((lhs, rhs)) = t.split_once(':') {
                let cols = expand_varlist_columns(ds, rhs.trim())?;
                if cols.is_empty() {
                    return Err(rc_err(111, format!("variables '{rhs}' not found")));
                }
                supp_var_specs.push(McaVarSpec {
                    name: lhs.trim().to_string(),
                    cols,
                    crossed: true,
                });
            } else {
                for c in expand_varlist_columns(ds, t.trim())? {
                    supp_var_specs.push(McaVarSpec {
                        name: ds.variables[c].name.clone(),
                        cols: vec![c],
                        crossed: false,
                    });
                }
            }
        }
    }
    let mut supp_names: Vec<String> = Vec::new();
    let mut supp_cat_names: Vec<String> = Vec::new();
    let mut supp_cat_keys: Vec<String> = Vec::new();
    let mut supp_cat_var: Vec<usize> = Vec::new();
    let mut supp_var_cats: Vec<Vec<usize>> = Vec::new();
    let mut supp_mass: Vec<f64> = Vec::new();
    let mut supp_std_coord: Mat = Vec::new();
    let mut supp_prin_coord: Mat = Vec::new();
    let mut supp_coord: Mat = Vec::new();
    let mut supp_sqcorr: Mat = Vec::new();
    for (svi, sv) in supp_var_specs.iter().enumerate() {
        supp_names.push(sv.name.clone());
        let mut cats: Vec<String> = Vec::new();
        let mut obs_keys: Vec<Option<String>> = Vec::with_capacity(active_obs.len());
        for &(r, _, _) in &active_obs {
            let k_opt = row_spec_key(ds, r, &sv.cols, sv.crossed, missing);
            if let Some(ref k) = k_opt {
                if !cats.contains(k) {
                    cats.push(k.clone());
                }
            }
            obs_keys.push(k_opt);
        }
        cats.sort_by(|a, b| numeric_or_string_cmp(a, b));
        let mut lmap = HashMap::new();
        let mut idxs = Vec::with_capacity(cats.len());
        let start_k = supp_cat_names.len();
        for (li, cat) in cats.iter().enumerate() {
            let idx = start_k + li;
            supp_cat_names.push(format!("{}:{}", sv.name, cat));
            supp_cat_keys.push(cat.clone());
            supp_cat_var.push(svi);
            idxs.push(idx);
            lmap.insert(cat.clone(), li);
        }
        let n_sc = cats.len();
        let mut b_supp = zeros(n_sc, n_cats);
        let mut supp_w = vec![0.0; n_sc];
        let mut sv_tot_w = 0.0;
        for (oi, &(_, w, ref active_keys)) in active_obs.iter().enumerate() {
            if let Some(ref sk) = obs_keys[oi] {
                let li = lmap[sk];
                supp_w[li] += w;
                sv_tot_w += w;
                for vi in 0..q {
                    let h = cat_lookup[vi][&active_keys[vi]];
                    b_supp[li][h] += w;
                }
            }
        }
        for li in 0..n_sc {
            let denom = (q as f64) * supp_w[li];
            let m_k = if sv_tot_w > 0.0 {
                supp_w[li] / (sv_tot_w * q as f64)
            } else {
                0.0
            };
            supp_mass.push(m_k);
            let mut g_row = vec![0.0; dim_use];
            let mut a_row = vec![0.0; dim_use];
            let mut c_row = vec![0.0; dim_use];
            let mut sq_row = vec![0.0; dim_use];
            if denom > 0.0 {
                let mut d2_k = 0.0;
                for h in 0..n_cats {
                    let w_kh = b_supp[li][h] / denom;
                    let mh = mass[h].max(1e-30);
                    d2_k += (w_kh - mass[h]) * (w_kh - mass[h]) / mh;
                    for t in 0..dim_use {
                        let a_ht = std_coord.get(h).and_then(|row| row.get(t)).copied().unwrap_or(0.0);
                        g_row[t] += w_kh * a_ht;
                    }
                }
                let d2_use = if method == "indicator" {
                    (sv_tot_w / supp_w[li] - 1.0).max(0.0)
                } else {
                    d2_k
                };
                for t in 0..dim_use {
                    let s_t = sing.get(t).copied().unwrap_or(0.0);
                    if method == "indicator" {
                        // Greenacre's indicator-matrix projection: F = phi^{-1/2} * sum w A, A = phi^{-1} * sum w A
                        // where sing[t] == sqrt(phi[t]).
                        let raw_t = g_row[t];
                        g_row[t] = if s_t > 1e-15 { raw_t / s_t } else { 0.0 };
                        a_row[t] = if s_t > 1e-15 { g_row[t] / s_t } else { 0.0 };
                    } else {
                        a_row[t] = if s_t > 1e-15 { g_row[t] / s_t } else { 0.0 };
                    }
                    c_row[t] = if is_prin { g_row[t] } else { a_row[t] };
                    sq_row[t] = if d2_use > 1e-30 {
                        (g_row[t] * g_row[t] / d2_use).min(1.0)
                    } else {
                        0.0
                    };
                }
            }
            supp_prin_coord.push(g_row);
            supp_std_coord.push(a_row);
            supp_coord.push(c_row);
            supp_sqcorr.push(sq_row);
        }
        supp_var_cats.push(idxs);
    }

    let fit = McaFit {
        names: var_names,
        var_specs,
        cat_names,
        cat_keys,
        cat_var,
        var_cats,
        n: n_obs,
        total_w,
        dim: dim_use,
        norm: norm.clone(),
        method: method.clone(),
        adjust,
        missing,
        phi,
        sing,
        ev,
        inertia: total_inertia,
        std_coord,
        coord,
        sqcorr,
        contrib,
        mass,
        col_inertia,
        subinertia,
        sample_mask: used,
        supp_names,
        supp_var_specs,
        supp_cat_names,
        supp_cat_keys,
        supp_cat_var,
        supp_var_cats,
        supp_mass,
        supp_std_coord,
        supp_prin_coord,
        supp_coord,
        supp_sqcorr,
    };

    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String("mca".into()));
    e.insert("cmdline".into(), Cell::String(format!("mca {rest}")));
    e.insert("names".into(), Cell::String(fit.names.join(" ")));
    if !fit.supp_names.is_empty() {
        e.insert("supp".into(), Cell::String(fit.supp_names.join(" ")));
    }
    e.insert("N".into(), Cell::Number(total_w));
    e.insert("f".into(), Cell::Number(dim_use as f64));
    e.insert("inertia".into(), Cell::Number(total_inertia));
    e.insert("method".into(), Cell::String(method.clone()));
    e.insert("norm".into(), Cell::String(norm.clone()));
    e.insert("ev_unique".into(), Cell::Number(1.0));
    e.insert("adjust".into(), Cell::Number(if adjust { 1.0 } else { 0.0 }));
    e.insert("properties".into(), Cell::String("nob noV eigen".into()));
    e.insert("predict".into(), Cell::String("mcapredict".into()));
    e.insert("estat_cmd".into(), Cell::String("mca_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    let dnames = dim_names(dim_use);
    let n_supp = fit.supp_cat_names.len();
    let mut all_cat_names = fit.cat_names.clone();
    all_cat_names.extend(fit.supp_cat_names.iter().cloned());
    let n_total = all_cat_names.len();
    interp.e_matrices.insert("Sv".into(), to_stata_matrix(1, fit.sing.len(), std::slice::from_ref(&fit.sing)));
    interp.e_matrices.insert("ev".into(), to_stata_matrix(1, fit.ev.len(), std::slice::from_ref(&fit.ev)));
    interp.e_matrices.insert("Ev".into(), to_stata_matrix(1, fit.ev.len(), std::slice::from_ref(&fit.ev)));
    let mut coord_all = fit.coord.clone();
    coord_all.extend(fit.supp_coord.iter().cloned());
    interp.e_matrices.insert("coord".into(), with_names_ca(to_stata_matrix(n_total, dim_use, &coord_all), &all_cat_names, &dnames));
    let mut f_all: Mat = (0..n_cats)
        .map(|i| {
            (0..dim_use)
                .map(|d| {
                    fit.std_coord.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0)
                        * fit.sing.get(d).copied().unwrap_or(0.0)
                })
                .collect()
        })
        .collect();
    f_all.extend(fit.supp_prin_coord.iter().cloned());
    interp.e_matrices.insert("F".into(), with_names_ca(to_stata_matrix(n_total, dim_use, &f_all), &all_cat_names, &dnames));
    if n_supp > 0 {
        let mut a_all: Mat = (0..n_cats)
            .map(|i| (0..dim_use).map(|d| fit.std_coord.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0)).collect())
            .collect();
        a_all.extend(fit.supp_std_coord.iter().cloned());
        interp.e_matrices.insert("A".into(), with_names_ca(to_stata_matrix(n_total, dim_use, &a_all), &all_cat_names, &dnames));
    } else {
        interp.e_matrices.insert("A".into(), with_names_ca(to_stata_matrix(n_cats, fit.std_coord.first().map_or(0, Vec::len), &fit.std_coord), &fit.cat_names, &dim_names(fit.std_coord.first().map_or(0, Vec::len))));
    }
    let mut cgs = zeros(n_total, 3 + 3 * dim_use);
    for i in 0..n_cats {
        let qual: f64 = (0..dim_use).map(|d| fit.sqcorr[i][d]).sum();
        cgs[i][0] = fit.mass[i];
        cgs[i][1] = qual;
        cgs[i][2] = fit.col_inertia[i];
        for d in 0..dim_use {
            cgs[i][3 + 3 * d] = fit.coord[i][d];
            cgs[i][3 + 3 * d + 1] = fit.sqcorr[i][d];
            cgs[i][3 + 3 * d + 2] = fit.contrib[i][d];
        }
    }
    for si in 0..n_supp {
        let ri = n_cats + si;
        let qual: f64 = (0..dim_use).map(|d| fit.supp_sqcorr[si][d]).sum();
        cgs[ri][0] = fit.supp_mass[si];
        cgs[ri][1] = qual;
        cgs[ri][2] = f64::NAN;
        for d in 0..dim_use {
            cgs[ri][3 + 3 * d] = fit.supp_coord[si][d];
            cgs[ri][3 + 3 * d + 1] = fit.supp_sqcorr[si][d];
            cgs[ri][3 + 3 * d + 2] = f64::NAN;
        }
    }
    let mut cgs_cols = vec!["mass".to_string(), "quality".to_string(), "inertia".to_string()];
    for d in 0..dim_use {
        cgs_cols.push(format!("dim{}_coord", d + 1));
        cgs_cols.push(format!("dim{}_sqcorr", d + 1));
        cgs_cols.push(format!("dim{}_contrib", d + 1));
    }
    interp.e_matrices.insert("cGS".into(), with_names_ca(to_stata_matrix(n_total, 3 + 3 * dim_use, &cgs), &all_cat_names, &cgs_cols));
    let cm: Mat = fit.mass.iter().map(|&v| vec![v]).collect();
    interp.e_matrices.insert("c".into(), with_names_ca(to_stata_matrix(n_cats, 1, &cm), &fit.cat_names, &["mass".into()]));
    interp.e_sample = Some(fit.sample_mask.clone());
    interp.mv_state.last_mca = Some(fit.clone());

    if !quiet {
        let method_lbl = match fit.method.as_str() {
            "joint" => "Joint (JCA)",
            "indicator" => "Indicator matrix",
            _ => if fit.adjust { "Burt/adjusted inertias" } else { "Burt/unadjusted inertias" },
        };
        println!("Multiple/joint correspondence analysis                Number of obs           = {:>12}", fit.n);
        println!("                                                      Total inertia           = {:>12.8}", fit.inertia);
        println!("    Method: {:<30}            Number of axes          = {:>12}", method_lbl, fit.dim);
        println!();
        println!("                             Principal                   Cumul.");
        println!("              Dimension        inertia     Percent      percent");
        let mut cum = 0.0;
        let show_n = if fit.method == "joint" { fit.dim } else { fit.ev.len() };
        for (k, &lam) in fit.ev.iter().enumerate().take(show_n) {
            let pct = if fit.inertia > 0.0 { lam / fit.inertia * 100.0 } else { 0.0 };
            cum += pct;
            println!("                  Dim {}     {:>10.7}    {:>8.2}     {:>8.2}", k + 1, lam, pct, cum);
        }
        println!();
        println!("                  Total     {:>10.7}    {:>8.2}", fit.inertia, 100.0);
        println!();
        println!("      Statistics for column categories in {} normalization", fit.norm);
        println!("                                      Overall");
        println!("             Categories        Mass   Quality   %inert");
        for i in 0..n_cats {
            let qual: f64 = (0..fit.dim).map(|d| fit.sqcorr[i][d]).sum();
            println!("     {:>18}      {:>6.3}    {:>6.3}   {:>6.3}", fit.cat_names[i], fit.mass[i], qual, fit.col_inertia[i]);
        }
        if !fit.supp_cat_names.is_empty() {
            println!("        (supplementary)");
            for i in 0..fit.supp_cat_names.len() {
                let qual: f64 = (0..fit.dim).map(|d| fit.supp_sqcorr[i][d]).sum();
                println!("     {:>18}      {:>6.3}    {:>6.3}        .", fit.supp_cat_names[i], fit.supp_mass[i], qual);
            }
        }
        for d in 0..fit.dim {
            println!();
            println!("                                  Dimension_{}", d + 1);
            println!("             Categories       Coord    Sqcorr  Contrib");
            for i in 0..n_cats {
                println!(
                    "     {:>18}     {:>7.3}    {:>6.3}   {:>6.3}",
                    fit.cat_names[i], fit.coord[i][d], fit.sqcorr[i][d], fit.contrib[i][d]
                );
            }
            if !fit.supp_cat_names.is_empty() {
                println!("        (supplementary)");
                for i in 0..fit.supp_cat_names.len() {
                    println!(
                        "     {:>18}     {:>7.3}    {:>6.3}        .",
                        fit.supp_cat_names[i], fit.supp_coord[i][d], fit.supp_sqcorr[i][d]
                    );
                }
            }
        }
    }
    if split_option_tokens(options).iter().any(|o| o.to_ascii_lowercase().starts_with("plot")) {
        super::mv_cmds::exec_mv_plot(interp, "mcaplot", "", true)?;
    }
    Ok(())
}

fn expand_pred_vars(spec: &str, count: usize) -> Vec<String> {
    let toks = split_names(spec);
    if toks.len() == 1 && toks[0].ends_with('*') {
        let prefix = toks[0].trim_end_matches('*');
        (1..=count).map(|i| format!("{prefix}{i}")).collect()
    } else {
        toks
    }
}

fn parse_dim_list(s: &str, max_d: usize) -> Vec<usize> {
    let mut out = Vec::new();
    for tok in s.split(|c: char| c.is_whitespace() || c == ',') {
        let t = tok.trim();
        if t.is_empty() {
            continue;
        }
        if let Some((a, b)) = t.split_once('/') {
            if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                for d in lo..=hi {
                    if d >= 1 && d <= max_d {
                        out.push(d - 1);
                    }
                }
            }
        } else if let Ok(d) = t.parse::<usize>() {
            if d >= 1 && d <= max_d {
                out.push(d - 1);
            }
        }
    }
    out
}

pub(super) fn exec_ca_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    if fit.from_matrix {
        return Err(rc_err(301, "predict is not available after camat"));
    }
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut raw_names = split_names(&spec);
    let mut vtype = VariableType::Float;
    while !raw_names.is_empty() {
        let low = raw_names[0].to_ascii_lowercase();
        match low.as_str() {
            "double" => { vtype = VariableType::Double; raw_names.remove(0); }
            "float" => { vtype = VariableType::Float; raw_names.remove(0); }
            "byte" | "int" | "long" => { raw_names.remove(0); }
            _ => break,
        }
    }
    if raw_names.is_empty() {
        return Err(rc_err(198, "predict requires new variable"));
    }
    let mut kind = "row";
    let mut dims: Vec<usize> = Vec::new();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        // Check paren forms BEFORE prefix checks so row(#)/col(#) are not swallowed!
        if let Some(inner) = parse_paren_option(&opt, &["col", "column", "colscore", "colscores"]) {
            kind = "col";
            dims = parse_dim_list(&inner, fit.dim);
        } else if let Some(inner) = parse_paren_option(&opt, &["row", "rowscore", "rowscores"]) {
            kind = "row";
            dims = parse_dim_list(&inner, fit.dim);
        } else if low.starts_with("fit") {
            kind = "fit";
        } else if low.starts_with("col") || low == "c" {
            kind = "col";
        } else if low.starts_with("row") || low == "r" {
            kind = "row";
        } else if let Ok(n) = low.parse::<usize>() {
            dims = vec![n.saturating_sub(1).min(fit.dim.saturating_sub(1))];
        }
    }
    let newvars = if kind == "fit" {
        vec![raw_names[0].clone()]
    } else if raw_names.len() == 1 && raw_names[0].ends_with('*') {
        let cnt = if dims.is_empty() { fit.dim.max(1) } else { dims.len() };
        expand_pred_vars(&raw_names[0], cnt)
    } else {
        raw_names
    };
    if dims.is_empty() {
        dims = (0..newvars.len().min(fit.dim)).collect();
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let r_src_names: Vec<String> = if !fit.row_src_cols.is_empty() {
        fit.row_src_cols.clone()
    } else {
        fit.rowvar.split_whitespace().map(|s| s.to_string()).collect()
    };
    let c_src_names: Vec<String> = if !fit.col_src_cols.is_empty() {
        fit.col_src_cols.clone()
    } else {
        fit.colvar.split_whitespace().map(|s| s.to_string()).collect()
    };
    let r_src_cols: Vec<usize> = r_src_names.iter().map(|n| ds.column_index(n)).collect::<Result<_, _>>()?;
    let c_src_cols: Vec<usize> = c_src_names.iter().map(|n| ds.column_index(n)).collect::<Result<_, _>>()?;
    let row_key_of = |r: usize| -> Option<String> {
        row_spec_key(ds, r, &r_src_cols, r_src_cols.len() > 1, false)
    };
    let col_key_of = |r: usize| -> Option<String> {
        row_spec_key(ds, r, &c_src_cols, c_src_cols.len() > 1, false)
    };

    if kind == "fit" {
        let mut vals = vec![Cell::Missing; ds.row_count()];
        for r in 0..ds.row_count() {
            if !mask[r] {
                continue;
            }
            let Some(rk) = row_key_of(r) else { continue; };
            let Some(ck) = col_key_of(r) else { continue; };
            if let (Some(ri), Some(ci)) = (
                fit.row_names.iter().position(|x| x == &rk),
                fit.col_names.iter().position(|x| x == &ck),
            ) {
                let mut s = 0.0;
                for k in 0..fit.dim {
                    s += fit.sing[k] * fit.std_r[ri][k] * fit.std_c[ci][k];
                }
                let f_rc = fit.row_mass[ri] * fit.col_mass[ci] * (1.0 + s) * fit.total;
                vals[r] = Cell::Number(f_rc);
            }
        }
        let ds_mut = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        ds_mut.add_variable(newvars[0].clone(), vtype, vals)?;
        return Ok(());
    }

    let (use_cols, names, coord) = if kind == "col" {
        (&c_src_cols, &fit.col_names, &fit.col_coord)
    } else {
        (&r_src_cols, &fit.row_names, &fit.row_coord)
    };
    let mut cols_out: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; newvars.len()];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let Some(key) = row_spec_key(ds, r, use_cols, use_cols.len() > 1, false) else { continue; };
        if let Some(pos) = names.iter().position(|n| *n == key) {
            for (vi, &d) in dims.iter().enumerate().take(newvars.len()) {
                cols_out[vi][r] = Cell::Number(coord[pos][d]);
            }
        }
    }
    let ds_mut = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    for (vi, nv) in newvars.iter().enumerate() {
        ds_mut.add_variable(nv.clone(), vtype, cols_out[vi].clone())?;
    }
    Ok(())
}

pub(super) fn exec_mca_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_mca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut raw_names = split_names(&spec);
    let mut vtype = VariableType::Float;
    while !raw_names.is_empty() {
        let low = raw_names[0].to_ascii_lowercase();
        match low.as_str() {
            "double" => { vtype = VariableType::Double; raw_names.remove(0); }
            "float" => { vtype = VariableType::Float; raw_names.remove(0); }
            "byte" | "int" | "long" => { raw_names.remove(0); }
            _ => break,
        }
    }
    if raw_names.is_empty() {
        return Err(rc_err(198, "predict requires new variable"));
    }
    let mut score_var: Option<String> = None;
    let mut norm = fit.norm.clone();
    let mut dims: Vec<usize> = Vec::new();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["score", "sc"]) {
            score_var = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
            let nl = inner.trim().to_ascii_lowercase();
            norm = if nl.starts_with("prin") || nl == "p" {
                "principal".to_string()
            } else {
                "standard".to_string()
            };
        } else if let Some(inner) = parse_paren_option(&opt, &["dimensions", "dimension", "dim"]) {
            dims = parse_dim_list(&inner, fit.dim);
        } else if low.starts_with("rowscore") || low == "row" {
            score_var = None;
        }
    }
    let newvars = if raw_names.len() == 1 && raw_names[0].ends_with('*') {
        let cnt = if dims.is_empty() { fit.dim.max(1) } else { dims.len() };
        expand_pred_vars(&raw_names[0], cnt)
    } else {
        raw_names
    };
    if dims.is_empty() {
        dims = (0..newvars.len().min(fit.dim)).collect();
    }
    let use_prin = norm.starts_with("prin");
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let nrows = ds.row_count();
    let mut cols_out: Vec<Vec<Cell>> = vec![vec![Cell::Missing; nrows]; newvars.len()];

    if let Some(ref sv) = score_var {
        if let Some(vi) = fit.names.iter().position(|n| n.eq_ignore_ascii_case(sv)) {
            let vs = &fit.var_specs[vi];
            let cat_idxs = &fit.var_cats[vi];
            for r in 0..nrows {
                if !mask[r] {
                    continue;
                }
                let Some(key) = row_spec_key(ds, r, &vs.cols, vs.crossed, fit.missing) else {
                    continue;
                };
                if let Some(&ci) = cat_idxs.iter().find(|&&ci| fit.cat_keys[ci] == key) {
                    for (oi, &d) in dims.iter().enumerate().take(newvars.len()) {
                        let a = fit.std_coord.get(ci).and_then(|row| row.get(d)).copied().unwrap_or(0.0);
                        let val = if use_prin { a * fit.sing.get(d).copied().unwrap_or(0.0) } else { a };
                        cols_out[oi][r] = Cell::Number(val);
                    }
                }
            }
        } else if let Some(svi) = fit.supp_names.iter().position(|n| n.eq_ignore_ascii_case(sv)) {
            let vs = &fit.supp_var_specs[svi];
            let cat_idxs = &fit.supp_var_cats[svi];
            for r in 0..nrows {
                if !mask[r] {
                    continue;
                }
                let Some(key) = row_spec_key(ds, r, &vs.cols, vs.crossed, fit.missing) else {
                    continue;
                };
                if let Some(&ci) = cat_idxs.iter().find(|&&ci| fit.supp_cat_keys[ci] == key) {
                    for (oi, &d) in dims.iter().enumerate().take(newvars.len()) {
                        let val = if use_prin {
                            fit.supp_prin_coord.get(ci).and_then(|row| row.get(d)).copied().unwrap_or(0.0)
                        } else {
                            fit.supp_std_coord.get(ci).and_then(|row| row.get(d)).copied().unwrap_or(0.0)
                        };
                        cols_out[oi][r] = Cell::Number(val);
                    }
                }
            }
        } else {
            return Err(rc_err(198, format!("variable {sv} not found in mca model")));
        }
    } else {
        // Indicator-method row scores: R_{it} = sum_h Z_{ih} A_{ht} / (q * sqrt(phi_t))
        // In principal normalization: multiply by sqrt(lambda_t).
        let q = fit.var_specs.len() as f64;
        for r in 0..nrows {
            if !mask[r] {
                continue;
            }
            let mut obs_cats = Vec::with_capacity(fit.var_specs.len());
            let mut ok = true;
            for (vi, vs) in fit.var_specs.iter().enumerate() {
                let Some(key) = row_spec_key(ds, r, &vs.cols, vs.crossed, fit.missing) else {
                    ok = false;
                    break;
                };
                if let Some(&ci) = fit.var_cats[vi].iter().find(|&&ci| fit.cat_keys[ci] == key) {
                    obs_cats.push(ci);
                } else {
                    ok = false;
                    break;
                }
            }
            if !ok {
                continue;
            }
            for (oi, &d) in dims.iter().enumerate().take(newvars.len()) {
                let phi_t = fit.phi.get(d).copied().unwrap_or(0.0);
                if phi_t <= 1e-14 {
                    continue;
                }
                let sum_a: f64 = obs_cats
                    .iter()
                    .map(|&ci| fit.std_coord.get(ci).and_then(|row| row.get(d)).copied().unwrap_or(0.0))
                    .sum();
                let std_row = sum_a / (q * phi_t.sqrt());
                let val = if use_prin {
                    std_row * fit.sing.get(d).copied().unwrap_or(0.0)
                } else {
                    std_row
                };
                cols_out[oi][r] = Cell::Number(val);
            }
        }
    }

    let ds_mut = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    for (oi, nv) in newvars.iter().enumerate() {
        ds_mut.add_variable(nv.clone(), vtype, cols_out[oi].clone())?;
    }
    Ok(())
}

pub(super) fn exec_ca_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, _options) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    let nr = fit.row_names.len();
    let nc = fit.col_names.len();
    if low.starts_with("prof") {
        let mut rprof = zeros(nr, nc);
        let mut cprof = zeros(nc, nr);
        for i in 0..nr {
            let sum: f64 = fit.table[i].iter().sum();
            for j in 0..nc {
                rprof[i][j] = fit.table[i][j] / sum.max(1e-30);
            }
        }
        for j in 0..nc {
            let sum: f64 = (0..nr).map(|i| fit.table[i][j]).sum();
            for i in 0..nr {
                cprof[j][i] = fit.table[i][j] / sum.max(1e-30);
            }
        }
        if !quiet {
            println!("Row profiles (rows sum to 1)");
            print!("{:>16}", "");
            for j in 0..nc {
                print!(" {:>10}", fit.col_names[j]);
            }
            println!();
            for i in 0..nr {
                print!("{:>16}", fit.row_names[i]);
                for j in 0..nc {
                    print!(" {:>10.4}", rprof[i][j]);
                }
                println!();
            }
            println!();
            println!("Column profiles (columns sum to 1)");
            print!("{:>16}", "");
            for j in 0..nc {
                print!(" {:>10}", fit.col_names[j]);
            }
            println!();
            for i in 0..nr {
                print!("{:>16}", fit.row_names[i]);
                for j in 0..nc {
                    print!(" {:>10.4}", cprof[j][i]);
                }
                println!();
            }
        }
        interp.r_matrices.insert("P_row".into(), with_names_ca(to_stata_matrix(nr, nc, &rprof), &fit.row_names, &fit.col_names));
        interp.r_matrices.insert("P_col".into(), with_names_ca(to_stata_matrix(nc, nr, &cprof), &fit.col_names, &fit.row_names));
        return Ok(());
    }
    if low.starts_with("dist") {
        // Pairwise chi-squared distances between row profiles and between column profiles
        let mut rdist = zeros(nr, nr);
        for i in 0..nr {
            let si: f64 = fit.table[i].iter().sum();
            for k in 0..nr {
                let sk: f64 = fit.table[k].iter().sum();
                let mut d2 = 0.0;
                for j in 0..nc {
                    let diff = fit.table[i][j] / si.max(1e-30) - fit.table[k][j] / sk.max(1e-30);
                    d2 += diff * diff / fit.col_mass[j].max(1e-30);
                }
                rdist[i][k] = d2.sqrt();
            }
        }
        let mut cdist = zeros(nc, nc);
        for j in 0..nc {
            let sj: f64 = (0..nr).map(|i| fit.table[i][j]).sum();
            for l in 0..nc {
                let sl: f64 = (0..nr).map(|i| fit.table[i][l]).sum();
                let mut d2 = 0.0;
                for i in 0..nr {
                    let diff = fit.table[i][j] / sj.max(1e-30) - fit.table[i][l] / sl.max(1e-30);
                    d2 += diff * diff / fit.row_mass[i].max(1e-30);
                }
                cdist[j][l] = d2.sqrt();
            }
        }
        if !quiet {
            println!("Chi-squared distances between the row profiles");
            for i in 0..nr {
                print!("{:>16}", fit.row_names[i]);
                for k in 0..nr {
                    print!(" {:>8.4}", rdist[i][k]);
                }
                println!();
            }
            println!();
            println!("Chi-squared distances between the column profiles");
            for j in 0..nc {
                print!("{:>16}", fit.col_names[j]);
                for l in 0..nc {
                    print!(" {:>8.4}", cdist[j][l]);
                }
                println!();
            }
        }
        interp.r_matrices.insert("Drow".into(), with_names_ca(to_stata_matrix(nr, nr, &rdist), &fit.row_names, &fit.row_names));
        interp.r_matrices.insert("Dcol".into(), with_names_ca(to_stata_matrix(nc, nc, &cdist), &fit.col_names, &fit.col_names));
        return Ok(());
    }
    if low.starts_with("tab") {
        let mut fitted = zeros(nr, nc);
        for i in 0..nr {
            for j in 0..nc {
                let mut s = 0.0;
                for k in 0..fit.dim {
                    s += fit.sing[k] * fit.std_r[i][k] * fit.std_c[j][k];
                }
                fitted[i][j] = fit.row_mass[i] * fit.col_mass[j] * (1.0 + s) * fit.total;
            }
        }
        if !quiet {
            println!("Observed and fitted correspondence table (rank {})", fit.dim);
            println!("            Row            Col    Observed      Fitted    Residual");
            for i in 0..nr {
                for j in 0..nc {
                    println!(
                        "{:>15}{:>15} {:>10.2} {:>10.2} {:>10.2}",
                        fit.row_names[i], fit.col_names[j], fit.table[i][j], fitted[i][j], fit.table[i][j] - fitted[i][j]
                    );
                }
            }
        }
        interp.r_matrices.insert("F".into(), with_names_ca(to_stata_matrix(nr, nc, &fitted), &fit.row_names, &fit.col_names));
        return Ok(());
    }
    if low.starts_with("inert") {
        let mut imat = zeros(nr, nc);
        for i in 0..nr {
            for j in 0..nc {
                let p_ij = fit.table[i][j] / fit.total;
                let e_ij = fit.row_mass[i] * fit.col_mass[j];
                imat[i][j] = (p_ij - e_ij) * (p_ij - e_ij) / e_ij.max(1e-30);
            }
        }
        if !quiet {
            println!("Inertia contributions of individual cells");
            for i in 0..nr {
                print!("{:>16}", fit.row_names[i]);
                for j in 0..nc {
                    print!(" {:>9.5}", imat[i][j]);
                }
                println!();
            }
        }
        interp.r_matrices.insert("Q".into(), with_names_ca(to_stata_matrix(nr, nc, &imat), &fit.row_names, &fit.col_names));
        return Ok(());
    }
    if low.starts_with("load") {
        // Correlations of row/column profiles with axes (equals sqcorr.sqrt() with coordinate sign)
        let mut lc = zeros(nc, fit.dim);
        let mut lr = zeros(nr, fit.dim);
        for i in 0..nr {
            for k in 0..fit.dim {
                let sgn = if fit.std_r[i][k] < 0.0 { -1.0 } else { 1.0 };
                lr[i][k] = sgn * fit.row_sqcorr[i][k].sqrt();
            }
        }
        for j in 0..nc {
            for k in 0..fit.dim {
                let sgn = if fit.std_c[j][k] < 0.0 { -1.0 } else { 1.0 };
                lc[j][k] = sgn * fit.col_sqcorr[j][k].sqrt();
            }
        }
        if !quiet {
            println!("Correlations of row profiles with axes");
            for i in 0..nr {
                print!("{:>16}", fit.row_names[i]);
                for k in 0..fit.dim {
                    print!(" {:>8.4}", lr[i][k]);
                }
                println!();
            }
            println!("Correlations of column profiles with axes");
            for j in 0..nc {
                print!("{:>16}", fit.col_names[j]);
                for k in 0..fit.dim {
                    print!(" {:>8.4}", lc[j][k]);
                }
                println!();
            }
        }
        let dnames = dim_names(fit.dim);
        interp.r_matrices.insert("LR".into(), with_names_ca(to_stata_matrix(nr, fit.dim, &lr), &fit.row_names, &dnames));
        interp.r_matrices.insert("LC".into(), with_names_ca(to_stata_matrix(nc, fit.dim, &lc), &fit.col_names, &dnames));
        return Ok(());
    }
    if low.starts_with("coord") {
        print_ca_fit(&fit, quiet, false, false);
        return Ok(());
    }
    if low.starts_with("summar") {
        if fit.from_matrix {
            return Err(rc_err(301, "estat summarize is not available after camat"));
        }
        if !quiet {
            println!("Estimation sample ca (N = {})", fit.n);
            println!("  Row variable:    {}", fit.rowvar);
            println!("  Column variable: {}", fit.colvar);
        }
        return Ok(());
    }
    Err(rc_err(198, format!("estat {main} is not valid after ca")))
}

pub(super) fn exec_mca_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_mca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    let opt_low = options.to_ascii_lowercase();
    if low.starts_with("coord") {
        let mut norm = fit.norm.clone();
        if let Some(inner) = split_option_tokens(options)
            .iter()
            .find_map(|o| parse_paren_option(o, &["normalize", "norm"]))
        {
            norm = if inner.trim().to_ascii_lowercase().starts_with("prin") {
                "principal".to_string()
            } else {
                "standard".to_string()
            };
        }
        let use_prin = norm.starts_with("prin");
        let n_cats = fit.cat_names.len();
        let n_supp = fit.supp_cat_names.len();
        let n_total = n_cats + n_supp;
        let mut all_names = fit.cat_names.clone();
        all_names.extend(fit.supp_cat_names.iter().cloned());
        let mut cmat = zeros(n_total, fit.dim);
        for i in 0..n_cats {
            for d in 0..fit.dim {
                let a = fit.std_coord.get(i).and_then(|r| r.get(d)).copied().unwrap_or(0.0);
                cmat[i][d] = if use_prin { a * fit.sing.get(d).copied().unwrap_or(0.0) } else { a };
            }
        }
        for si in 0..n_supp {
            for d in 0..fit.dim {
                cmat[n_cats + si][d] = if use_prin {
                    fit.supp_prin_coord.get(si).and_then(|r| r.get(d)).copied().unwrap_or(0.0)
                } else {
                    fit.supp_std_coord.get(si).and_then(|r| r.get(d)).copied().unwrap_or(0.0)
                };
            }
        }
        if !quiet {
            println!("Category coordinates in {} normalization", norm);
            print!("{:>20}", "Category");
            for d in 0..fit.dim {
                print!("  {:>10}", format!("Dim{}", d + 1));
            }
            println!();
            for (i, nm) in fit.cat_names.iter().enumerate() {
                print!("{:>20}", nm);
                for d in 0..fit.dim {
                    print!("  {:>10.4}", cmat[i][d]);
                }
                println!();
            }
            if n_supp > 0 {
                println!("   (supplementary)");
                for (si, nm) in fit.supp_cat_names.iter().enumerate() {
                    print!("{:>20}", nm);
                    for d in 0..fit.dim {
                        print!("  {:>10.4}", cmat[n_cats + si][d]);
                    }
                    println!();
                }
            }
        }
        let _ = opt_low;
        interp.r_matrices.insert("Coord".into(), with_names_ca(to_stata_matrix(n_total, fit.dim, &cmat), &all_names, &dim_names(fit.dim)));
        return Ok(());
    }
    if low.starts_with("sub") {
        let Some(ref sub_m) = fit.subinertia else {
            return Err(rc_err(301, "estat subinertia is only available after mca, method(joint)"));
        };
        let q = fit.names.len();
        if !quiet {
            println!("Matrix of inertias of the active variables");
            print!("{:>14}", "");
            for nm in &fit.names {
                print!(" {:>10}", nm);
            }
            println!();
            for i in 0..q {
                print!("{:>14}", fit.names[i]);
                for j in 0..q {
                    print!(" {:>10.6}", sub_m[i][j]);
                }
                println!();
            }
        }
        interp.r_matrices.insert("inertia_sub".into(), with_names_ca(to_stata_matrix(q, q, sub_m), &fit.names, &fit.names));
        return Ok(());
    }
    if low.starts_with("summar") {
        if !quiet {
            println!("Estimation sample mca (N = {})", fit.n);
            println!("  Active variables: {}", fit.names.join(" "));
            println!("  Active categories: {}", fit.cat_names.len());
            println!("  Total inertia: {:.6}", fit.inertia);
        }
        return Ok(());
    }
    if low.starts_with("inert") {
        if !quiet {
            println!("Total inertia = {:.6}", fit.inertia);
        }
        return Ok(());
    }
    Err(rc_err(198, format!("estat {main} is not valid after mca")))
}
