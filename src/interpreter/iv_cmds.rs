//! Stata 19 instrumental-variables estimation and postestimation commands:
//! - `ivregress` (`2sls`, `liml`, `gmm` with `wmatrix(unadjusted|robust|cluster)`)
//! - `estat endogenous` (after `ivregress`)
//! - `estat firststage` (after `ivregress`)
//! - `estat overid` (after `ivregress`)
//! - `ivtobit` (ML estimator with `ll[(#)]` and/or `ul[(#)]`)
//! - `margins, dydx(*) predict(p(a, b))` helper after `ivtobit`

use std::collections::{HashMap, HashSet};

use super::*;
use crate::output::println;
use crate::regression::{
    jacobi_eigen_symmetric, ln_normal_cdf, sandwich_matrix, solve_linear_system,
    t_inv_two_sided, t_two_sided_p, DesignTerm,
};

type KclassFit = Result<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>), String>;
type GmmWFit = Result<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>, f64), String>;
type IvtobitFit = Result<(Vec<f64>, f64, Vec<Vec<f64>>, usize, bool), String>;
type IvDesignBundle = Result<(IvDesign, String, String, bool, bool, Option<String>), String>;

const IV_INV_SQRT_2PI: f64 = 0.398_942_280_401_432_7;
const IV_LN_2PI: f64 = 1.837_877_066_409_345_3;

#[inline]
fn iv_normal_pdf(x: f64) -> f64 {
    IV_INV_SQRT_2PI * (-0.5 * x * x).exp()
}

/// Stable inverse Mills ratio `phi(z) / Phi(z)`.
#[inline]
fn iv_inv_mills(z: f64) -> f64 {
    if z > -30.0 {
        let ln_phi = -0.5 * z * z - 0.5 * IV_LN_2PI;
        let ln_cdf = ln_normal_cdf(z);
        (ln_phi - ln_cdf).exp()
    } else {
        // Asymptotic expansion for extreme lower tail: phi(z)/Phi(z) ≈ -z - 1/z + 2/z^3
        -z - 1.0 / z + 2.0 / (z * z * z)
    }
}

// ---------------------------------------------------------------------------
// Linear algebra helpers
// ---------------------------------------------------------------------------

#[inline]
fn iv_dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b.iter()).map(|(&x, &y)| x * y).sum()
}

fn iv_transpose(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    if a.is_empty() {
        return Vec::new();
    }
    let rows = a.len();
    let cols = a[0].len();
    let mut out = vec![vec![0.0; rows]; cols];
    for (i, row) in a.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            out[j][i] = v;
        }
    }
    out
}

fn iv_matmul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    if m == 0 {
        return Vec::new();
    }
    let k = a[0].len();
    let n = if b.is_empty() { 0 } else { b[0].len() };
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for p in 0..k {
            let aip = a[i][p];
            if aip == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += aip * b[p][j];
            }
        }
    }
    out
}

fn iv_matvec(a: &[Vec<f64>], v: &[f64]) -> Vec<f64> {
    a.iter().map(|row| iv_dot(row, v)).collect()
}

fn iv_xtx(x: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let k = if x.is_empty() { 0 } else { x[0].len() };
    let mut out = vec![vec![0.0; k]; k];
    for row in x {
        for i in 0..k {
            let xi = row[i];
            if xi == 0.0 {
                continue;
            }
            for j in i..k {
                out[i][j] += xi * row[j];
            }
        }
    }
    symmetrize_from_upper(&mut out);
    out
}

fn iv_xty(x: &[Vec<f64>], y: &[f64]) -> Vec<f64> {
    let k = if x.is_empty() { 0 } else { x[0].len() };
    let mut out = vec![0.0; k];
    for (row, &yi) in x.iter().zip(y.iter()) {
        for j in 0..k {
            out[j] += row[j] * yi;
        }
    }
    out
}

fn iv_xtw(x: &[Vec<f64>], z: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let kx = if x.is_empty() { 0 } else { x[0].len() };
    let kz = if z.is_empty() { 0 } else { z[0].len() };
    let mut out = vec![vec![0.0; kz]; kx];
    for (xr, zr) in x.iter().zip(z.iter()) {
        for i in 0..kx {
            let xi = xr[i];
            if xi == 0.0 {
                continue;
            }
            for j in 0..kz {
                out[i][j] += xi * zr[j];
            }
        }
    }
    out
}

fn iv_weighted_xtx(x: &[Vec<f64>], w: &[f64]) -> Vec<Vec<f64>> {
    let k = if x.is_empty() { 0 } else { x[0].len() };
    let mut out = vec![vec![0.0; k]; k];
    for (row, &wi) in x.iter().zip(w.iter()) {
        if wi == 0.0 {
            continue;
        }
        for i in 0..k {
            let wxi = wi * row[i];
            for j in i..k {
                out[i][j] += wxi * row[j];
            }
        }
    }
    symmetrize_from_upper(&mut out);
    out
}

fn iv_sym_inv_sqrt(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let p = a.len();
    // Symmetrize first to avoid floating-point asymmetry.
    let mut sym = a.to_vec();
    symmetrize_average(&mut sym);
    let (evals, evecs) = jacobi_eigen_symmetric(&sym);
    for &ev in &evals {
        if !ev.is_finite() || ev <= 1e-15 {
            return Err(rc_err(498, "matrix is not positive definite"));
        }
    }
    let mut out = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            let mut s = 0.0;
            for k in 0..p {
                s += evecs[i][k] * (1.0 / evals[k].sqrt()) * evecs[j][k];
            }
            out[i][j] = s;
        }
    }
    Ok(out)
}

/// Minimum eigenvalue of the symmetric generalized eigenproblem `B v = lambda A v`
/// with symmetric positive-definite `A` and symmetric `B`.
fn iv_gen_min_eig(b: &[Vec<f64>], a: &[Vec<f64>]) -> Result<f64, String> {
    let a_inv_sqrt = iv_sym_inv_sqrt(a)?;
    let mid = iv_matmul(&a_inv_sqrt, &iv_matmul(b, &a_inv_sqrt));
    let mut sym = mid.clone();
    symmetrize_average(&mut sym);
    let (evals, _) = jacobi_eigen_symmetric(&sym);
    evals
        .last()
        .copied()
        .ok_or_else(|| rc_err(498, "failed to compute minimum eigenvalue"))
}

/// OLS fit of `y` on `x` (design matrix already includes constant if desired).
/// Returns `(beta, residuals, rss)`.
fn iv_ols_fit(x: &[Vec<f64>], y: &[f64]) -> Result<(Vec<f64>, Vec<f64>, f64), String> {
    let xtx = iv_xtx(x);
    let xty = iv_xty(x, y);
    let beta = solve_linear_system(&xtx, &xty)?;
    let mut resid = Vec::with_capacity(y.len());
    let mut rss = 0.0;
    for (row, &yi) in x.iter().zip(y.iter()) {
        let r = yi - iv_dot(row, &beta);
        rss += r * r;
        resid.push(r);
    }
    Ok((beta, resid, rss))
}

/// Project vector `y` onto column space of `z` and return fitted values `P_Z y`.
fn iv_project_vec(y: &[f64], z: &[Vec<f64>]) -> Result<Vec<f64>, String> {
    let ztz = iv_xtx(z);
    let zty = iv_xty(z, y);
    let pi = solve_linear_system(&ztz, &zty)?;
    Ok(z.iter().map(|zr| iv_dot(zr, &pi)).collect())
}

/// Project matrix `a` (`n x p`) onto column space of `z` (`n x kz`) and return `P_Z A`.
fn iv_project_mat(a: &[Vec<f64>], z: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let n = a.len();
    if n == 0 {
        return Ok(Vec::new());
    }
    let p = a[0].len();
    let ztz = iv_xtx(z);
    let ztz_inv = invert_matrix(&ztz)?;
    let zta = iv_xtw(z, a);
    let coefs = iv_matmul(&ztz_inv, &zta); // kz x p
    let mut out = vec![vec![0.0; p]; n];
    for i in 0..n {
        for j in 0..p {
            let mut s = 0.0;
            for r in 0..coefs.len() {
                s += z[i][r] * coefs[r][j];
            }
            out[i][j] = s;
        }
    }
    Ok(out)
}

/// Residual matrix `M_Z A = A - P_Z A`.
fn iv_resid_mat(a: &[Vec<f64>], z: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let pa = iv_project_mat(a, z)?;
    Ok(a.iter()
        .zip(pa.iter())
        .map(|(ar, pr)| ar.iter().zip(pr.iter()).map(|(&x, &y)| x - y).collect())
        .collect())
}

fn iv_quad_form_inv(b: &[f64], v: &[Vec<f64>]) -> Result<f64, String> {
    if b.is_empty() {
        return Ok(0.0);
    }
    let sol = solve_linear_system(v, b)?;
    Ok(iv_dot(b, &sol))
}

fn iv_submatrix(m: &[Vec<f64>], idxs: &[usize]) -> Vec<Vec<f64>> {
    idxs.iter()
        .map(|&i| idxs.iter().map(|&j| m[i][j]).collect())
        .collect()
}

fn iv_k_matrix_score(k_mat: &[Vec<f64>]) -> Result<f64, String> {
    let n = k_mat.len();
    let p = if n == 0 { 0 } else { k_mat[0].len() };
    if n == 0 || p == 0 {
        return Ok(0.0);
    }
    let ones = vec![1.0; n];
    let (_beta, resid, _rss) = iv_ols_fit(k_mat, &ones)?;
    let rss: f64 = resid.iter().map(|r| r * r).sum();
    Ok((n as f64 - rss).max(0.0))
}

fn iv_robust_vcov_ols(x: &[Vec<f64>], resid: &[f64], small: bool) -> Result<Vec<Vec<f64>>, String> {
    let n = x.len();
    let k = if n == 0 { 0 } else { x[0].len() };
    let bread = invert_matrix(&iv_xtx(x))?;
    let w: Vec<f64> = resid.iter().map(|r| r * r).collect();
    let meat = iv_weighted_xtx(x, &w);
    let scale = if small && n > k {
        (n as f64) / ((n - k) as f64)
    } else {
        1.0
    };
    Ok(sandwich_matrix(&bread, &meat, scale))
}

fn iv_cluster_meat(x: &[Vec<f64>], resid: &[f64], clusters: &[String]) -> (Vec<Vec<f64>>, usize) {
    let k = if x.is_empty() { 0 } else { x[0].len() };
    let mut scores: HashMap<&str, Vec<f64>> = HashMap::new();
    for ((row, &r), cl) in x.iter().zip(resid.iter()).zip(clusters.iter()) {
        let entry = scores.entry(cl.as_str()).or_insert_with(|| vec![0.0; k]);
        for j in 0..k {
            entry[j] += row[j] * r;
        }
    }
    let n_clust = scores.len();
    let mut meat = vec![vec![0.0; k]; k];
    for q in scores.values() {
        for i in 0..k {
            for j in i..k {
                meat[i][j] += q[i] * q[j];
            }
        }
    }
    symmetrize_from_upper(&mut meat);
    (meat, n_clust)
}

fn iv_cluster_meat_n(
    z: &[Vec<f64>],
    resid: &[f64],
    clusters: &[String],
) -> (Vec<Vec<f64>>, usize) {
    let (mut meat, g) = iv_cluster_meat(z, resid, clusters);
    let n = z.len() as f64;
    if n > 0.0 {
        for row in &mut meat {
            for v in row {
                *v /= n;
            }
        }
    }
    (meat, g)
}

fn iv_matrix_from_vec_vec(
    data: &[Vec<f64>],
    row_names: Vec<String>,
    col_names: Vec<String>,
) -> StataMatrix {
    let rows = data.len();
    let cols = if rows == 0 { 0 } else { data[0].len() };
    let mut flat = Vec::with_capacity(rows * cols);
    for r in data {
        flat.extend_from_slice(r);
    }
    let mut m = StataMatrix::new(rows, cols, flat);
    if row_names.len() == rows {
        m.row_names = row_names;
    }
    if col_names.len() == cols {
        m.col_names = col_names;
    }
    m
}

fn iv_row_matrix(data: &[f64], col_names: Vec<String>) -> StataMatrix {
    let mut m = StataMatrix::new(1, data.len(), data.to_vec());
    m.row_names = vec!["y1".to_string()];
    if col_names.len() == data.len() {
        m.col_names = col_names;
    }
    m
}

// ---------------------------------------------------------------------------
// Parsing and design-matrix helpers
// ---------------------------------------------------------------------------

struct IvSpec {
    depvar: String,
    exog_tokens: Vec<String>,
    endog_tokens: Vec<String>,
    instr_tokens: Vec<String>,
}

fn iv_parse_spec(cmd: &str, main_spec: &str) -> Result<IvSpec, String> {
    let open = main_spec
        .find('(')
        .ok_or_else(|| rc_err(198, format!("{cmd} requires (endog = instruments)")))?;
    let close = main_spec
        .rfind(')')
        .ok_or_else(|| rc_err(198, format!("{cmd} missing ')' in (endog = instruments)")))?;
    if close <= open {
        return Err(rc_err(198, format!("{cmd} invalid parentheses specification")));
    }
    let before_paren = main_spec[..open].trim();
    let after_paren = main_spec[close + 1..].trim();
    let inside_paren = main_spec[open + 1..close].trim();
    let eq_pos = inside_paren
        .find('=')
        .ok_or_else(|| rc_err(198, format!("{cmd} (endog = instruments) requires '='")))?;
    let endog_tokens = split_names(inside_paren[..eq_pos].trim());
    let instr_tokens = split_names(inside_paren[eq_pos + 1..].trim());
    if endog_tokens.is_empty() {
        return Err(rc_err(198, format!("{cmd} requires at least one endogenous variable")));
    }
    let mut head_tokens = split_names(before_paren);
    head_tokens.extend(split_names(after_paren));
    let Some((depvar, exog_tokens)) = head_tokens.split_first() else {
        return Err(rc_err(198, format!("{cmd} requires a dependent variable")));
    };
    Ok(IvSpec {
        depvar: depvar.to_string(),
        exog_tokens: exog_tokens.to_vec(),
        endog_tokens,
        instr_tokens,
    })
}

fn iv_ensure_numeric(dataset: &Dataset, col: usize, role: &str) -> Result<(), String> {
    let meta = &dataset.variables[col];
    if matches!(
        meta.storage_type,
        VariableType::FixedString(_) | VariableType::LongString
    ) {
        return Err(rc_err(
            109,
            format!("{} is a string variable and may not be used as {role}", meta.name),
        ));
    }
    Ok(())
}

fn iv_collect_term_cols(term: &DesignTerm, out: &mut Vec<usize>) {
    match term {
        DesignTerm::Continuous(c) => {
            if !out.contains(c) {
                out.push(*c);
            }
        }
        DesignTerm::Indicator { col, .. } => {
            if !out.contains(col) {
                out.push(*col);
            }
        }
        DesignTerm::Product(parts) => {
            for p in parts {
                iv_collect_term_cols(p, out);
            }
        }
    }
}

fn iv_token_base_col(dataset: &Dataset, token: &str) -> Option<usize> {
    let t = token.trim();
    if let Ok(c) = dataset.column_index(t) {
        return Some(c);
    }
    if let Some((_, rest)) = t.split_once('.') {
        if let Ok(c) = dataset.column_index(rest) {
            return Some(c);
        }
    }
    None
}

fn iv_cluster_key(cell: &Cell) -> Option<String> {
    match cell {
        Cell::Number(v) if v.is_finite() => Some(format!("{v:.15}")),
        Cell::String(s) if !s.is_empty() => Some(s.clone()),
        _ => None,
    }
}

struct IvDesign {
    est_rows: Vec<usize>,
    sample_mask: Vec<bool>,
    depvar_col: usize,
    depvar_name: String,
    y: Vec<f64>,
    endog_names: Vec<String>,
    endog_terms: Vec<DesignTerm>,
    exog_names: Vec<String>,
    exog_terms: Vec<DesignTerm>,
    excl_names: Vec<String>,

    /// `n x p` matrix of endogenous regressors.
    y_endog: Vec<Vec<f64>>,
    /// `n x k1` matrix of included exogenous regressors (WITHOUT constant).
    x1_nc: Vec<Vec<f64>>,
    /// `n x k2` matrix of excluded instruments.
    x2: Vec<Vec<f64>>,
    /// Optional cluster labels aligned with `est_rows`.
    clusters: Option<Vec<String>>,
}

impl IvDesign {
    fn build(
        dataset: &Dataset,
        base_mask: &[bool],
        depvar: &str,
        exog_tokens: &[String],
        endog_tokens: &[String],
        instr_tokens: &[String],
        cluster_var: Option<&str>,
    ) -> Result<Self, String> {
        let depvar_col = dataset.column_index(depvar)?;
        iv_ensure_numeric(dataset, depvar_col, "dependent variable")?;
        let depvar_name = dataset.variables[depvar_col].name.clone();

        let cluster_col = match cluster_var {
            Some(cv) => Some(dataset.column_index(cv)?),
            None => None,
        };

        // Preliminary row set using referenced base columns to discover factor levels cleanly.
        let mut ref_cols = vec![depvar_col];
        let mut all_tokens: Vec<String> = Vec::new();
        all_tokens.extend(exog_tokens.iter().cloned());
        all_tokens.extend(endog_tokens.iter().cloned());
        all_tokens.extend(instr_tokens.iter().cloned());
        for tok in &all_tokens {
            for part in tok.split('#') {
                if let Some(c) = iv_token_base_col(dataset, part) {
                    iv_ensure_numeric(dataset, c, "regressor or instrument")?;
                    if !ref_cols.contains(&c) {
                        ref_cols.push(c);
                    }
                }
            }
        }
        let mut prelim_rows = Vec::new();
        for (i, row) in dataset.rows.iter().enumerate() {
            if !base_mask.get(i).copied().unwrap_or(false) {
                continue;
            }
            if ref_cols
                .iter()
                .all(|&c| row.get(c).and_then(Cell::as_number).is_some())
            {
                if let Some(cc) = cluster_col {
                    if row.get(cc).and_then(iv_cluster_key).is_none() {
                        continue;
                    }
                }
                prelim_rows.push(i);
            }
        }

        let (endog_names, endog_terms) = expand_rhs_design(dataset, endog_tokens, &prelim_rows)?;
        let (exog_names, exog_terms) = expand_rhs_design(dataset, exog_tokens, &prelim_rows)?;
        let (instr_names_all, instr_terms_all) =
            expand_rhs_design(dataset, instr_tokens, &prelim_rows)?;

        // Exclude duplicates already present in included exogenous variables.
        let exog_set: HashSet<String> =
            exog_names.iter().map(|s| s.to_ascii_lowercase()).collect();
        let mut excl_names = Vec::new();
        let mut excl_terms = Vec::new();
        for (nm, tr) in instr_names_all.into_iter().zip(instr_terms_all) {
            if !exog_set.contains(&nm.to_ascii_lowercase()) {
                excl_names.push(nm);
                excl_terms.push(tr);
            }
        }

        // Exact check over all expanded design terms.
        let mut check_cols = vec![depvar_col];
        for t in endog_terms
            .iter()
            .chain(exog_terms.iter())
            .chain(excl_terms.iter())
        {
            iv_collect_term_cols(t, &mut check_cols);
        }
        for &c in &check_cols {
            iv_ensure_numeric(dataset, c, "variable")?;
        }

        let mut sample_mask = vec![false; dataset.rows.len()];
        let mut est_rows = Vec::new();
        let mut y = Vec::new();
        let mut y_endog = Vec::new();
        let mut x1_nc = Vec::new();
        let mut x2 = Vec::new();
        let mut clusters = cluster_col.map(|_| Vec::new());

        for (i, row) in dataset.rows.iter().enumerate() {
            if !base_mask.get(i).copied().unwrap_or(false) {
                continue;
            }
            let Some(yi) = row.get(depvar_col).and_then(Cell::as_number) else {
                continue;
            };
            let cl_val = if let Some(cc) = cluster_col {
                match row.get(cc).and_then(iv_cluster_key) {
                    Some(k) => Some(k),
                    None => continue,
                }
            } else {
                None
            };
            let Some(yr): Option<Vec<f64>> = endog_terms.iter().map(|t| t.eval(row)).collect()
            else {
                continue;
            };
            let Some(x1r): Option<Vec<f64>> = exog_terms.iter().map(|t| t.eval(row)).collect()
            else {
                continue;
            };
            let Some(x2r): Option<Vec<f64>> = excl_terms.iter().map(|t| t.eval(row)).collect()
            else {
                continue;
            };
            sample_mask[i] = true;
            est_rows.push(i);
            y.push(yi);
            y_endog.push(yr);
            x1_nc.push(x1r);
            x2.push(x2r);
            if let (Some(cv), Some(k)) = (clusters.as_mut(), cl_val) {
                cv.push(k);
            }
        }

        if est_rows.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }

        Ok(Self {
            est_rows,
            sample_mask,
            depvar_col,
            depvar_name,
            y,
            endog_names,
            endog_terms,
            exog_names,
            exog_terms,
            excl_names,
            y_endog,
            x1_nc,
            x2,
            clusters,
        })
    }


    /// Drop included exogenous regressors, collinear endogenous regressors, and excluded
    /// instruments that are collinear with the constant and earlier columns (Stata drops these
    /// instead of failing). Returns the names that were dropped.
    fn prune_collinear(&mut self, noconstant: bool) -> Vec<String> {
        let n = self.est_rows.len();
        let mut basis: Vec<Vec<f64>> = Vec::new();
        // Centered squared-norm tolerance (~1e-13, Stata invsym()-grade) and constant-spread
        // tolerance (1e-24, sigma/mu <= 1e-12) so shifted variables (e.g. 1e6 + i) and
        // quadratic year trends (year^2 for 1985..2000) are preserved rather than dropped.
        let tol = 1e-13;
        let const_tol = 1e-24;
        let try_add = |col: Vec<f64>, basis: &mut Vec<Vec<f64>>| -> bool {
            let raw_norm2: f64 = col.iter().map(|v| v * v).sum();
            if !raw_norm2.is_finite() || raw_norm2 <= 0.0 {
                return false;
            }
            let mut r = col;
            let ref_norm2 = if !noconstant {
                let mean = r.iter().sum::<f64>() / (n as f64);
                for v in r.iter_mut() {
                    *v -= mean;
                }
                let centered_norm2: f64 = r.iter().map(|v| v * v).sum();
                if !centered_norm2.is_finite() || centered_norm2 <= const_tol * raw_norm2 {
                    return false;
                }
                centered_norm2
            } else {
                raw_norm2
            };
            // Two Gram-Schmidt passes ("twice is enough") keep the basis orthogonal to working
            // precision even for badly scaled columns.
            for _pass in 0..2 {
                for b in basis.iter() {
                    let dot: f64 = r.iter().zip(b).map(|(x, y)| x * y).sum();
                    for (ri, bi) in r.iter_mut().zip(b) {
                        *ri -= dot * bi;
                    }
                }
            }
            let rn2: f64 = r.iter().map(|v| v * v).sum();
            if !rn2.is_finite() || rn2 <= tol * ref_norm2 {
                return false;
            }
            let s = rn2.sqrt();
            for v in r.iter_mut() {
                *v /= s;
            }
            basis.push(r);
            true
        };
        if !noconstant {
            let c = vec![1.0 / (n as f64).sqrt(); n];
            basis.push(c);
        }
        let mut dropped = Vec::new();
        let k1 = self.x1_nc.first().map_or(0, |r| r.len());
        debug_assert_eq!(self.exog_terms.len(), k1, "exog_terms must align with x1_nc columns");
        let ke = self.y_endog.first().map_or(0, |r| r.len());
        debug_assert_eq!(self.endog_terms.len(), ke, "endog_terms must align with y_endog columns");
        let k2 = self.x2.first().map_or(0, |r| r.len());

        let mut keep1 = vec![true; k1];
        for j in 0..k1 {
            let col: Vec<f64> = self.x1_nc.iter().map(|r| r[j]).collect();
            if !try_add(col, &mut basis) {
                keep1[j] = false;
                if let Some(nm) = self.exog_names.get(j) {
                    dropped.push(nm.clone());
                }
            }
        }

        // Check endogenous regressors against [_cons, kept x1_nc, earlier y_endog] using a
        // cloned basis so excluded instruments are not tested against endogenous columns.
        let mut endog_basis = basis.clone();
        let mut keep_e = vec![true; ke];
        for j in 0..ke {
            let col: Vec<f64> = self.y_endog.iter().map(|r| r[j]).collect();
            if !try_add(col, &mut endog_basis) {
                keep_e[j] = false;
                if let Some(nm) = self.endog_names.get(j) {
                    dropped.push(nm.clone());
                }
            }
        }

        let mut keep2 = vec![true; k2];
        for j in 0..k2 {
            let col: Vec<f64> = self.x2.iter().map(|r| r[j]).collect();
            if !try_add(col, &mut basis) {
                keep2[j] = false;
                if let Some(nm) = self.excl_names.get(j) {
                    dropped.push(nm.clone());
                }
            }
        }
        if keep1.iter().all(|&k| k) && keep_e.iter().all(|&k| k) && keep2.iter().all(|&k| k) {
            return dropped;
        }
        let filter = |rows: &mut Vec<Vec<f64>>, keep: &[bool]| {
            for r in rows.iter_mut() {
                let mut idx = 0;
                r.retain(|_| {
                    let k = keep[idx];
                    idx += 1;
                    k
                });
            }
        };
        filter(&mut self.x1_nc, &keep1);
        filter(&mut self.y_endog, &keep_e);
        filter(&mut self.x2, &keep2);
        let retain_vec = |v: &mut Vec<String>, keep: &[bool]| {
            let mut idx = 0;
            v.retain(|_| {
                let k = keep.get(idx).copied().unwrap_or(true);
                idx += 1;
                k
            });
        };
        retain_vec(&mut self.exog_names, &keep1);
        retain_vec(&mut self.endog_names, &keep_e);
        retain_vec(&mut self.excl_names, &keep2);
        let retain_terms = |v: &mut Vec<DesignTerm>, keep: &[bool]| {
            let mut idx = 0;
            v.retain(|_| {
                let k = keep.get(idx).copied().unwrap_or(true);
                idx += 1;
                k
            });
        };
        retain_terms(&mut self.exog_terms, &keep1);
        retain_terms(&mut self.endog_terms, &keep_e);
        dropped
    }

    fn prune_and_validate(&mut self, noconstant: bool, quiet: bool) -> Result<(), String> {
        let dropped = self.prune_collinear(noconstant);
        if !quiet {
            for nm in &dropped {
                println!("note: {nm} omitted because of collinearity.");
            }
        }
        let p = self.endog_names.len();
        if p == 0 {
            return Err(rc_err(
                498,
                "all endogenous variables are collinear with exogenous variables",
            ));
        }
        if self.excl_names.len() < p {
            return Err(rc_err(481, "equation not identified; must have at least as many instruments not in the regression as there are instrumented variables"));
        }
        Ok(())
    }

    fn x_mat(&self, noconstant: bool) -> Vec<Vec<f64>> {
        self.y_endog
            .iter()
            .zip(self.x1_nc.iter())
            .map(|(yr, x1r)| {
                let mut row = Vec::with_capacity(yr.len() + x1r.len() + usize::from(!noconstant));
                row.extend_from_slice(yr);
                row.extend_from_slice(x1r);
                if !noconstant {
                    row.push(1.0);
                }
                row
            })
            .collect()
    }

    fn x1_mat(&self, noconstant: bool) -> Vec<Vec<f64>> {
        self.x1_nc
            .iter()
            .map(|x1r| {
                let mut row = Vec::with_capacity(x1r.len() + usize::from(!noconstant));
                row.extend_from_slice(x1r);
                if !noconstant {
                    row.push(1.0);
                }
                row
            })
            .collect()
    }

    fn z_mat(&self, noconstant: bool) -> Vec<Vec<f64>> {
        self.x1_nc
            .iter()
            .zip(self.x2.iter())
            .map(|(x1r, x2r)| {
                let mut row =
                    Vec::with_capacity(x1r.len() + x2r.len() + usize::from(!noconstant));
                row.extend_from_slice(x1r);
                row.extend_from_slice(x2r);
                if !noconstant {
                    row.push(1.0);
                }
                row
            })
            .collect()
    }

    fn x_names_no_cons(&self) -> Vec<String> {
        let mut names = self.endog_names.clone();
        names.extend(self.exog_names.clone());
        names
    }

    fn x_terms(&self) -> Vec<DesignTerm> {
        let mut terms = self.endog_terms.clone();
        terms.extend(self.exog_terms.clone());
        terms
    }

    fn insts_names_no_cons(&self) -> Vec<String> {
        let mut names = self.exog_names.clone();
        names.extend(self.excl_names.clone());
        names
    }
}

// ---------------------------------------------------------------------------
// Clean Stata-style coefficient table printer (single-level factor inline)
// ---------------------------------------------------------------------------

#[allow(clippy::too_many_arguments)]
fn iv_print_coef_rows(
    dataset: Option<&Dataset>,
    depvar: &str,
    names: &[String],
    coefs: &[f64],
    ses: &[f64],
    t_df: Option<f64>,
    level: f64,
    vce_banner: Option<&str>,
    delta_method: bool,
    first_col_title: &str,
    trailing_rows: &[IvExtraRow],
) {
    let n = names.len().min(coefs.len()).min(ses.len());
    let stat = if t_df.is_some() { "t" } else { "z" };
    let level_txt = coef_table::fmt_level(level);
    let alpha = 1.0 - level / 100.0;
    let crit = match t_df {
        Some(df) => t_inv_two_sided(alpha, df),
        None => normal_inv_cdf(1.0 - alpha / 2.0),
    };
    let pcol = format!("P>|{stat}|");
    let ci_head = format!("[{level_txt}% conf. interval]");

    // Count non-base levels per factor variable so single-level factors stay inline (e.g. `1.sphone`).
    let mut factor_counts: HashMap<String, usize> = HashMap::new();
    for raw in names.iter().take(n) {
        if let Some((lvl, vname)) = raw.split_once('.') {
            if !raw.contains('#') && !raw.contains('(') && !raw.contains(':') && lvl.parse::<f64>().is_ok() {
                *factor_counts.entry(vname.to_string()).or_insert(0) += 1;
            }
        }
    }

    println!("{}", "-".repeat(78));
    if delta_method {
        println!(
            "{:>12}   {:>11} {:>10} {:>7} {:>8}     ",
            "", "", "Delta-method", "", ""
        );
    } else if let Some(banner) = vce_banner {
        println!(
            "{:>12}   {:>11} {:>10}",
            "", "", banner
        );
    }
    let sep = " ";
    println!(
        "{depvar:>12} {sep} {:>11} {:>10} {stat:>7} {:>8}     {ci_head}",
        first_col_title,
        if vce_banner.is_some() { "std. err." } else { "Std. err." },
        pcol
    );
    println!("{}", "-".repeat(78));

    let mut last_factor_var = String::new();
    for (i, raw_name) in names.iter().enumerate().take(n) {
        let mut display_name = raw_name.clone();
        if let Some((lvl_part, vname)) = raw_name.split_once('.') {
            let is_simple_num = !raw_name.contains('#')
                && !raw_name.contains('(')
                && !raw_name.contains(':')
                && lvl_part.parse::<f64>().is_ok();
            if is_simple_num && factor_counts.get(vname).copied().unwrap_or(0) >= 2 {
                if vname != last_factor_var {
                    if delta_method && i > 0 {
                        println!();
                    }
                    println!("{vname:>12} {sep}");
                    last_factor_var = vname.to_string();
                }
                display_name = coef_table::lookup_value_label(dataset, vname, lvl_part)
                    .unwrap_or_else(|| lvl_part.to_string());
            } else {
                last_factor_var.clear();
            }
        } else {
            last_factor_var.clear();
        }

        let b = coefs[i];
        let se = ses[i];
        let s = if se > 0.0 && se.is_finite() {
            b / se
        } else {
            f64::NAN
        };
        let p = if s.is_finite() {
            match t_df {
                Some(df) => t_two_sided_p(s.abs(), df),
                None => 2.0 * (1.0 - normal_cdf(s.abs())),
            }
        } else {
            f64::NAN
        };
        let lo = b - crit * se;
        let hi = b + crit * se;
        let s_str = if s.is_finite() {
            format!("{s:.2}")
        } else {
            ".".to_string()
        };
        let p_str = if p.is_finite() {
            format!("{p:.3}")
        } else {
            ".".to_string()
        };
        println!(
            "{display_name:>12} {sep} {:>11} {:>10} {s_str:>7} {p_str:>8} {:>11} {:>11}",
            coef_table::fmt_g(b, 9),
            coef_table::fmt_g(se, 9),
            coef_table::fmt_g(lo, 9),
            coef_table::fmt_g(hi, 9)
        );
    }

    if !trailing_rows.is_empty() {
        println!("{}", "-".repeat(78));
        for row in trailing_rows {
            if let Some(ref pre) = row.prefix_line {
                println!("{pre:>12} {sep}");
            }
            println!(
                "{:>12} {sep} {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                row.label,
                coef_table::fmt_g(row.est, 9),
                coef_table::fmt_g(row.se, 9),
                "",
                "",
                coef_table::fmt_g(row.ci_lo, 9),
                coef_table::fmt_g(row.ci_hi, 9)
            );
        }
    }
    println!("{}", "-".repeat(78));
}

struct IvExtraRow {
    prefix_line: Option<String>,
    label: String,
    est: f64,
    se: f64,
    ci_lo: f64,
    ci_hi: f64,
}

// ---------------------------------------------------------------------------
// Stock & Yogo (2005) critical values (verified published values)
// ---------------------------------------------------------------------------

struct StockYogoCrit {
    rel_bias_5_10_20_30: [f64; 4],
    tsls_size_10_15_20_25: [f64; 4],
    liml_size_10_15_20_25: [f64; 4],
}

// `6.28` is a published Stock-Yogo critical value, not an approximation of 2π.
#[allow(clippy::approx_constant)]
fn iv_stock_yogo_crit(n_endog: usize, n_excl: usize) -> Option<StockYogoCrit> {
    match (n_endog, n_excl) {
        (1, 4) => Some(StockYogoCrit {
            rel_bias_5_10_20_30: [16.85, 10.27, 6.71, 5.34],
            tsls_size_10_15_20_25: [24.58, 13.96, 10.26, 8.31],
            liml_size_10_15_20_25: [5.44, 3.87, 3.30, 2.98],
        }),
        (2, 4) => Some(StockYogoCrit {
            rel_bias_5_10_20_30: [11.04, 7.56, 5.57, 4.73],
            tsls_size_10_15_20_25: [16.87, 9.93, 7.54, 6.28],
            liml_size_10_15_20_25: [4.72, 3.39, 2.99, 2.79],
        }),
        _ => None,
    }
}

// ---------------------------------------------------------------------------
// GMM helper
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
enum IvWeightType {
    Unadjusted,
    Robust,
    Cluster(String),
}

fn iv_parse_wmatrix(raw: &str) -> Result<IvWeightType, String> {
    let (head, tail) = split_word(raw.trim());
    let h = head.trim_end_matches(',').to_ascii_lowercase();
    match h.as_str() {
        "unadjusted" | "ols" | "homoskedastic" => Ok(IvWeightType::Unadjusted),
        "robust" | "r" => Ok(IvWeightType::Robust),
        "cluster" | "cl" => {
            let cv = tail.trim().trim_start_matches(',').trim();
            if cv.is_empty() {
                return Err(rc_err(198, "wmatrix(cluster) requires a cluster variable"));
            }
            Ok(IvWeightType::Cluster(cv.to_string()))
        }
        other => Err(rc_err(198, format!("ivregress wmatrix({other}) is not implemented"))),
    }
}

fn iv_moment_cov(
    z: &[Vec<f64>],
    resid: &[f64],
    wtype: &IvWeightType,
    clusters: Option<&[String]>,
    center: bool,
) -> Result<(Vec<Vec<f64>>, Option<usize>), String> {
    let n = z.len();
    let kz = if n == 0 { 0 } else { z[0].len() };
    let nf = n as f64;
    match wtype {
        IvWeightType::Unadjusted => {
            let s2: f64 = resid.iter().map(|r| r * r).sum::<f64>() / nf;
            let mut ztz = iv_xtx(z);
            let scale = s2 / nf;
            for row in &mut ztz {
                for v in row {
                    *v *= scale;
                }
            }
            Ok((ztz, None))
        }
        IvWeightType::Robust => {
            let mut s = vec![vec![0.0; kz]; kz];
            let mean_zu = if center {
                let mut m = vec![0.0; kz];
                for (zr, &r) in z.iter().zip(resid.iter()) {
                    for j in 0..kz {
                        m[j] += zr[j] * r;
                    }
                }
                for v in &mut m {
                    *v /= nf;
                }
                Some(m)
            } else {
                None
            };
            for (zr, &r) in z.iter().zip(resid.iter()) {
                for i in 0..kz {
                    let gi = zr[i] * r - mean_zu.as_ref().map_or(0.0, |m| m[i]);
                    for j in i..kz {
                        let gj = zr[j] * r - mean_zu.as_ref().map_or(0.0, |m| m[j]);
                        s[i][j] += gi * gj;
                    }
                }
            }
            symmetrize_from_upper(&mut s);
            for row in &mut s {
                for cell in row {
                    *cell /= nf;
                }
            }
            Ok((s, None))
        }
        IvWeightType::Cluster(_) => {
            let cl = clusters
                .ok_or_else(|| rc_err(198, "cluster variable missing for GMM weight matrix"))?;
            let (s, g) = iv_cluster_meat_n(z, resid, cl);
            Ok((s, Some(g)))
        }
    }
}

fn iv_fit_kclass(
    x: &[Vec<f64>],
    z: &[Vec<f64>],
    y: &[f64],
    kappa: f64,
) -> KclassFit {
    let k = if x.is_empty() { 0 } else { x[0].len() };
    let ztz = iv_xtx(z);
    let ztz_inv = invert_matrix(&ztz)?;
    let xtz = iv_xtw(x, z);
    let zty = iv_xty(z, y);
    let xpzx = iv_matmul(&xtz, &iv_matmul(&ztz_inv, &iv_transpose(&xtz)));
    let xpzy = iv_matvec(&xtz, &iv_matvec(&ztz_inv, &zty));

    let (q_xx, q_xy) = if (kappa - 1.0).abs() < 1e-14 {
        (xpzx, xpzy)
    } else {
        let xtx = iv_xtx(x);
        let xty = iv_xty(x, y);
        let mut qxx = vec![vec![0.0; k]; k];
        let mut qxy = vec![0.0; k];
        for i in 0..k {
            qxy[i] = (1.0 - kappa) * xty[i] + kappa * xpzy[i];
            for j in 0..k {
                qxx[i][j] = (1.0 - kappa) * xtx[i][j] + kappa * xpzx[i][j];
            }
        }
        (qxx, qxy)
    };
    let bread = invert_matrix(&q_xx)?;
    let beta = iv_matvec(&bread, &q_xy);
    let resid: Vec<f64> = x
        .iter()
        .zip(y.iter())
        .map(|(xr, &yi)| yi - iv_dot(xr, &beta))
        .collect();
    Ok((beta, resid, bread))
}

fn iv_invert_scaled(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    let p = a.len();
    if p == 0 {
        return Ok(Vec::new());
    }
    let d: Vec<f64> = (0..p)
        .map(|i| {
            let v = a[i][i].abs().sqrt();
            if v > 1e-15 && v.is_finite() { v } else { 1.0 }
        })
        .collect();
    let mut scaled = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            scaled[i][j] = a[i][j] / (d[i] * d[j]);
        }
    }
    let inv_s = invert_matrix(&scaled)?;
    let mut inv = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            inv[i][j] = inv_s[i][j] / (d[i] * d[j]);
        }
    }
    Ok(inv)
}

fn iv_fit_gmm_with_w(
    x: &[Vec<f64>],
    z: &[Vec<f64>],
    y: &[f64],
    w_mat: &[Vec<f64>],
) -> GmmWFit {
    let n = x.len() as f64;
    let xtz = iv_xtw(x, z);
    let ztx = iv_transpose(&xtz);
    let zty = iv_xty(z, y);
    let xtzw = iv_matmul(&xtz, w_mat);
    let mid = iv_matmul(&xtzw, &ztx);
    let m_inv = iv_invert_scaled(&mid)?;
    let rhs = iv_matvec(&xtzw, &zty);
    let beta = iv_matvec(&m_inv, &rhs);
    let resid: Vec<f64> = x
        .iter()
        .zip(y.iter())
        .map(|(xr, &yi)| yi - iv_dot(xr, &beta))
        .collect();
    let ztu = iv_xty(z, &resid);
    let g_bar: Vec<f64> = ztu.iter().map(|&v| v / n).collect();
    let j_stat = n * iv_dot(&g_bar, &iv_matvec(w_mat, &g_bar));
    Ok((beta, resid, m_inv, j_stat))
}

// ---------------------------------------------------------------------------
// ivtobit MLE helpers (exact analytic gradient for p = 1)
// ---------------------------------------------------------------------------

struct IvtobitData<'a> {
    y1: &'a [f64],
    y2: &'a [f64],
    z: &'a [Vec<f64>], // [y2, x1, _cons]
    x: &'a [Vec<f64>], // [x1, x2, _cons]
    ll: Option<f64>,
    ul: Option<f64>,
}

/// Evaluate log-likelihood and exact analytic gradient for 1-endogenous-regressor `ivtobit`.
/// Parameter layout: `[delta (kz), pi (kx), alpha (1), lns_c (1), lns_v (1)]`.
fn ivtobit_ll_grad_p1(
    d: &IvtobitData<'_>,
    th: &[f64],
    compute_scores: bool,
) -> (f64, Vec<f64>, Option<Vec<Vec<f64>>>) {
    let n = d.y1.len();
    let kz = d.z[0].len();
    let kx = d.x[0].len();
    let npar = kz + kx + 3;
    let delta = &th[..kz];
    let pi = &th[kz..kz + kx];
    let alpha = th[kz + kx];
    let lns_c = th[kz + kx + 1];
    let lns_v = th[kz + kx + 2];
    let s_c = lns_c.exp();
    let s_v = lns_v.exp();
    let inv_sc = 1.0 / s_c;
    let inv_sv = 1.0 / s_v;
    let inv_sv2 = inv_sv * inv_sv;

    let mut ll = 0.0;
    let mut grad = vec![0.0; npar];
    let mut scores = if compute_scores {
        Some(Vec::with_capacity(n))
    } else {
        None
    };

    for i in 0..n {
        let yi = d.y1[i];
        let y2i = d.y2[i];
        let zi = &d.z[i];
        let xi = &d.x[i];

        let v = y2i - iv_dot(xi, pi);
        let m = iv_dot(zi, delta) + alpha * v;

        let zv = v * inv_sv;
        let ll_v = -0.5 * IV_LN_2PI - lns_v - 0.5 * zv * zv;
        let dll_v_dv = -v * inv_sv2;
        let dll_v_dlnsv = -1.0 + zv * zv;

        let (ll_u, dll_u_dm, dll_u_dlnsc) = if let Some(a) = d.ll.filter(|&a| yi <= a) {
            let w = (a - m) * inv_sc;
            let lam = iv_inv_mills(w);
            (ln_normal_cdf(w), -lam * inv_sc, -lam * w)
        } else if let Some(b) = d.ul.filter(|&b| yi >= b) {
            let w = (m - b) * inv_sc;
            let lam = iv_inv_mills(w);
            (ln_normal_cdf(w), lam * inv_sc, -lam * w)
        } else {
            let e = (yi - m) * inv_sc;
            (-0.5 * IV_LN_2PI - lns_c - 0.5 * e * e, e * inv_sc, -1.0 + e * e)
        };

        ll += ll_u + ll_v;

        let pi_fac = -dll_u_dm * alpha - dll_v_dv;
        if let Some(sc_mat) = scores.as_mut() {
            let mut gi = Vec::with_capacity(npar);
            for &zij in zi {
                gi.push(dll_u_dm * zij);
            }
            for &xij in xi {
                gi.push(pi_fac * xij);
            }
            gi.push(dll_u_dm * v);
            gi.push(dll_u_dlnsc);
            gi.push(dll_v_dlnsv);
            for j in 0..npar {
                grad[j] += gi[j];
            }
            sc_mat.push(gi);
        } else {
            for j in 0..kz {
                grad[j] += dll_u_dm * zi[j];
            }
            for j in 0..kx {
                grad[kz + j] += pi_fac * xi[j];
            }
            grad[kz + kx] += dll_u_dm * v;
            grad[kz + kx + 1] += dll_u_dlnsc;
            grad[kz + kx + 2] += dll_v_dlnsv;
        }
    }

    (ll, grad, scores)
}

fn ivtobit_hessian_p1(d: &IvtobitData<'_>, th: &[f64]) -> Vec<Vec<f64>> {
    let p = th.len();
    let mut h = vec![vec![0.0; p]; p];
    let mut tp = th.to_vec();
    let mut tm = th.to_vec();
    for j in 0..p {
        let step = 1e-5 * th[j].abs().max(1.0);
        tp[j] = th[j] + step;
        tm[j] = th[j] - step;
        let (_, gp, _) = ivtobit_ll_grad_p1(d, &tp, false);
        let (_, gm, _) = ivtobit_ll_grad_p1(d, &tm, false);
        tp[j] = th[j];
        tm[j] = th[j];
        let inv_2h = 0.5 / step;
        for i in 0..p {
            h[i][j] = (gp[i] - gm[i]) * inv_2h;
        }
    }
    // Symmetrize
    symmetrize_average(&mut h);
    h
}

/// Maximize `ivtobit` MLE via safeguarded Newton-Raphson with exact analytic gradient
/// and central-difference Hessian of the gradient.
fn ivtobit_fit_mle_p1(
    d: &IvtobitData<'_>,
    th_init: Vec<f64>,
    max_iter: usize,
    log: bool,
) -> IvtobitFit {
    let p = th_init.len();
    let mut th = th_init;
    let (mut ll, mut grad, _) = ivtobit_ll_grad_p1(d, &th, false);
    if log {
        println!("Iteration 0:   Log likelihood = {}", coef_table::fmt_g(ll, 10));
    }

    let mut converged = false;
    let mut iters = 0usize;

    for iter in 1..=max_iter {
        let gnorm = grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max);
        if gnorm < 1e-9 {
            converged = true;
            break;
        }
        let h = ivtobit_hessian_p1(d, &th);
        let mut neg_h = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                neg_h[i][j] = -h[i][j];
            }
        }
        // Try pure Newton; fall back to damped Levenberg-Marquardt if needed.
        let mut step_vec = None;
        let mut lambda = 0.0_f64;
        for _ in 0..12 {
            let mut m = neg_h.clone();
            if lambda > 0.0 {
                for (i, row) in m.iter_mut().enumerate() {
                    row[i] += lambda * row[i].abs().max(1.0);
                }
            }
            if let Ok(s) = solve_linear_system(&m, &grad) {
                let dir_deriv = iv_dot(&grad, &s);
                if dir_deriv > 0.0 && s.iter().all(|v| v.is_finite()) {
                    step_vec = Some(s);
                    break;
                }
            }
            lambda = if lambda == 0.0 { 1e-4 } else { lambda * 10.0 };
        }
        let Some(s) = step_vec else {
            // Gradient ascent fallback.
            let scale = 1.0 / (gnorm.max(1.0));
            let s_g: Vec<f64> = grad.iter().map(|&g| g * scale).collect();
            let mut alpha = 1.0;
            let mut improved = false;
            while alpha > 1e-10 {
                let cand: Vec<f64> = th.iter().zip(s_g.iter()).map(|(&a, &b)| a + alpha * b).collect();
                let (cll, cg, _) = ivtobit_ll_grad_p1(d, &cand, false);
                if cll.is_finite() && cll > ll {
                    th = cand;
                    ll = cll;
                    grad = cg;
                    improved = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !improved {
                break;
            }
            iters = iter;
            if log {
                println!("Iteration {iter}:   Log likelihood = {}", coef_table::fmt_g(ll, 10));
            }
            continue;
        };

        let mut alpha = 1.0_f64;
        let mut accepted = false;
        let old_ll = ll;
        while alpha > 1e-10 {
            let cand: Vec<f64> = th.iter().zip(s.iter()).map(|(&a, &b)| a + alpha * b).collect();
            let (cll, cg, _) = ivtobit_ll_grad_p1(d, &cand, false);
            if cll.is_finite() && cll >= old_ll - 1e-12 * old_ll.abs().max(1.0) {
                th = cand;
                ll = cll;
                grad = cg;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        iters = iter;
        if log {
            println!("Iteration {iter}:   Log likelihood = {}", coef_table::fmt_g(ll, 10));
        }
        if !accepted {
            break;
        }
        let max_step = s.iter().map(|v| (alpha * v).abs()).fold(0.0_f64, f64::max);
        let rel_ll = (ll - old_ll).abs() / old_ll.abs().max(1.0);
        let new_gnorm = grad.iter().map(|g| g.abs()).fold(0.0_f64, f64::max);
        if new_gnorm < 1e-8 || (max_step < 1e-9 && rel_ll < 1e-12) {
            converged = true;
            break;
        }
    }

    let h_final = ivtobit_hessian_p1(d, &th);
    let mut neg_h = vec![vec![0.0; p]; p];
    for i in 0..p {
        for j in 0..p {
            neg_h[i][j] = -h_final[i][j];
        }
    }
    let v_oim = invert_matrix(&neg_h)?;
    Ok((th, ll, v_oim, iters, converged))
}

/// Evaluate `Pr(a < y < b | z, v)` using conditional variance `s_c^2`.
fn ivtobit_pr_interval(m: f64, s_c: f64, a: Option<f64>, b: Option<f64>) -> f64 {
    let hi = match b {
        Some(bv) => normal_cdf((bv - m) / s_c),
        None => 1.0,
    };
    let lo = match a {
        Some(av) => normal_cdf((av - m) / s_c),
        None => 0.0,
    };
    (hi - lo).clamp(0.0, 1.0)
}

fn ivtobit_pr_deriv_m(m: f64, s_c: f64, a: Option<f64>, b: Option<f64>) -> f64 {
    let pa = match a {
        Some(av) => iv_normal_pdf((av - m) / s_c),
        None => 0.0,
    };
    let pb = match b {
        Some(bv) => iv_normal_pdf((bv - m) / s_c),
        None => 0.0,
    };
    (pa - pb) / s_c
}

fn ivtobit_compute_ames_p1(
    y2: &[f64],
    z: &[Vec<f64>],
    x: &[Vec<f64>],
    th: &[f64],
    a: Option<f64>,
    b: Option<f64>,
    effect_specs: &[IvMarginEffect],
) -> Vec<f64> {
    let n = y2.len();
    let kz = z[0].len();
    let kx = x[0].len();
    let delta = &th[..kz];
    let pi = &th[kz..kz + kx];
    let alpha = th[kz + kx];
    let s_c = th[kz + kx + 1].exp();

    let mut m_vec = Vec::with_capacity(n);
    for i in 0..n {
        let v = y2[i] - iv_dot(&x[i], pi);
        m_vec.push(iv_dot(&z[i], delta) + alpha * v);
    }

    let nf = n as f64;
    let mut out = Vec::with_capacity(effect_specs.len());
    for eff in effect_specs {
        match eff {
            IvMarginEffect::Continuous { coef_idx } => {
                let dj = delta[*coef_idx];
                let sum: f64 = m_vec
                    .iter()
                    .map(|&mi| ivtobit_pr_deriv_m(mi, s_c, a, b) * dj)
                    .sum();
                out.push(sum / nf);
            }
            IvMarginEffect::Discrete {
                target_idx,
                group_idxs,
            } => {
                let d_target = delta[*target_idx];
                let mut sum = 0.0;
                for (i, &mi) in m_vec.iter().enumerate() {
                    let mut m_base = mi;
                    for &gj in group_idxs {
                        m_base -= delta[gj] * z[i][gj];
                    }
                    let m_one = m_base + d_target;
                    sum += ivtobit_pr_interval(m_one, s_c, a, b)
                        - ivtobit_pr_interval(m_base, s_c, a, b);
                }
                out.push(sum / nf);
            }
        }
    }
    out
}

enum IvMarginEffect {
    Continuous {
        coef_idx: usize,
    },
    Discrete {
        target_idx: usize,
        group_idxs: Vec<usize>,
    },
}

fn iv_parse_bound_token(s: &str) -> Result<Option<f64>, String> {
    let t = s.trim();
    if t.is_empty() || t == "." {
        return Ok(None);
    }
    let v = t
        .parse::<f64>()
        .map_err(|_| rc_err(198, format!("invalid probability bound: {t}")))?;
    Ok(Some(v))
}

fn iv_cell_str(cell: &Cell) -> Option<&str> {
    match cell {
        Cell::String(s) => Some(s.as_str()),
        _ => None,
    }
}

fn iv_store_e_matrix(this: &mut Interpreter, name: &str, m: StataMatrix) {
    this.e_matrices.insert(name.to_string(), m.clone());
    if let Some(staged) = this.staged_e_matrices.as_mut() {
        staged.insert(name.to_string(), m);
    }
}

// ---------------------------------------------------------------------------
// Interpreter methods
// ---------------------------------------------------------------------------

impl Interpreter {
    /// Stata 19 `ivregress` (`2sls`, `liml`, `gmm`).
    pub(super) fn exec_ivregress_v2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (est_word, after_est) = split_word(rest.trim());
        let estimator = est_word.to_ascii_lowercase();
        if !matches!(estimator.as_str(), "2sls" | "liml" | "gmm") {
            return Err(rc_err(
                198,
                format!("ivregress estimator '{est_word}' is not implemented (use 2sls, liml, or gmm)"),
            ));
        }

        let (main_raw, options) = split_comma(after_est.trim());
        let mut opts = ParsedOptions::parse("ivregress", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let small = opts.flag(&["small"]);
        let center = opts.flag(&["center"]);
        let igmm = opts.flag(&["igmm"]);
        let _first = opts.flag(&["first"]);
        let wmatrix_raw = opts.value(&["wmatrix", "wmat", "wm"]).map(|s| s.to_string());
        let vce_opt = opts.parse_vce(VcePolicy::OLS)?;
        if let Some(lvl_s) = opts.value(&["level", "l"]) {
            if let Ok(lvl) = lvl_s.trim().parse::<f64>() {
                if (10.0..100.0).contains(&lvl) {
                    self.level = lvl;
                }
            }
        }
        opts.finish()?;

        let (main_no_w, weight_clause) = split_weight_clause(main_raw)?;
        let (main_spec, qualifiers) = split_qualifiers(&main_no_w)?;
        let spec = iv_parse_spec("ivregress", &main_spec)?;

        let wtype = match estimator.as_str() {
            "gmm" => match wmatrix_raw {
                Some(ref raw) => iv_parse_wmatrix(raw)?,
                None => match &vce_opt {
                    Some(VceMode::Ols) | Some(VceMode::Oim) => IvWeightType::Unadjusted,
                    Some(VceMode::Cluster(cv)) => IvWeightType::Cluster(cv.clone()),
                    _ => IvWeightType::Robust,
                },
            },
            _ => {
                if wmatrix_raw.is_some() {
                    return Err(rc_err(198, "wmatrix() option allowed only with gmm"));
                }
                IvWeightType::Unadjusted
            }
        };

        let vce = match vce_opt {
            Some(v) => v,
            None => match (&estimator[..], &wtype) {
                ("gmm", IvWeightType::Robust) => VceMode::Robust,
                ("gmm", IvWeightType::Cluster(cv)) => VceMode::Cluster(cv.clone()),
                _ => VceMode::Ols,
            },
        };

        let cluster_var = match (&vce, &wtype) {
            (VceMode::Cluster(cv), _) => Some(cv.as_str()),
            (_, IvWeightType::Cluster(cv)) => Some(cv.as_str()),
            _ => None,
        };

        let (mut design, mut x_mat, mut x1_mat, mut z_mat, w_opt_vec) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mut base_mask = self.selected_mask(dataset, &qualifiers)?;
            let w_col = match &weight_clause {
                Some((_, wvar)) => {
                    let wc = dataset.column_index(wvar)?;
                    for (ri, keep) in base_mask.iter_mut().enumerate() {
                        if *keep {
                            match dataset.rows[ri][wc].as_number() {
                                Some(v) if v.is_finite() && v > 0.0 => {}
                                _ => *keep = false,
                            }
                        }
                    }
                    Some(wc)
                }
                None => None,
            };
            let mut d = IvDesign::build(
                dataset,
                &base_mask,
                &spec.depvar,
                &spec.exog_tokens,
                &spec.endog_tokens,
                &spec.instr_tokens,
                cluster_var,
            )?;
            d.prune_and_validate(noconstant, quiet)?;
            let wv = w_col.map(|wc| {
                d.est_rows
                    .iter()
                    .map(|&r| dataset.rows[r][wc].as_number().unwrap_or(0.0))
                    .collect::<Vec<f64>>()
            });
            let xm = d.x_mat(noconstant);
            let x1m = d.x1_mat(noconstant);
            let zm = d.z_mat(noconstant);
            (d, xm, x1m, zm, wv)
        };
        if let Some(ref wv) = w_opt_vec {
            for i in 0..design.est_rows.len() {
                let sw = wv[i].sqrt();
                design.y[i] *= sw;
                for v in &mut x_mat[i] {
                    *v *= sw;
                }
                for v in &mut x1_mat[i] {
                    *v *= sw;
                }
                for v in &mut z_mat[i] {
                    *v *= sw;
                }
            }
        }

        let n = design.est_rows.len();
        let k = x_mat[0].len();
        let kz = z_mat[0].len();
        let c = usize::from(!noconstant);
        if n <= k || n <= kz {
            return Err(rc_err(2001, "insufficient observations"));
        }

        let tss: f64 = if noconstant {
            design.y.iter().map(|&yi| yi * yi).sum()
        } else {
            let ybar = design.y.iter().sum::<f64>() / (n as f64);
            design.y.iter().map(|&yi| (yi - ybar).powi(2)).sum()
        };

        let (beta, resid, vcov, kappa_opt, j_opt, w_opt, s_opt, n_clust) = match estimator.as_str() {
            "2sls" | "liml" => {
                let kappa = if estimator == "liml" {
                    // Build Y_tilde = [y, Y]
                    let ytilde: Vec<Vec<f64>> = design
                        .y
                        .iter()
                        .zip(design.y_endog.iter())
                        .map(|(&yi, yr)| {
                            let mut r = Vec::with_capacity(1 + yr.len());
                            r.push(yi);
                            r.extend_from_slice(yr);
                            r
                        })
                        .collect();
                    let mz_yt = iv_resid_mat(&ytilde, &z_mat)?;
                    let mx1_yt = iv_resid_mat(&ytilde, &x1_mat)?;
                    let a_mat = iv_xtw(&ytilde, &mz_yt);
                    let b_mat = iv_xtw(&ytilde, &mx1_yt);
                    iv_gen_min_eig(&b_mat, &a_mat)?
                } else {
                    1.0
                };
                let (b, u, bread) = iv_fit_kclass(&x_mat, &z_mat, &design.y, kappa)?;
                let ess: f64 = u.iter().map(|r| r * r).sum();
                let (v, ncl) = match &vce {
                    VceMode::Ols | VceMode::Oim => {
                        let s2 = ess / (if small { n - k } else { n }) as f64;
                        let mut vmat = bread.clone();
                        for row in &mut vmat {
                            for val in row {
                                *val *= s2;
                            }
                        }
                        (vmat, None)
                    }
                    VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
                        let x_hat = iv_project_mat(&x_mat, &z_mat)?;
                        let w_u2: Vec<f64> = u.iter().map(|r| r * r).collect();
                        let meat = iv_weighted_xtx(&x_hat, &w_u2);
                        let scale = if small {
                            (n as f64) / ((n - k) as f64)
                        } else {
                            1.0
                        };
                        (sandwich_matrix(&bread, &meat, scale), None)
                    }
                    VceMode::Cluster(_) => {
                        let x_hat = iv_project_mat(&x_mat, &z_mat)?;
                        let cl = design.clusters.as_deref().unwrap();
                        let (meat, g) = iv_cluster_meat(&x_hat, &u, cl);
                        let scale = if small && g > 1 {
                            (g as f64 / (g - 1) as f64) * ((n - 1) as f64 / (n - k) as f64)
                        } else {
                            1.0
                        };
                        (sandwich_matrix(&bread, &meat, scale), Some(g))
                    }
                };
                (
                    b,
                    u,
                    v,
                    if estimator == "liml" { Some(kappa) } else { None },
                    None,
                    None,
                    None,
                    ncl,
                )
            }
            "gmm" => {
                let (b0, mut u_curr, _) = iv_fit_kclass(&x_mat, &z_mat, &design.y, 1.0)?;
                let mut b_curr = b0;
                let mut w_curr = Vec::new();
                let mut m_curr = Vec::new();
                let mut j_curr = 0.0;
                let mut g_curr = None;
                let max_it = if igmm { 100 } else { 1 };
                for _ in 0..max_it {
                    let (w_inv, g_w) = iv_moment_cov(
                        &z_mat,
                        &u_curr,
                        &wtype,
                        design.clusters.as_deref(),
                        center,
                    )?;
                    g_curr = g_w;
                    let w_mat = iv_invert_scaled(&w_inv)?;
                    let (b_new, u_new, m_inv, j_new) =
                        iv_fit_gmm_with_w(&x_mat, &z_mat, &design.y, &w_mat)?;
                    let max_rel = b_new
                        .iter()
                        .zip(b_curr.iter())
                        .map(|(&nb, &ob)| (nb - ob).abs() / ob.abs().max(1.0))
                        .fold(0.0_f64, f64::max);
                    b_curr = b_new;
                    u_curr = u_new;
                    w_curr = w_mat;
                    m_curr = m_inv;
                    j_curr = j_new;
                    if !igmm || max_rel < 1e-6 {
                        break;
                    }
                }
                let s_wtype = match &vce {
                    VceMode::Ols | VceMode::Oim => wtype.clone(),
                    VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => IvWeightType::Robust,
                    VceMode::Cluster(cv) => IvWeightType::Cluster(cv.clone()),
                };
                let (s_mat, g_s) = if matches!(vce, VceMode::Ols | VceMode::Oim) {
                    (iv_invert_scaled(&w_curr)?, g_curr)
                } else {
                    iv_moment_cov(
                        &z_mat,
                        &u_curr,
                        &s_wtype,
                        design.clusters.as_deref(),
                        center,
                    )?
                };
                let nf = n as f64;
                let adj = if small { nf / ((n - k) as f64) } else { 1.0 };
                let v = if matches!(vce, VceMode::Ols | VceMode::Oim) {
                    let mut vmat = m_curr.clone();
                    for row in &mut vmat {
                        for val in row {
                            *val *= nf * adj;
                        }
                    }
                    vmat
                } else {
                    let xtz = iv_xtw(&x_mat, &z_mat);
                    let xtzw = iv_matmul(&xtz, &w_curr);
                    let meat = iv_matmul(&xtzw, &iv_matmul(&s_mat, &iv_transpose(&xtzw)));
                    sandwich_matrix(&m_curr, &meat, nf * adj)
                };
                (
                    b_curr,
                    u_curr,
                    v,
                    None,
                    Some(j_curr),
                    Some(w_curr),
                    Some(s_mat),
                    g_s.or(g_curr),
                )
            }
            _ => unreachable!(),
        };

        let ess: f64 = resid.iter().map(|r| r * r).sum();
        let mss = tss - ess;
        let r2 = if tss > 0.0 { 1.0 - ess / tss } else { f64::NAN };
        let r2_a = if n > k && tss > 0.0 {
            1.0 - (1.0 - r2) * ((n - c) as f64) / ((n - k) as f64)
        } else {
            f64::NAN
        };
        let rmse = (ess / (if small { n - k } else { n }) as f64).sqrt();
        let ses: Vec<f64> = (0..k).map(|i| vcov[i][i].max(0.0).sqrt()).collect();

        let df_m = k.saturating_sub(c);
        let non_cons_idxs: Vec<usize> = (0..df_m).collect();
        let b_nc: Vec<f64> = non_cons_idxs.iter().map(|&i| beta[i]).collect();
        let v_nc = iv_submatrix(&vcov, &non_cons_idxs);
        let chi2 = iv_quad_form_inv(&b_nc, &v_nc).unwrap_or(f64::NAN);
        let (f_stat, p_model) = if small && df_m > 0 {
            let fv = chi2 / (df_m as f64);
            (Some(fv), f_sf(fv, df_m as f64, (n - k) as f64))
        } else {
            (
                None,
                if df_m > 0 {
                    chi2_sf(chi2, df_m as f64)
                } else {
                    f64::NAN
                },
            )
        };

        let term_names_nc = design.x_names_no_cons();
        let terms_all = design.x_terms();
        let mut full_names = term_names_nc.clone();
        if !noconstant {
            full_names.push("_cons".to_string());
        }

        let vce_str = match &vce {
            VceMode::Ols | VceMode::Oim => "unadjusted",
            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => "robust",
            VceMode::Cluster(_) => "cluster",
        };
        let wmat_str = match &wtype {
            IvWeightType::Unadjusted => "unadjusted",
            IvWeightType::Robust => "robust",
            IvWeightType::Cluster(_) => "cluster",
        };

        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("ivregress".to_string()));
        extra_e.insert("estimator".to_string(), Cell::String(estimator.clone()));
        extra_e.insert(
            "cmdline".to_string(),
            Cell::String(format!("ivregress {rest}")),
        );
        extra_e.insert(
            "instd".to_string(),
            Cell::String(design.endog_names.join(" ")),
        );
        extra_e.insert(
            "exogr".to_string(),
            Cell::String(design.exog_names.join(" ")),
        );
        extra_e.insert(
            "excl_insts".to_string(),
            Cell::String(design.excl_names.join(" ")),
        );
        let insts_joined = design.insts_names_no_cons().join(" ");
        extra_e.insert("insts".to_string(), Cell::String(insts_joined.clone()));
        if let Some((wk, wvar)) = &weight_clause {
            let wt_str = match wk {
                WeightKind::AWeight => "aweight",
                WeightKind::FWeight => "fweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            extra_e.insert("wtype".to_string(), Cell::String(wt_str.to_string()));
            extra_e.insert("wexp".to_string(), Cell::String(format!("= {wvar}")));
        }
        extra_e.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        extra_e.insert("wmatrix".to_string(), Cell::String(wmat_str.to_string()));
        extra_e.insert("small".to_string(), Cell::Number(if small { 1.0 } else { 0.0 }));
        extra_e.insert(
            "noconstant".to_string(),
            Cell::Number(if noconstant { 1.0 } else { 0.0 }),
        );
        extra_e.insert("center".to_string(), Cell::Number(if center { 1.0 } else { 0.0 }));
        extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        extra_e.insert("p".to_string(), Cell::Number(p_model));
        if let Some(kp) = kappa_opt {
            extra_e.insert("kappa".to_string(), Cell::Number(kp));
        }
        if let Some(jv) = j_opt {
            extra_e.insert("J".to_string(), Cell::Number(jv));
            extra_e.insert("J_df".to_string(), Cell::Number((kz - k) as f64));
        }
        if let Some(cv) = cluster_var {
            extra_e.insert("clustvar".to_string(), Cell::String(cv.to_string()));
        }
        if !matches!(vce, VceMode::Ols | VceMode::Oim) {
            extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        }

        let fitted = FittedRegression {
            kind: ModelKind::IvRegress,
            depvar_col: design.depvar_col,
            depvar_name: design.depvar_name.clone(),
            term_names: term_names_nc,
            terms: terms_all,
            coefs: beta.clone(),
            ses: ses.clone(),
            vcov: vcov.clone(),
            noconstant,
            sample_mask: design.sample_mask.clone(),
            n_obs: n,
            df_m,
            df_r: if small { n - k } else { 0 },
            df_a: None,
            absvar: None,
            mss,
            rss: ess,
            r2,
            r2_a,
            rmse,
            f_stat,
            ll: None,
            ll_0: None,
            chi2: Some(chi2),
            r2_p: None,
            rank: k,
            vce: vce.clone(),
            n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));

        if !quiet {
            let title = match estimator.as_str() {
                "2sls" => "Instrumental-variables 2SLS regression",
                "liml" => "Instrumental-variables LIML regression",
                "gmm" => "Instrumental-variables GMM regression",
                _ => "Instrumental-variables regression",
            };
            println!(
                "{title:<52}Number of obs   = {:>10}",
                coef_table::fmt_int_commas(n)
            );
            if small {
                let lbl = format!("F({df_m}, {})", n - k);
                println!("{:<52}{lbl:<16}= {:>10.2}", "", f_stat.unwrap_or(f64::NAN));
                println!("{:<52}Prob > F        = {:>10.4}", "", p_model);
            } else {
                let lbl = format!("Wald chi2({df_m})");
                println!("{:<52}{lbl:<16}= {:>10.2}", "", chi2);
                println!("{:<52}Prob > chi2     = {:>10.4}", "", p_model);
            }
            if r2.is_finite()
                && r2 >= 0.0
                && !(estimator == "gmm" && cluster_var.is_some())
            {
                println!("{:<52}R-squared       = {:>10.4}", "", r2);
            }
            let left_wmat = if estimator == "gmm" {
                match &wtype {
                    IvWeightType::Unadjusted => "GMM weight matrix: Unadjusted".to_string(),
                    IvWeightType::Robust => "GMM weight matrix: Robust".to_string(),
                    IvWeightType::Cluster(cv) => format!("GMM weight matrix: Cluster ({cv})"),
                }
            } else {
                String::new()
            };
            println!(
                "{left_wmat:<52}Root MSE        = {:>10}",
                coef_table::fmt_g(rmse, 7)
            );
            if let (Some(cv), Some(g)) = (cluster_var, n_clust) {
                println!(
                    "{:>32}(Std. err. adjusted for {} clusters in {cv})",
                    "",
                    coef_table::fmt_int_commas(g)
                );
            }
            println!();
            let vce_banner = if !matches!(vce, VceMode::Ols | VceMode::Oim) {
                Some("Robust")
            } else {
                None
            };
            iv_print_coef_rows(
                self.dataset.as_ref(),
                &design.depvar_name,
                &full_names,
                &beta,
                &ses,
                if small { Some((n - k) as f64) } else { None },
                self.level,
                vce_banner,
                false,
                "Coefficient",
                &[],
            );
            println!("Endogenous: {}", design.endog_names.join(" "));
            println!("Exogenous: {insts_joined}");
        }

        let b_mat = iv_row_matrix(&beta, full_names.clone());
        let v_mat = iv_matrix_from_vec_vec(&vcov, full_names.clone(), full_names);
        self.store_fitted_regression(fitted);
        iv_store_e_matrix(self, "b", b_mat);
        iv_store_e_matrix(self, "V", v_mat);
        if let Some(w_m) = w_opt {
            let names = design.insts_names_no_cons();
            let mut wn = names.clone();
            if !noconstant {
                wn.push("_cons".to_string());
            }
            iv_store_e_matrix(self, "W", iv_matrix_from_vec_vec(&w_m, wn.clone(), wn));
        }
        if let Some(s_m) = s_opt {
            let names = design.insts_names_no_cons();
            let mut sn = names.clone();
            if !noconstant {
                sn.push("_cons".to_string());
            }
            iv_store_e_matrix(self, "S", iv_matrix_from_vec_vec(&s_m, sn.clone(), sn));
        }
        Ok(())
    }

    fn iv_rebuild_design(&self) -> IvDesignBundle {
        let cmd = self
            .e_results
            .get("cmd")
            .and_then(iv_cell_str)
            .unwrap_or("");
        if cmd != "ivregress" {
            return Err(rc_err(301, "last estimates are not ivregress"));
        }
        let fitted = self
            .last_regression
            .as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let estimator = self
            .e_results
            .get("estimator")
            .and_then(iv_cell_str)
            .unwrap_or("2sls")
            .to_string();
        let vce_str = self
            .e_results
            .get("vce")
            .and_then(iv_cell_str)
            .unwrap_or("unadjusted")
            .to_string();
        let noconstant = self
            .e_results
            .get("noconstant")
            .and_then(Cell::as_number)
            .map(|v| v != 0.0)
            .unwrap_or(fitted.noconstant);
        let center = self
            .e_results
            .get("center")
            .and_then(Cell::as_number)
            .map(|v| v != 0.0)
            .unwrap_or(false);
        let clustvar = self
            .e_results
            .get("clustvar")
            .and_then(iv_cell_str)
            .map(|s| s.to_string());

        let depvar = self
            .e_results
            .get("depvar")
            .and_then(iv_cell_str)
            .unwrap_or(&fitted.depvar_name);
        let exog_tokens = split_names(
            self.e_results
                .get("exogr")
                .and_then(iv_cell_str)
                .unwrap_or(""),
        );
        let endog_tokens = split_names(
            self.e_results
                .get("instd")
                .and_then(iv_cell_str)
                .unwrap_or(""),
        );
        let instr_tokens = split_names(
            self.e_results
                .get("excl_insts")
                .and_then(iv_cell_str)
                .unwrap_or(""),
        );

        let design = IvDesign::build(
            dataset,
            &fitted.sample_mask,
            depvar,
            &exog_tokens,
            &endog_tokens,
            &instr_tokens,
            clustvar.as_deref(),
        )?;
        Ok((design, estimator, vce_str, noconstant, center, clustvar))
    }

    /// Stata 19 `estat endogenous` after `ivregress`.
    pub(super) fn exec_iv_estat_endogenous(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat endogenous", options);
        let forcenonrobust = opts.flag(&["forcenonrobust"]);
        opts.finish()?;

        let (design, estimator, vce_str, noconstant, center, clustvar) = self.iv_rebuild_design()?;
        let n = design.est_rows.len();
        let p_all = design.endog_names.len();
        let x_mat = design.x_mat(noconstant);
        let z_mat = design.z_mat(noconstant);
        let k = x_mat[0].len();

        let requested = split_names(main.trim());
        let test_idxs: Vec<usize> = if requested.is_empty() {
            (0..p_all).collect()
        } else {
            let mut idxs = Vec::new();
            for nm in &requested {
                let pos = design
                    .endog_names
                    .iter()
                    .position(|e| e.eq_ignore_ascii_case(nm))
                    .ok_or_else(|| rc_err(198, format!("{nm} is not an endogenous variable")))?;
                if !idxs.contains(&pos) {
                    idxs.push(pos);
                }
            }
            idxs
        };
        let p1 = test_idxs.len();
        let p2 = p_all - p1;

        if estimator == "gmm" {
            let wmat_str = self
                .e_results
                .get("wmatrix")
                .and_then(iv_cell_str)
                .unwrap_or("robust");
            let wtype = match wmat_str {
                "unadjusted" => IvWeightType::Unadjusted,
                "cluster" => IvWeightType::Cluster(clustvar.unwrap_or_default()),
                _ => IvWeightType::Robust,
            };
            // Augmented instrument set Z_e = [Z, Y1]
            let mut z_e = z_mat.clone();
            for (i, row) in z_e.iter_mut().enumerate() {
                for &ti in &test_idxs {
                    row.push(design.y_endog[i][ti]);
                }
            }
            let (_, u_e0, _) = iv_fit_kclass(&x_mat, &z_e, &design.y, 1.0)?;
            let (s_e, _) = iv_moment_cov(
                &z_e,
                &u_e0,
                &wtype,
                design.clusters.as_deref(),
                center,
            )?;
            let w_e = invert_matrix(&s_e)?;
            let (_, _, _, j_e) = iv_fit_gmm_with_w(&x_mat, &z_e, &design.y, &w_e)?;
            // Drop last p1 rows/cols corresponding to Y1 from S_e
            let keep: Vec<usize> = (0..z_mat[0].len()).collect();
            let s_c = iv_submatrix(&s_e, &keep);
            let w_c = invert_matrix(&s_c)?;
            let (_, _, _, j_c) = iv_fit_gmm_with_w(&x_mat, &z_mat, &design.y, &w_c)?;
            let c_stat = (j_e - j_c).max(0.0);
            let p_c = chi2_sf(c_stat, p1 as f64);
            self.r_results.insert("C".to_string(), Cell::Number(c_stat));
            self.r_results.insert("p_C".to_string(), Cell::Number(p_c));
            self.r_results.insert("df".to_string(), Cell::Number(p1 as f64));
            if !quiet {
                println!("\nTest of endogeneity");
                println!("H0: Variables are exogenous\n");
                println!(
                    "  GMM C statistic chi2({p1}) = {:>8}  (p = {p_c:.4})",
                    coef_table::fmt_g(c_stat, 8)
                );
            }
            return Ok(());
        }

        let is_robust = vce_str != "unadjusted" && !forcenonrobust;
        if !is_robust {
            // Durbin (score) chi2 and Wu-Hausman F tests.
            let (_, u_c, _) = iv_fit_kclass(&x_mat, &z_mat, &design.y, 1.0)?;
            let mut z_y1 = z_mat.clone();
            for (i, row) in z_y1.iter_mut().enumerate() {
                for &ti in &test_idxs {
                    row.push(design.y_endog[i][ti]);
                }
            }
            let u_e = if p2 == 0 {
                let (_, r, _) = iv_ols_fit(&x_mat, &design.y)?;
                r
            } else {
                let (_, r, _) = iv_fit_kclass(&x_mat, &z_y1, &design.y, 1.0)?;
                r
            };
            let p_zy1_ue = iv_project_vec(&u_e, &z_y1)?;
            let pz_uc = iv_project_vec(&u_c, &z_mat)?;
            let num = iv_dot(&u_e, &p_zy1_ue) - iv_dot(&u_c, &pz_uc);
            let ue_ue = iv_dot(&u_e, &u_e);
            let durbin = (num / (ue_ue / (n as f64))).max(0.0);
            let p_durbin = chi2_sf(durbin, p1 as f64);
            let df_r = n.saturating_sub(k + p1);
            let wh = if df_r > 0 && (ue_ue - num) > 0.0 {
                (num / (p1 as f64)) / ((ue_ue - num) / (df_r as f64))
            } else {
                f64::NAN
            };
            let p_wh = f_sf(wh, p1 as f64, df_r as f64);

            self.r_results
                .insert("durbin".to_string(), Cell::Number(durbin));
            self.r_results
                .insert("p_durbin".to_string(), Cell::Number(p_durbin));
            self.r_results.insert("wu".to_string(), Cell::Number(wh));
            self.r_results
                .insert("p_wu".to_string(), Cell::Number(p_wh));
            self.r_results
                .insert("df".to_string(), Cell::Number(p1 as f64));
            self.r_results
                .insert("df_r".to_string(), Cell::Number(df_r as f64));
            self.r_results
                .insert("wudf_r".to_string(), Cell::Number(df_r as f64));

            if !quiet {
                println!("\nTests of endogeneity");
                println!("H0: Variables are exogenous\n");
                println!(
                    "  Durbin (score) chi2({p1})          = {:>9}  (p = {p_durbin:.4})",
                    format!("{durbin:.4}")
                );
                println!(
                    "  Wu-Hausman F({p1},{df_r})              = {:>9}  (p = {p_wh:.4})",
                    format!("{wh:.4}")
                );
            }
        } else {
            // Wooldridge (1995) robust score test & robust regression F test.
            if p2 > 0 {
                return Err(rc_err(
                    498,
                    "cannot test a subset of endogenous variables with robust VCE",
                ));
            }
            let (_, e_hat, _) = iv_ols_fit(&x_mat, &design.y)?;
            let r_mz_y = iv_resid_mat(&design.y_endog, &z_mat)?;
            // Project first-stage residuals off X = [Y, X1] for exact Wooldridge score test.
            let r_proj = iv_resid_mat(&r_mz_y, &x_mat)?;
            let mut k_mat = vec![vec![0.0; p_all]; n];
            for i in 0..n {
                for j in 0..p_all {
                    k_mat[i][j] = e_hat[i] * r_proj[i][j];
                }
            }
            let r_score = iv_k_matrix_score(&k_mat)?;
            let p_r_score = chi2_sf(r_score, p_all as f64);

            // Augmented regression: y = [X, r_mz_y] * gamma + eps with robust/cluster VCE.
            let mut x_aug = x_mat.clone();
            for (i, row) in x_aug.iter_mut().enumerate() {
                row.extend_from_slice(&r_mz_y[i]);
            }
            let (b_aug, e_aug, _) = iv_ols_fit(&x_aug, &design.y)?;
            let v_aug = if vce_str == "cluster" {
                let bread = invert_matrix(&iv_xtx(&x_aug))?;
                let cl = design.clusters.as_deref().unwrap();
                let (meat, g) = iv_cluster_meat(&x_aug, &e_aug, cl);
                let scale = if g > 1 {
                    (g as f64 / (g - 1) as f64) * ((n - 1) as f64 / (n - x_aug[0].len()) as f64)
                } else {
                    1.0
                };
                sandwich_matrix(&bread, &meat, scale)
            } else {
                iv_robust_vcov_ols(&x_aug, &e_aug, true)?
            };
            let g_idxs: Vec<usize> = (k..k + p_all).collect();
            let b_g: Vec<f64> = g_idxs.iter().map(|&i| b_aug[i]).collect();
            let v_g = iv_submatrix(&v_aug, &g_idxs);
            let wald_g = iv_quad_form_inv(&b_g, &v_g)?;
            let reg_f = wald_g / (p_all as f64);
            let df_r = n.saturating_sub(k + p_all);
            let p_reg_f = f_sf(reg_f, p_all as f64, df_r as f64);

            self.r_results
                .insert("r_score".to_string(), Cell::Number(r_score));
            self.r_results
                .insert("p_r_score".to_string(), Cell::Number(p_r_score));
            self.r_results
                .insert("regF".to_string(), Cell::Number(reg_f));
            self.r_results
                .insert("p_regF".to_string(), Cell::Number(p_reg_f));
            self.r_results
                .insert("df".to_string(), Cell::Number(p_all as f64));
            self.r_results
                .insert("df_r".to_string(), Cell::Number(df_r as f64));
            self.r_results
                .insert("regFdf_n".to_string(), Cell::Number(p_all as f64));
            self.r_results
                .insert("regFdf_r".to_string(), Cell::Number(df_r as f64));

            if !quiet {
                println!("\nTests of endogeneity");
                println!("H0: Variables are exogenous\n");
                println!(
                    "  Robust score chi2({p_all})             = {:>9}  (p = {p_r_score:.4})",
                    coef_table::fmt_g(r_score, 8)
                );
                println!(
                    "  Robust regression F({p_all},{df_r})        = {:>9}  (p = {p_reg_f:.4})",
                    coef_table::fmt_g(reg_f, 8)
                );
            }
        }
        Ok(())
    }

    /// Stata 19 `estat firststage` after `ivregress`.
    pub(super) fn exec_iv_estat_firststage(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_main, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat firststage", options);
        let show_all = opts.flag(&["all"]);
        let forcenonrobust = opts.flag(&["forcenonrobust"]);
        opts.finish()?;

        let (design, _estimator, vce_str, noconstant, _center, _clustvar) =
            self.iv_rebuild_design()?;
        let n = design.est_rows.len();
        let p = design.endog_names.len();
        let k2 = design.excl_names.len();
        let x1_mat = design.x1_mat(noconstant);
        let z_mat = design.z_mat(noconstant);
        let kz = z_mat[0].len();
        let c = usize::from(!noconstant);
        let df2 = n.saturating_sub(kz);
        let is_robust = vce_str != "unadjusted" && !forcenonrobust;

        let mut single_rows = Vec::with_capacity(p);
        let mut y_hats = vec![vec![0.0; p]; n];

        for j in 0..p {
            let yj: Vec<f64> = design.y_endog.iter().map(|r| r[j]).collect();
            let tss: f64 = if noconstant {
                yj.iter().map(|&v| v * v).sum()
            } else {
                let ybar = yj.iter().sum::<f64>() / (n as f64);
                yj.iter().map(|&v| (v - ybar).powi(2)).sum()
            };
            let (b_full, r_full, rss_full) = iv_ols_fit(&z_mat, &yj)?;
            for i in 0..n {
                y_hats[i][j] = yj[i] - r_full[i];
            }
            let r2 = if tss > 0.0 { 1.0 - rss_full / tss } else { 0.0 };
            let adj_r2 = if n > kz && tss > 0.0 {
                1.0 - (1.0 - r2) * ((n - c) as f64) / ((n - kz) as f64)
            } else {
                0.0
            };
            let (_, _, rss_red) = iv_ols_fit(&x1_mat, &yj)?;
            let partial_r2 = if rss_red > 0.0 {
                (rss_red - rss_full) / rss_red
            } else {
                0.0
            };
            let f_stat = if is_robust {
                let v_rob = if vce_str == "cluster" {
                    let bread = invert_matrix(&iv_xtx(&z_mat))?;
                    let cl = design.clusters.as_deref().unwrap();
                    let (meat, g) = iv_cluster_meat(&z_mat, &r_full, cl);
                    let scale = if g > 1 {
                        (g as f64 / (g - 1) as f64) * ((n - 1) as f64 / (n - kz) as f64)
                    } else {
                        1.0
                    };
                    sandwich_matrix(&bread, &meat, scale)
                } else {
                    iv_robust_vcov_ols(&z_mat, &r_full, true)?
                };
                let k1_nc = design.exog_names.len();
                let excl_idxs: Vec<usize> = (k1_nc..k1_nc + k2).collect();
                let b_sub: Vec<f64> = excl_idxs.iter().map(|&idx| b_full[idx]).collect();
                let v_sub = iv_submatrix(&v_rob, &excl_idxs);
                iv_quad_form_inv(&b_sub, &v_sub)? / (k2 as f64)
            } else if k2 > 0 && df2 > 0 && rss_full > 0.0 {
                ((rss_red - rss_full) / (k2 as f64)) / (rss_full / (df2 as f64))
            } else {
                f64::NAN
            };
            let p_f = f_sf(f_stat, k2 as f64, df2 as f64);
            single_rows.push(vec![r2, adj_r2, partial_r2, f_stat, p_f]);
        }

        // Cragg-Donald minimum eigenvalue statistic.
        let mineig = if !is_robust && df2 > 0 && k2 > 0 {
            let mz_y = iv_resid_mat(&design.y_endog, &z_mat)?;
            let mut sigma_vv = iv_xtw(&design.y_endog, &mz_y);
            for row in &mut sigma_vv {
                for v in row {
                    *v /= df2 as f64;
                }
            }
            let mx1_x2 = iv_resid_mat(&design.x2, &x1_mat)?;
            let mx1_y = iv_resid_mat(&design.y_endog, &x1_mat)?;
            let x2_mx1_y = iv_xtw(&mx1_x2, &mx1_y);
            let x2_mx1_x2_inv = invert_matrix(&iv_xtx(&mx1_x2))?;
            let mut b_cd = iv_matmul(
                &iv_transpose(&x2_mx1_y),
                &iv_matmul(&x2_mx1_x2_inv, &x2_mx1_y),
            );
            for row in &mut b_cd {
                for v in row {
                    *v /= k2 as f64;
                }
            }
            Some(iv_gen_min_eig(&b_cd, &sigma_vv)?)
        } else {
            None
        };

        // Shea's partial R^2 for multiple endogenous regressors (or `all`).
        let mut shea_rows = Vec::new();
        if p > 1 || show_all {
            for j in 0..p {
                let yj: Vec<f64> = design.y_endog.iter().map(|r| r[j]).collect();
                let yhat_j: Vec<f64> = y_hats.iter().map(|r| r[j]).collect();
                let mut others = x1_mat.clone();
                let mut others_hat = x1_mat.clone();
                for (i, row) in others.iter_mut().enumerate() {
                    let yhat_row = &y_hats[i];
                    for (m, &yval) in design.y_endog[i].iter().enumerate() {
                        if m != j {
                            row.push(yval);
                            others_hat[i].push(yhat_row[m]);
                        }
                    }
                }
                let (_, yj_tilde, _) = iv_ols_fit(&others, &yj)?;
                // Shea (1997): regress y_j_hat on predicted Y_{-j}_hat and X1 (not actual Y_{-j}).
                let (_, yhat_tilde, _) = iv_ols_fit(&others_hat, &yhat_j)?;
                let denom = iv_dot(&yj_tilde, &yj_tilde) * iv_dot(&yhat_tilde, &yhat_tilde);
                let sr2 = if denom > 0.0 {
                    iv_dot(&yj_tilde, &yhat_tilde).powi(2) / denom
                } else {
                    0.0
                };
                let adj_denom = if noconstant { n - kz } else { n - kz + 1 };
                let adj_sr2 = if adj_denom > 0 {
                    1.0 - (1.0 - sr2) * ((n - 1) as f64) / (adj_denom as f64)
                } else {
                    0.0
                };
                shea_rows.push(vec![sr2, adj_sr2]);
            }
        }

        let single_mat = iv_matrix_from_vec_vec(
            &single_rows,
            design.endog_names.clone(),
            vec![
                "R2".to_string(),
                "adjR2".to_string(),
                "partialR2".to_string(),
                "F".to_string(),
                "pvalue".to_string(),
            ],
        );
        self.r_matrices
            .insert("singleresults".to_string(), single_mat);
        if let Some(me) = mineig {
            self.r_results
                .insert("mineig".to_string(), Cell::Number(me));
            if let Some(crit) = iv_stock_yogo_crit(p, k2) {
                let cv_mat = iv_matrix_from_vec_vec(
                    &[
                        crit.rel_bias_5_10_20_30.to_vec(),
                        crit.tsls_size_10_15_20_25.to_vec(),
                        crit.liml_size_10_15_20_25.to_vec(),
                    ],
                    vec![
                        "b".to_string(),
                        "s".to_string(),
                        "l".to_string(),
                    ],
                    vec!["c1".to_string(), "c2".to_string(), "c3".to_string(), "c4".to_string()],
                );
                self.r_matrices.insert("mineigcv".to_string(), cv_mat);
            }
        }
        if !shea_rows.is_empty() {
            let sm = iv_matrix_from_vec_vec(
                &shea_rows,
                design.endog_names.clone(),
                vec!["partialR2".to_string(), "adj_partialR2".to_string()],
            );
            self.r_matrices.insert("multiresults".to_string(), sm);
        }

        if !quiet {
            if p == 1 || show_all {
                println!("\n  First-stage regression summary statistics\n");
                println!("{}", "-".repeat(78));
                println!(
                    "{:>12} {:>11} {:>14} {:>14} {:>13} {:>10}",
                    "", "", "Adjusted", "Partial", "", ""
                );
                let f_lbl = format!("F({k2},{df2})");
                println!(
                    "{:>12} {:>11} {:>14} {:>14} {:>13} {:>10}",
                    "Variable", "R-sq.", "R-sq.", "R-sq.", f_lbl, "Prob > F"
                );
                println!("{}", "-".repeat(78));
                for (j, name) in design.endog_names.iter().enumerate() {
                    let r = &single_rows[j];
                    println!(
                        "{name:>12} {:>11.4} {:>14.4} {:>14.4} {:>13.4} {:>10.4}",
                        r[0], r[1], r[2], r[3], r[4]
                    );
                }
                println!("{}", "-".repeat(78));
            }
            if p > 1 || show_all {
                println!("\n  Shea's partial R-squared\n");
                println!("{}", "-".repeat(52));
                println!(
                    "{:>12} {:>18} {:>20}",
                    "Variable", "Shea's partial R-sq.", "Shea's adj. partial R-sq."
                );
                println!("{}", "-".repeat(52));
                for (j, name) in design.endog_names.iter().enumerate() {
                    println!(
                        "{name:>12} {:>18.4} {:>20.4}",
                        shea_rows[j][0], shea_rows[j][1]
                    );
                }
                println!("{}", "-".repeat(52));
            }
            if let Some(me) = mineig {
                println!("\n  Minimum eigenvalue statistic = {me:.5}\n");
                if let Some(crit) = iv_stock_yogo_crit(p, k2) {
                    println!(
                        "  Critical Values                           # of endogenous regressors: {:>4}",
                        p
                    );
                    println!(
                        "  H0: Instruments are weak                  # of excluded instruments:  {:>4}",
                        k2
                    );
                    println!("{}", "-".repeat(78));
                    println!(
                        "  {:<40} {:>8} {:>8} {:>8} {:>8}",
                        "", "5%", "10%", "20%", "30%"
                    );
                    println!(
                        "  {:<40} {:>8.2} {:>8.2} {:>8.2} {:>8.2}",
                        "2SLS relative bias",
                        crit.rel_bias_5_10_20_30[0],
                        crit.rel_bias_5_10_20_30[1],
                        crit.rel_bias_5_10_20_30[2],
                        crit.rel_bias_5_10_20_30[3]
                    );
                    println!("{}", "-".repeat(78));
                    println!(
                        "  {:<40} {:>8} {:>8} {:>8} {:>8}",
                        "", "10%", "15%", "20%", "25%"
                    );
                    println!(
                        "  {:<40} {:>8.2} {:>8.2} {:>8.2} {:>8.2}",
                        "2SLS size of nominal 5% Wald test",
                        crit.tsls_size_10_15_20_25[0],
                        crit.tsls_size_10_15_20_25[1],
                        crit.tsls_size_10_15_20_25[2],
                        crit.tsls_size_10_15_20_25[3]
                    );
                    println!(
                        "  {:<40} {:>8.2} {:>8.2} {:>8.2} {:>8.2}",
                        "LIML size of nominal 5% Wald test",
                        crit.liml_size_10_15_20_25[0],
                        crit.liml_size_10_15_20_25[1],
                        crit.liml_size_10_15_20_25[2],
                        crit.liml_size_10_15_20_25[3]
                    );
                    println!("{}", "-".repeat(78));
                }
            }
        }
        Ok(())
    }

    /// Stata 19 `estat overid` after `ivregress`.
    pub(super) fn exec_iv_estat_overid(&mut self, quiet: bool) -> Result<(), String> {
        let (design, estimator, vce_str, noconstant, _center, _clustvar) =
            self.iv_rebuild_design()?;
        let n = design.est_rows.len();
        let x_mat = design.x_mat(noconstant);
        let x1_mat = design.x1_mat(noconstant);
        let z_mat = design.z_mat(noconstant);
        let k = x_mat[0].len();
        let kz = z_mat[0].len();
        let m = kz.saturating_sub(k);
        if m == 0 {
            self.r_results.insert("df".to_string(), Cell::Number(0.0));
            if !quiet {
                println!("no overidentifying restrictions");
            }
            return Ok(());
        }

        let beta = self
            .last_regression
            .as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?
            .coefs
            .clone();
        let u: Vec<f64> = x_mat
            .iter()
            .zip(design.y.iter())
            .map(|(xr, &yi)| yi - iv_dot(xr, &beta))
            .collect();

        match estimator.as_str() {
            "gmm" => {
                let j_stat = self
                    .e_results
                    .get("J")
                    .and_then(Cell::as_number)
                    .unwrap_or(f64::NAN);
                let p_j = chi2_sf(j_stat, m as f64);
                self.r_results.insert("J".to_string(), Cell::Number(j_stat));
                self.r_results
                    .insert("J_df".to_string(), Cell::Number(m as f64));
                self.r_results.insert("J_p".to_string(), Cell::Number(p_j));
                if !quiet {
                    println!("\nTest of overidentifying restriction:\n");
                    println!(
                        "  Hansen's J chi2({m}) = {:>9}  (p = {p_j:.4})",
                        format!("{j_stat:.4}")
                    );
                }
            }
            "liml" => {
                if vce_str != "unadjusted" {
                    return Err(rc_err(
                        498,
                        "Anderson-Rubin and Basmann tests not valid after LIML with robust VCE",
                    ));
                }
                let kappa = self
                    .e_results
                    .get("kappa")
                    .and_then(Cell::as_number)
                    .unwrap_or(1.0);
                let ar = (n as f64) * (kappa - 1.0);
                let p_ar = chi2_sf(ar, m as f64);
                let df2 = n.saturating_sub(kz);
                let bf = (kappa - 1.0) * (df2 as f64) / (m as f64);
                let p_bf = f_sf(bf, m as f64, df2 as f64);
                self.r_results.insert("ar".to_string(), Cell::Number(ar));
                self.r_results.insert("p_ar".to_string(), Cell::Number(p_ar));
                self.r_results
                    .insert("basmann".to_string(), Cell::Number(bf));
                self.r_results
                    .insert("p_basmann".to_string(), Cell::Number(p_bf));
                self.r_results.insert("df".to_string(), Cell::Number(m as f64));
                if !quiet {
                    println!("\nTests of overidentifying restrictions:\n");
                    println!(
                        "  Anderson-Rubin chi2({m}) = {:>9}  (p = {p_ar:.4})",
                        format!("{ar:.4}")
                    );
                    println!(
                        "  Basmann F({m},{df2})       = {:>9}  (p = {p_bf:.4})",
                        format!("{bf:.4}")
                    );
                }
            }
            _ => {
                // 2SLS
                if vce_str == "unadjusted" {
                    let pz_u = iv_project_vec(&u, &z_mat)?;
                    let e_sar_sq: f64 = u
                        .iter()
                        .zip(pz_u.iter())
                        .map(|(&ui, &pi)| (ui - pi).powi(2))
                        .sum();
                    let u_sq = iv_dot(&u, &u);
                    let nf = n as f64;
                    let sargan = (nf * (1.0 - e_sar_sq / u_sq)).max(0.0);
                    let basmann = sargan * ((n - kz) as f64) / (nf - sargan);
                    let p_sargan = chi2_sf(sargan, m as f64);
                    let p_basmann = chi2_sf(basmann, m as f64);
                    self.r_results
                        .insert("sargan".to_string(), Cell::Number(sargan));
                    self.r_results
                        .insert("p_sargan".to_string(), Cell::Number(p_sargan));
                    self.r_results
                        .insert("basmann".to_string(), Cell::Number(basmann));
                    self.r_results
                        .insert("p_basmann".to_string(), Cell::Number(p_basmann));
                    self.r_results.insert("df".to_string(), Cell::Number(m as f64));
                    if !quiet {
                        println!("\nTests of overidentifying restrictions:\n");
                        println!(
                            "  Sargan (score) chi2({m}) = {:>9}  (p = {p_sargan:.4})",
                            format!("{sargan:.4}")
                        );
                        println!(
                            "  Basmann chi2({m})        = {:>9}  (p = {p_basmann:.4})",
                            format!("{basmann:.4}")
                        );
                    }
                } else {
                    // Wooldridge (1995) robust score test.
                    let y_hat = iv_project_mat(&design.y_endog, &z_mat)?;
                    let w_hat: Vec<Vec<f64>> = y_hat
                        .iter()
                        .zip(x1_mat.iter())
                        .map(|(yh, x1r)| {
                            let mut r = Vec::with_capacity(yh.len() + x1r.len());
                            r.extend_from_slice(yh);
                            r.extend_from_slice(x1r);
                            r
                        })
                        .collect();
                    // Pick first m excluded instruments; project off [Y_hat, X1].
                    let q_mat: Vec<Vec<f64>> =
                        design.x2.iter().map(|r| r[..m].to_vec()).collect();
                    let q_hat = iv_resid_mat(&q_mat, &w_hat)?;
                    let mut k_mat = vec![vec![0.0; m]; n];
                    for i in 0..n {
                        for j in 0..m {
                            k_mat[i][j] = q_hat[i][j] * u[i];
                        }
                    }
                    let score = iv_k_matrix_score(&k_mat)?;
                    let p_score = chi2_sf(score, m as f64);
                    self.r_results
                        .insert("score".to_string(), Cell::Number(score));
                    self.r_results
                        .insert("p_score".to_string(), Cell::Number(p_score));
                    self.r_results.insert("df".to_string(), Cell::Number(m as f64));
                    if !quiet {
                        println!("\nTest of overidentifying restrictions:\n");
                        println!(
                            "  Score chi2({m})          = {:>9}  (p = {p_score:.4})",
                            format!("{score:.4}")
                        );
                    }
                }
            }
        }
        Ok(())
    }

    /// Stata 19 `ivtobit` (ML estimator with `ll[(#)]` and/or `ul[(#)]`).
    pub(super) fn exec_ivtobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("ivtobit", options);
        let ll_flag = opts.flag(&["ll"]);
        let ll_val_opt = opts
            .value(&["ll"])
            .map(|s| {
                s.trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid ll() value: {s}")))
            })
            .transpose()?;
        let ul_flag = opts.flag(&["ul"]);
        let ul_val_opt = opts
            .value(&["ul"])
            .map(|s| {
                s.trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid ul() value: {s}")))
            })
            .transpose()?;
        let _mle = opts.flag(&["mle"]);
        let _first = opts.flag(&["first"]);
        let nolog = opts.flag(&["nolog"]);
        let _log = opts.flag(&["log"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        if let Some(lvl_s) = opts.value(&["level", "l"]) {
            if let Ok(lvl) = lvl_s.trim().parse::<f64>() {
                if (10.0..100.0).contains(&lvl) {
                    self.level = lvl;
                }
            }
        }
        opts.finish()?;

        if !ll_flag && ll_val_opt.is_none() && !ul_flag && ul_val_opt.is_none() {
            return Err(rc_err(198, "ivtobit requires at least one of ll() or ul()"));
        }

        let (main_no_w, weight_clause) = split_weight_clause(main_raw)?;
        if weight_clause.is_some() {
            return Err(rc_err(101, "weights are not currently supported in ivtobit"));
        }
        let (main_spec, qualifiers) = split_qualifiers(&main_no_w)?;
        let spec = iv_parse_spec("ivtobit", &main_spec)?;

        let cluster_var = match &vce {
            VceMode::Cluster(cv) => Some(cv.as_str()),
            _ => None,
        };

        let (design, z_mat, x_mat) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let base_mask = self.selected_mask(dataset, &qualifiers)?;
            let mut d = IvDesign::build(
                dataset,
                &base_mask,
                &spec.depvar,
                &spec.exog_tokens,
                &spec.endog_tokens,
                &spec.instr_tokens,
                cluster_var,
            )?;
            d.prune_and_validate(false, quiet)?;
            let zm = d.x_mat(false); // [Y, X1, 1]
            let xm = d.z_mat(false); // [X1, X2, 1]
            (d, zm, xm)
        };

        let p = design.endog_names.len();
        if p != 1 {
            return Err(rc_err(
                198,
                "ivtobit currently supports a single endogenous regressor",
            ));
        }
        if design.excl_names.is_empty() {
            return Err(rc_err(481, "equation not identified; need at least one excluded instrument"));
        }
        let n = design.est_rows.len();
        let kz = z_mat[0].len();
        let kx = x_mat[0].len();
        let y2: Vec<f64> = design.y_endog.iter().map(|r| r[0]).collect();

        let ll_bound = if let Some(v) = ll_val_opt {
            Some(v)
        } else if ll_flag {
            Some(design.y.iter().copied().fold(f64::INFINITY, f64::min))
        } else {
            None
        };
        let ul_bound = if let Some(v) = ul_val_opt {
            Some(v)
        } else if ul_flag {
            Some(design.y.iter().copied().fold(f64::NEG_INFINITY, f64::max))
        } else {
            None
        };

        let mut n_lc = 0usize;
        let mut n_rc = 0usize;
        for &yi in &design.y {
            if ll_bound.is_some_and(|a| yi <= a) {
                n_lc += 1;
            } else if ul_bound.is_some_and(|b| yi >= b) {
                n_rc += 1;
            }
        }
        let n_unc = n - n_lc - n_rc;

        // OLS starting values.
        let (pi0, _, rss_v0) = iv_ols_fit(&x_mat, &y2)?;
        let sv0 = (rss_v0 / (n as f64)).sqrt().max(1e-3);
        let (delta0, _, rss_u0) = iv_ols_fit(&z_mat, &design.y)?;
        let su0 = (rss_u0 / (n as f64)).sqrt().max(1e-3);

        let mut th0 = Vec::with_capacity(kz + kx + 3);
        th0.extend_from_slice(&delta0);
        th0.extend_from_slice(&pi0);
        th0.push(0.0); // alpha
        th0.push(su0.ln());
        th0.push(sv0.ln());

        let data = IvtobitData {
            y1: &design.y,
            y2: &y2,
            z: &z_mat,
            x: &x_mat,
            ll: ll_bound,
            ul: ul_bound,
        };
        if !quiet && !nolog {
            println!("Fitting exogenous tobit model");
            println!("Fitting full model");
        }
        let (theta, ll_val, v_oim, iters, converged) =
            ivtobit_fit_mle_p1(&data, th0, 100, !quiet && !nolog)?;

        let npar = theta.len();
        let (v_full, n_clust) = match &vce {
            VceMode::Oim | VceMode::Ols => (v_oim.clone(), None),
            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
                let (_, _, scores_opt) = ivtobit_ll_grad_p1(&data, &theta, true);
                let scores = scores_opt.unwrap();
                let meat = iv_xtx(&scores);
                let scale = (n as f64) / ((n - 1) as f64);
                (sandwich_matrix(&v_oim, &meat, scale), None)
            }
            VceMode::Cluster(_) => {
                let (_, _, scores_opt) = ivtobit_ll_grad_p1(&data, &theta, true);
                let scores = scores_opt.unwrap();
                let cl = design.clusters.as_deref().unwrap();
                let ones = vec![1.0; n];
                let (meat, g) = iv_cluster_meat(&scores, &ones, cl);
                let scale = if g > 1 {
                    g as f64 / (g - 1) as f64
                } else {
                    1.0
                };
                (sandwich_matrix(&v_oim, &meat, scale), Some(g))
            }
        };

        let delta = theta[..kz].to_vec();
        let v_main = iv_submatrix(&v_full, &(0..kz).collect::<Vec<_>>());
        let se_main: Vec<f64> = (0..kz).map(|i| v_main[i][i].max(0.0).sqrt()).collect();

        // Ancillary parameters and delta-method SEs.
        let alpha = theta[kz + kx];
        let lns_c = theta[kz + kx + 1];
        let lns_v = theta[kz + kx + 2];
        let s_c = lns_c.exp();
        let s_v = lns_v.exp();
        let s_u = (s_c * s_c + alpha * alpha * s_v * s_v).sqrt();
        let rho = (alpha * s_v / s_u).clamp(-0.999_999_9, 0.999_999_9);
        let atanh_rho = rho.atanh();
        let cov_uv = alpha * s_v * s_v;

        let anc_fn = |a: &[f64]| -> [f64; 4] {
            let al = a[0];
            let sc = a[1].exp();
            let sv = a[2].exp();
            let su = (sc * sc + al * al * sv * sv).sqrt();
            let r = (al * sv / su).clamp(-0.999_999_9, 0.999_999_9);
            [r, su, sv, r.atanh()]
        };
        let a0 = [alpha, lns_c, lns_v];
        let mut j_anc = vec![vec![0.0; 3]; 4];
        for col in 0..3 {
            let h = 1e-6 * a0[col].abs().max(1.0);
            let mut ap = a0;
            let mut am = a0;
            ap[col] += h;
            am[col] -= h;
            let fp = anc_fn(&ap);
            let fm = anc_fn(&am);
            for row in 0..4 {
                j_anc[row][col] = (fp[row] - fm[row]) / (2.0 * h);
            }
        }
        let v_anc_raw = iv_submatrix(&v_full, &[kz + kx, kz + kx + 1, kz + kx + 2]);
        let v_anc = iv_matmul(&j_anc, &iv_matmul(&v_anc_raw, &iv_transpose(&j_anc)));
        let se_rho = v_anc[0][0].max(0.0).sqrt();
        let se_su = v_anc[1][1].max(0.0).sqrt();
        let se_sv = v_anc[2][2].max(0.0).sqrt();
        let se_athrho = v_anc[3][3].max(0.0).sqrt();

        let z_crit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
        let rho_lo = (atanh_rho - z_crit * se_athrho).tanh();
        let rho_hi = (atanh_rho + z_crit * se_athrho).tanh();
        let su_lo = (s_u.ln() - z_crit * se_su / s_u).exp();
        let su_hi = (s_u.ln() + z_crit * se_su / s_u).exp();
        let sv_lo = (s_v.ln() - z_crit * se_sv / s_v).exp();
        let sv_hi = (s_v.ln() + z_crit * se_sv / s_v).exp();

        let chi2_exog = if se_athrho > 0.0 && se_athrho.is_finite() {
            (atanh_rho / se_athrho).powi(2)
        } else {
            f64::NAN
        };
        let p_exog = chi2_sf(chi2_exog, 1.0);

        let df_m = kz - 1;
        let b_nc: Vec<f64> = delta[..df_m].to_vec();
        let v_nc = iv_submatrix(&v_main, &(0..df_m).collect::<Vec<_>>());
        let chi2_model = iv_quad_form_inv(&b_nc, &v_nc).unwrap_or(f64::NAN);
        let p_model = chi2_sf(chi2_model, df_m as f64);

        let main_names_nc = design.x_names_no_cons();
        let mut main_names = main_names_nc.clone();
        main_names.push("_cons".to_string());
        let exog_all_joined = design.insts_names_no_cons().join(" ");
        let endog_name = design.endog_names[0].clone();
        let depvar_name = design.depvar_name.clone();

        let vce_str = match &vce {
            VceMode::Oim | VceMode::Ols => "oim",
            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => "robust",
            VceMode::Cluster(_) => "cluster",
        };

        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("ivtobit".to_string()));
        extra_e.insert(
            "cmdline".to_string(),
            Cell::String(format!("ivtobit {rest}")),
        );
        extra_e.insert("method".to_string(), Cell::String("ml".to_string()));
        extra_e.insert(
            "title".to_string(),
            Cell::String("Tobit model with endogenous regressors".to_string()),
        );
        extra_e.insert("endog".to_string(), Cell::String(endog_name.clone()));
        extra_e.insert("exog".to_string(), Cell::String(exog_all_joined.clone()));
        extra_e.insert(
            "exogr".to_string(),
            Cell::String(design.exog_names.join(" ")),
        );
        extra_e.insert(
            "excl_insts".to_string(),
            Cell::String(design.excl_names.join(" ")),
        );
        extra_e.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        extra_e.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        extra_e.insert("N_unc".to_string(), Cell::Number(n_unc as f64));
        extra_e.insert("N_lc".to_string(), Cell::Number(n_lc as f64));
        extra_e.insert("N_rc".to_string(), Cell::Number(n_rc as f64));
        extra_e.insert("endog_ct".to_string(), Cell::Number(1.0));
        extra_e.insert("chi2_exog".to_string(), Cell::Number(chi2_exog));
        extra_e.insert("p_exog".to_string(), Cell::Number(p_exog));
        extra_e.insert("p".to_string(), Cell::Number(p_model));
        extra_e.insert("k".to_string(), Cell::Number(npar as f64));
        extra_e.insert("ic".to_string(), Cell::Number(iters as f64));
        extra_e.insert(
            "converged".to_string(),
            Cell::Number(if converged { 1.0 } else { 0.0 }),
        );
        if let Some(a) = ll_bound {
            extra_e.insert("llopt".to_string(), Cell::Number(a));
        }
        if let Some(b) = ul_bound {
            extra_e.insert("ulopt".to_string(), Cell::Number(b));
        }
        if let Some(cv) = cluster_var {
            extra_e.insert("clustvar".to_string(), Cell::String(cv.to_string()));
        }

        let fitted = FittedRegression {
            kind: ModelKind::Tobit,
            depvar_col: design.depvar_col,
            depvar_name: depvar_name.clone(),
            term_names: main_names.clone(),
            terms: design.x_terms(),
            coefs: delta.clone(),
            ses: se_main.clone(),
            vcov: v_main.clone(),
            noconstant: false,
            sample_mask: design.sample_mask.clone(),
            n_obs: n,
            df_m,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: f64::NAN,
            rss: f64::NAN,
            r2: f64::NAN,
            r2_a: f64::NAN,
            rmse: f64::NAN,
            f_stat: None,
            ll: Some(ll_val),
            ll_0: None,
            chi2: Some(chi2_model),
            r2_p: None,
            rank: npar,
            vce: vce.clone(),
            n_clust,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));

        if !quiet {
            println!(
                "{:<48}Number of obs     = {:>10}",
                "Tobit model with endogenous regressors",
                coef_table::fmt_int_commas(n)
            );
            println!(
                "{:<48}       Uncensored = {:>10}",
                "",
                coef_table::fmt_int_commas(n_unc)
            );
            let ll_txt = match ll_bound {
                Some(a) => coef_table::fmt_g(a, 9),
                None => "-inf".to_string(),
            };
            let ul_txt = match ul_bound {
                Some(b) => coef_table::fmt_g(b, 9),
                None => "+inf".to_string(),
            };
            println!(
                "{:<48}    Left-censored = {:>10}",
                format!("Limits: Lower = {ll_txt}"),
                coef_table::fmt_int_commas(n_lc)
            );
            println!(
                "{:<48}   Right-censored = {:>10}",
                format!("        Upper = {ul_txt}"),
                coef_table::fmt_int_commas(n_rc)
            );
            println!(
                "{:<48}Wald chi2({df_m})      = {:>10.2}",
                "", chi2_model
            );
            println!(
                "{:<48}Prob > chi2       = {:>10.4}",
                format!("Log likelihood = {}", coef_table::fmt_g(ll_val, 10)),
                p_model
            );
            println!();

            let extra_rows = vec![
                IvExtraRow {
                    prefix_line: Some(format!("corr(e.{endog_name},")),
                    label: format!("e.{depvar_name})"),
                    est: rho,
                    se: se_rho,
                    ci_lo: rho_lo,
                    ci_hi: rho_hi,
                },
                IvExtraRow {
                    prefix_line: None,
                    label: format!("sd(e.{depvar_name})"),
                    est: s_u,
                    se: se_su,
                    ci_lo: su_lo,
                    ci_hi: su_hi,
                },
                IvExtraRow {
                    prefix_line: None,
                    label: format!("sd(e.{endog_name})"),
                    est: s_v,
                    se: se_sv,
                    ci_lo: sv_lo,
                    ci_hi: sv_hi,
                },
            ];
            let vce_banner = if !matches!(vce, VceMode::Oim | VceMode::Ols) {
                Some("Robust")
            } else {
                None
            };
            iv_print_coef_rows(
                self.dataset.as_ref(),
                &depvar_name,
                &main_names,
                &delta,
                &se_main,
                None,
                self.level,
                vce_banner,
                false,
                "Coefficient",
                &extra_rows,
            );
            println!(
                "Wald test of exogeneity (corr = 0): chi2(1) = {chi2_exog:.2}   Prob > chi2 = {p_exog:.4}"
            );
            println!("Endogenous: {endog_name}");
            println!("Exogenous: {exog_all_joined}");
        }

        let b_mat = iv_row_matrix(&delta, main_names.clone());
        let v_mat = iv_matrix_from_vec_vec(&v_main, main_names.clone(), main_names);
        let sigma_data = vec![vec![s_u * s_u, cov_uv], vec![cov_uv, s_v * s_v]];
        let sigma_names = vec![depvar_name, endog_name];
        let sigma_mat = iv_matrix_from_vec_vec(&sigma_data, sigma_names.clone(), sigma_names);
        let theta_names: Vec<String> = (0..npar).map(|i| format!("p{i}")).collect();
        let theta_mat = iv_row_matrix(&theta, theta_names.clone());
        let vfull_mat = iv_matrix_from_vec_vec(&v_full, theta_names.clone(), theta_names);

        self.store_fitted_regression(fitted);
        iv_store_e_matrix(self, "b", b_mat);
        iv_store_e_matrix(self, "V", v_mat);
        iv_store_e_matrix(self, "Sigma", sigma_mat);
        iv_store_e_matrix(self, "ivtobit_theta", theta_mat);
        iv_store_e_matrix(self, "ivtobit_V", vfull_mat);
        Ok(())
    }

    /// Helper invoked from `exec_margins` when `e(cmd) == "ivtobit"` and `predict(p(...))`
    /// or `predict(pr(...))` is requested. Returns `Ok(false)` when not applicable.
    pub(super) fn exec_ivtobit_margins_p(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<bool, String> {
        let is_ivtobit = self
            .e_results
            .get("cmd")
            .and_then(iv_cell_str)
            .is_some_and(|c| c == "ivtobit");
        if !is_ivtobit {
            return Ok(false);
        }
        let (_main, options) = split_comma(rest.trim());
        let mut predict_inner: Option<String> = None;
        let mut has_dydx = false;
        let mut dydx_raw = String::new();
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["predict", "pred"]) {
                predict_inner = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                has_dydx = true;
                dydx_raw = inner;
            }
        }
        let Some(p_inner) = predict_inner else {
            return Ok(false);
        };
        let p_trim = p_inner.trim();
        let bounds_str = if let Some(b) = parse_paren_option(p_trim, &["p", "pr"]) {
            b
        } else {
            return Ok(false);
        };
        if !has_dydx {
            return Ok(false);
        }

        let parts: Vec<&str> = bounds_str.split(',').collect();
        if parts.len() != 2 {
            return Err(rc_err(198, format!("invalid predict(p({bounds_str})) bounds")));
        }
        let bound_a = iv_parse_bound_token(parts[0])?;
        let bound_b = iv_parse_bound_token(parts[1])?;

        let theta_mat = self
            .e_matrices
            .get("ivtobit_theta")
            .ok_or_else(|| rc_err(301, "ivtobit parameter vector not found"))?
            .clone();
        let vfull_mat = self
            .e_matrices
            .get("ivtobit_V")
            .ok_or_else(|| rc_err(301, "ivtobit VCE matrix not found"))?
            .clone();
        let fitted = self
            .last_regression
            .as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?
            .clone();

        let theta = theta_mat.data.clone();
        let npar = theta.len();
        let mut v_full = vec![vec![0.0; npar]; npar];
        for (i, row) in v_full.iter_mut().enumerate() {
            let offset = i * npar;
            row.copy_from_slice(&vfull_mat.data[offset..offset + npar]);
        }

        let depvar = self
            .e_results
            .get("depvar")
            .and_then(iv_cell_str)
            .unwrap_or(&fitted.depvar_name)
            .to_string();
        let endog_tokens = split_names(
            self.e_results
                .get("endog")
                .and_then(iv_cell_str)
                .unwrap_or(""),
        );
        let exog_tokens = split_names(
            self.e_results
                .get("exogr")
                .and_then(iv_cell_str)
                .unwrap_or(""),
        );
        let instr_tokens = split_names(
            self.e_results
                .get("excl_insts")
                .and_then(iv_cell_str)
                .unwrap_or(""),
        );

        let (design, z_mat, x_mat) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let d = IvDesign::build(
                dataset,
                &fitted.sample_mask,
                &depvar,
                &exog_tokens,
                &endog_tokens,
                &instr_tokens,
                None,
            )?;
            let zm = d.x_mat(false);
            let xm = d.z_mat(false);
            (d, zm, xm)
        };

        let n = design.est_rows.len();
        let y2: Vec<f64> = design.y_endog.iter().map(|r| r[0]).collect();
        let main_names = design.x_names_no_cons();
        let n_main = main_names.len();

        // Group factor levels by base variable name.
        let mut factor_groups: HashMap<String, Vec<usize>> = HashMap::new();
        for (j, nm) in main_names.iter().enumerate() {
            if let Some((lvl, vname)) = nm.split_once('.') {
                if !nm.contains('#') && lvl.parse::<f64>().is_ok() {
                    factor_groups
                        .entry(vname.to_ascii_lowercase())
                        .or_default()
                        .push(j);
                }
            }
        }

        let target_idxs: Vec<usize> = {
            let t = dydx_raw.trim();
            if t == "*" || t.eq_ignore_ascii_case("_all") {
                (0..n_main).collect()
            } else {
                let req = split_names(t);
                let mut idxs = Vec::new();
                for r in req {
                    for (j, nm) in main_names.iter().enumerate() {
                        let base = nm.split_once('.').map_or(nm.as_str(), |(_, v)| v);
                        if (nm.eq_ignore_ascii_case(&r) || base.eq_ignore_ascii_case(&r))
                            && !idxs.contains(&j) {
                                idxs.push(j);
                            }
                    }
                }
                idxs
            }
        };

        let mut effect_names = Vec::with_capacity(target_idxs.len());
        let mut effect_specs = Vec::with_capacity(target_idxs.len());
        let mut has_factor = false;
        for &j in &target_idxs {
            let nm = &main_names[j];
            effect_names.push(nm.clone());
            if let Some((lvl, vname)) = nm.split_once('.') {
                if !nm.contains('#') && lvl.parse::<f64>().is_ok() {
                    has_factor = true;
                    let grp = factor_groups
                        .get(&vname.to_ascii_lowercase())
                        .cloned()
                        .unwrap_or_else(|| vec![j]);
                    effect_specs.push(IvMarginEffect::Discrete {
                        target_idx: j,
                        group_idxs: grp,
                    });
                    continue;
                }
            }
            effect_specs.push(IvMarginEffect::Continuous { coef_idx: j });
        }

        let ames =
            ivtobit_compute_ames_p1(&y2, &z_mat, &x_mat, &theta, bound_a, bound_b, &effect_specs);
        let n_eff = ames.len();
        let mut jac = vec![vec![0.0; npar]; n_eff];
        let mut tp = theta.clone();
        let mut tm = theta.clone();
        for col in 0..npar {
            let h = 1e-6 * theta[col].abs().max(1.0);
            tp[col] = theta[col] + h;
            tm[col] = theta[col] - h;
            let fp = ivtobit_compute_ames_p1(
                &y2,
                &z_mat,
                &x_mat,
                &tp,
                bound_a,
                bound_b,
                &effect_specs,
            );
            let fm = ivtobit_compute_ames_p1(
                &y2,
                &z_mat,
                &x_mat,
                &tm,
                bound_a,
                bound_b,
                &effect_specs,
            );
            tp[col] = theta[col];
            tm[col] = theta[col];
            let inv_2h = 0.5 / h;
            for row in 0..n_eff {
                jac[row][col] = (fp[row] - fm[row]) * inv_2h;
            }
        }
        let v_m = iv_matmul(&jac, &iv_matmul(&v_full, &iv_transpose(&jac)));
        let se_m: Vec<f64> = (0..n_eff).map(|i| v_m[i][i].max(0.0).sqrt()).collect();

        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_matrices
            .insert("b".to_string(), iv_row_matrix(&ames, effect_names.clone()));
        self.r_matrices.insert(
            "V".to_string(),
            iv_matrix_from_vec_vec(&v_m, effect_names.clone(), effect_names.clone()),
        );

        let expr_txt = match (bound_a, bound_b) {
            (Some(a), None) => format!(
                "Pr({depvar}>{}), predict(p({}, .))",
                coef_table::fmt_g(a, 9),
                coef_table::fmt_g(a, 9)
            ),
            (None, Some(b)) => format!(
                "Pr({depvar}<{}), predict(p(., {}))",
                coef_table::fmt_g(b, 9),
                coef_table::fmt_g(b, 9)
            ),
            (Some(a), Some(b)) => format!(
                "Pr({}<{depvar}<{}), predict(p({}, {}))",
                coef_table::fmt_g(a, 9),
                coef_table::fmt_g(b, 9),
                coef_table::fmt_g(a, 9),
                coef_table::fmt_g(b, 9)
            ),
            (None, None) => "Pr(-inf<y<+inf), predict(p(., .))".to_string(),
        };

        if !quiet {
            println!(
                "{:<52}Number of obs = {}",
                "Average marginal effects",
                coef_table::fmt_int_commas(n)
            );
            let vce_label = self
                .e_results
                .get("vce")
                .and_then(iv_cell_str)
                .unwrap_or("oim")
                .to_ascii_uppercase();
            println!("Model VCE: {vce_label}");
            println!();
            println!("Expression: {expr_txt}");
            println!("dy/dx wrt: {}", effect_names.join(" "));
            println!();
            iv_print_coef_rows(
                self.dataset.as_ref(),
                "",
                &effect_names,
                &ames,
                &se_m,
                None,
                self.level,
                None,
                true,
                "dy/dx",
                &[],
            );
            if has_factor {
                println!("Note: dy/dx for factor levels is the discrete change from the base level.");
            }
        }

        Ok(true)
    }
}
