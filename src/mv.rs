#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]
//! Shared numerical helpers for Stata's multivariate statistics commands.
//!
//! The routines here deliberately keep to dense `Vec<Vec<f64>>` matrices so
//! they can be shared by the command adapters in `interpreter::mv_cmds`
//! without pulling in an external linear-algebra crate.

use crate::regression::{chi2_sf, invert_matrix, jacobi_eigen_symmetric};
use std::collections::HashMap;

pub type Mat = Vec<Vec<f64>>;

pub fn zeros(r: usize, c: usize) -> Mat {
    vec![vec![0.0; c]; r]
}

pub fn eye(n: usize) -> Mat {
    let mut m = zeros(n, n);
    for i in 0..n {
        m[i][i] = 1.0;
    }
    m
}

pub fn transpose(a: &[Vec<f64>]) -> Mat {
    if a.is_empty() {
        return Vec::new();
    }
    let r = a.len();
    let c = a[0].len();
    let mut out = zeros(c, r);
    for i in 0..r {
        for j in 0..c {
            out[j][i] = a[i][j];
        }
    }
    out
}

pub fn matmul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Mat {
    let r = a.len();
    let k = a.first().map_or(0, Vec::len);
    assert!(
        b.len() >= k,
        "matmul dimension mismatch: a is {r}x{k}, b has {} rows",
        b.len()
    );
    let c = b.first().map_or(0, Vec::len);
    let mut out = zeros(r, c);
    for i in 0..r {
        for t in 0..k {
            let ait = a[i][t];
            if ait == 0.0 {
                continue;
            }
            let bt = &b[t];
            for j in 0..c {
                out[i][j] += ait * bt[j];
            }
        }
    }
    out
}

pub fn matvec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter()
        .map(|row| row.iter().zip(x).map(|(v, b)| v * b).sum())
        .collect()
}

pub fn add(a: &[Vec<f64>], b: &[Vec<f64>]) -> Mat {
    a.iter()
        .zip(b)
        .map(|(ra, rb)| ra.iter().zip(rb).map(|(x, y)| x + y).collect())
        .collect()
}

pub fn sub(a: &[Vec<f64>], b: &[Vec<f64>]) -> Mat {
    a.iter()
        .zip(b)
        .map(|(ra, rb)| ra.iter().zip(rb).map(|(x, y)| x - y).collect())
        .collect()
}

pub fn scale(a: &[Vec<f64>], s: f64) -> Mat {
    a.iter()
        .map(|row| row.iter().map(|&v| v * s).collect())
        .collect()
}

pub fn trace(a: &[Vec<f64>]) -> f64 {
    (0..a.len().min(a.first().map_or(0, Vec::len)))
        .map(|i| a[i][i])
        .sum()
}

pub fn outer(x: &[f64], y: &[f64]) -> Mat {
    x.iter().map(|&xi| y.iter().map(|&yj| xi * yj).collect()).collect()
}

pub fn inverse(a: &[Vec<f64>]) -> Result<Mat, String> {
    invert_matrix(a).map_err(|e| format!("matrix is singular: {e}"))
}

/// Lower-triangular Cholesky factor, returning `None` when not positive definite.
pub fn cholesky(a: &[Vec<f64>]) -> Option<Mat> {
    let n = a.len();
    let mut l = zeros(n, n);
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 0.0 || !s.is_finite() {
                    return None;
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    Some(l)
}

pub fn cholesky_jitter(a: &[Vec<f64>]) -> Mat {
    let n = a.len();
    let base = a.to_vec();
    for k in 0..8 {
        let mut m = base.clone();
        let eps = if k == 0 { 0.0 } else { 1e-10 * 10f64.powi(k) };
        for i in 0..n {
            m[i][i] += eps;
        }
        if let Some(l) = cholesky(&m) {
            return l;
        }
    }
    eye(n)
}

/// Solve `L x = b` where `L` is lower-triangular.
pub fn solve_lower(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut x = vec![0.0; n];
    for i in 0..n {
        let mut s = b[i];
        for j in 0..i {
            s -= l[i][j] * x[j];
        }
        let d = l[i][i];
        x[i] = if d.abs() > 1e-300 { s / d } else { f64::NAN };
    }
    x
}

/// Solve `L x = b` where `L` is upper-triangular.
pub fn solve_upper(l: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= l[i][j] * x[j];
        }
        let d = l[i][i];
        x[i] = if d.abs() > 1e-300 { s / d } else { f64::NAN };
    }
    x
}

pub fn det(a: &[Vec<f64>]) -> f64 {
    let n = a.len();
    if n == 0 {
        return 1.0;
    }
    let mut m = a.to_vec();
    let mut sign = 1.0;
    for col in 0..n {
        let mut piv = col;
        let mut maxv = m[col][col].abs();
        for r in (col + 1)..n {
            if m[r][col].abs() > maxv {
                maxv = m[r][col].abs();
                piv = r;
            }
        }
        if maxv < 1e-300 {
            return 0.0;
        }
        if piv != col {
            m.swap(piv, col);
            sign = -sign;
        }
        let d = m[col][col];
        for r in (col + 1)..n {
            let f = m[r][col] / d;
            for c in col..n {
                m[r][c] -= f * m[col][c];
            }
        }
    }
    sign * (0..n).map(|i| m[i][i]).product::<f64>()
}

/// Compute `(sign, log|det(a)|)` via LU with partial pivoting without
/// multiplying pivots into a single `f64` (avoids overflow/underflow).
pub fn log_abs_det(a: &[Vec<f64>]) -> (f64, f64) {
    let n = a.len();
    if n == 0 {
        return (1.0, 0.0);
    }
    let mut m = a.to_vec();
    let mut sign = 1.0;
    let mut log_abs = 0.0;
    for col in 0..n {
        let mut piv = col;
        let mut maxv = m[col][col].abs();
        for r in (col + 1)..n {
            let av = m[r][col].abs();
            if av > maxv {
                maxv = av;
                piv = r;
            }
        }
        if maxv < 1e-300 || !maxv.is_finite() {
            return (0.0, f64::NEG_INFINITY);
        }
        if piv != col {
            m.swap(piv, col);
            sign = -sign;
        }
        let d = m[col][col];
        if d < 0.0 {
            sign = -sign;
        }
        log_abs += d.abs().ln();
        for r in (col + 1)..n {
            let f = m[r][col] / d;
            for c in col..n {
                m[r][c] -= f * m[col][c];
            }
        }
    }
    (sign, log_abs)
}

/// Natural log of `det(a)` for positive-determinant matrices.
/// Returns `f64::NEG_INFINITY` for singular matrices and `f64::NAN` when `det(a) < 0`.
pub fn log_det(a: &[Vec<f64>]) -> f64 {
    let (sign, log_abs) = log_abs_det(a);
    if sign > 0.0 {
        log_abs
    } else if sign < 0.0 {
        f64::NAN
    } else {
        f64::NEG_INFINITY
    }
}

/// Natural log of `det(a)` for symmetric positive-definite matrices via Cholesky.
/// Returns `None` if `a` is not positive definite.
pub fn log_det_pd(a: &[Vec<f64>]) -> Option<f64> {
    let l = cholesky(a)?;
    let mut s = 0.0;
    for (i, row) in l.iter().enumerate() {
        s += row[i].ln();
    }
    Some(2.0 * s)
}

/// Complete a partial set of orthonormal columns in `u` (`rows x cols`, `cols <= rows`)
/// so that every column has unit norm and columns are mutually orthogonal.
fn complete_orthonormal_cols(u: &mut Mat, rows: usize, cols: usize, valid: &[bool]) {
    for j in 0..cols {
        if valid[j] {
            continue;
        }
        let mut chosen = false;
        for cand in 0..rows {
            let mut v = vec![0.0; rows];
            v[cand] = 1.0;
            for pass in 0..2 {
                let _ = pass;
                for prev in 0..cols {
                    if prev == j || (!valid[prev] && prev > j) {
                        continue;
                    }
                    let dot: f64 = (0..rows).map(|i| v[i] * u[i][prev]).sum();
                    for i in 0..rows {
                        v[i] -= dot * u[i][prev];
                    }
                }
            }
            let norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm > 1e-8 {
                for i in 0..rows {
                    u[i][j] = v[i] / norm;
                }
                chosen = true;
                break;
            }
        }
        if !chosen && j < rows {
            u[j][j] = 1.0;
        }
    }
}

/// Thin SVD `A = U * diag(s) * V^T` with rank-complete orthonormal bases
/// (so `U^T U = I` and `V^T V = I` even when `A` is rank-deficient).
pub fn svd_rect(a: &Mat) -> (Mat, Vec<f64>, Mat) {
    let rows = a.len();
    let cols = a.first().map_or(0, Vec::len);
    if rows == 0 || cols == 0 {
        return (eye(rows), vec![], eye(cols));
    }
    if rows >= cols {
        let at = transpose(a);
        let ata = matmul(&at, a);
        let (evals, v) = eigen_symmetric(&ata);
        let s: Vec<f64> = evals.iter().map(|&x| x.max(0.0).sqrt()).collect();
        let av = matmul(a, &v);
        let mut u = zeros(rows, cols);
        let mut valid = vec![false; cols];
        for j in 0..cols {
            if s[j] > 1e-12 {
                for i in 0..rows {
                    u[i][j] = av[i][j] / s[j];
                }
                valid[j] = true;
            }
        }
        complete_orthonormal_cols(&mut u, rows, cols, &valid);
        let vt = transpose(&v);
        (u, s, vt)
    } else {
        let aat = matmul(a, &transpose(a));
        let (evals, u) = eigen_symmetric(&aat);
        let s: Vec<f64> = evals.iter().map(|&x| x.max(0.0).sqrt()).collect();
        let atu = matmul(&transpose(a), &u);
        let mut v = zeros(cols, rows);
        let mut valid = vec![false; rows];
        for j in 0..rows {
            if s[j] > 1e-12 {
                for i in 0..cols {
                    v[i][j] = atu[i][j] / s[j];
                }
                valid[j] = true;
            }
        }
        complete_orthonormal_cols(&mut v, cols, rows, &valid);
        let vt = transpose(&v);
        (u, s, vt)
    }
}

/// Pair `(eigenvalues descending, eigenvectors as columns)` of a symmetric matrix.
pub fn eigen_symmetric(a: &[Vec<f64>]) -> (Vec<f64>, Mat) {
    let (vals, vecs) = jacobi_eigen_symmetric(a);
    (vals, vecs)
}

/// Generalized symmetric eigenproblem `A v = lambda B v`, with `B` positive
/// definite. Returns eigenvalues sorted descending and eigenvectors as columns.
pub fn generalized_eigen_symmetric(a: &[Vec<f64>], b: &[Vec<f64>]) -> (Vec<f64>, Mat) {
    let n = a.len();
    let Some(l) = cholesky(b) else {
        return (vec![0.0; n], eye(n));
    };
    // C = L^{-1} A L^{-T}
    let mut inv_l_t = zeros(n, n);
    // compute L^{-1} by solving for each column
    for j in 0..n {
        let mut e = vec![0.0; n];
        e[j] = 1.0;
        let col = solve_lower(&l, &e);
        for i in 0..n {
            inv_l_t[i][j] = col[i];
        }
    }
    // L^{-1} A L^{-T} = M * A * M^T where M = L^{-1}
    let ma = matmul(&inv_l_t, a);
    let c = matmul(&ma, &transpose(&inv_l_t));
    let mut cs = c.clone();
    for i in 0..n {
        for j in (i + 1)..n {
            let avg = 0.5 * (cs[i][j] + cs[j][i]);
            cs[i][j] = avg;
            cs[j][i] = avg;
        }
    }
    let (vals, u) = eigen_symmetric(&cs);
    // v = L^{-T} u = solve_upper(L^T, u)
    let lt = transpose(&l);
    let mut vecs = zeros(n, n);
    for k in 0..n {
        let uk: Vec<f64> = (0..n).map(|i| u[i][k]).collect();
        let vk = solve_upper(&lt, &uk);
        for i in 0..n {
            vecs[i][k] = vk[i];
        }
    }
    (vals, vecs)
}

/// Deterministic sign convention used by Stata for eigenvectors/loadings:
/// flip each column so its sum is nonnegative.
pub fn canonicalize_eigenvectors(v: &mut Mat) {
    let p = v.len();
    if p == 0 {
        return;
    }
    let k = v[0].len();
    for j in 0..k {
        let s: f64 = (0..p).map(|i| v[i][j]).sum();
        if s < 0.0 {
            for row in v.iter_mut().take(p) {
                row[j] = -row[j];
            }
        }
    }
}

/// Covariance/correlation summaries over complete rows.
#[derive(Debug, Clone)]
pub struct MomentData {
    pub n: usize,
    pub means: Vec<f64>,
    pub cov: Mat,
    pub corr: Mat,
    pub sds: Vec<f64>,
}

pub fn pair_moments(rows: &[Vec<f64>]) -> MomentData {
    let p = rows.first().map_or(0, Vec::len);
    let n = rows.len();
    let mut means = vec![0.0; p];
    for r in rows {
        for j in 0..p {
            means[j] += r[j];
        }
    }
    for m in &mut means {
        *m /= n as f64;
    }
    let mut cov = zeros(p, p);
    for r in rows {
        for i in 0..p {
            let di = r[i] - means[i];
            for j in 0..p {
                cov[i][j] += di * (r[j] - means[j]);
            }
        }
    }
    let denom = (n.saturating_sub(1)).max(1) as f64;
    for i in 0..p {
        for j in 0..p {
            cov[i][j] /= denom;
        }
    }
    let sds: Vec<f64> = (0..p).map(|i| cov[i][i].max(0.0).sqrt()).collect();
    let mut corr = zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            corr[i][j] = if i == j {
                1.0
            } else if sds[i] > 0.0 && sds[j] > 0.0 {
                cov[i][j] / (sds[i] * sds[j])
            } else {
                0.0
            };
        }
    }
    MomentData { n, means, cov, corr, sds }
}

/// Standard-normal quantile used by confidence intervals.
pub fn z_crit(level_percent: f64) -> f64 {
    crate::regression::normal_inv_cdf(0.5 + level_percent / 200.0)
}

/// Chi-square quantile by bisection using survival function `chi2_sf`
/// (avoids cancellation when `p` is close to 1).
pub fn chi2_ppf(p: f64, df: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    let tail = 1.0 - p;
    let mut lo = 0.0;
    let mut hi = (df + 20.0 * (df.sqrt() + 1.0)).max(1.0);
    while chi2_sf(hi, df) > tail {
        hi *= 2.0;
        if hi > 1e12 {
            break;
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if chi2_sf(mid, df) > tail {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}


/// Multivariate normal log-density up to the normalizing constant.
pub fn mn_loglik_const(p: usize, n: usize, logdet_sigma: f64) -> f64 {
    -0.5 * (n as f64) * ((p as f64) * (2.0 * std::f64::consts::PI).ln() + logdet_sigma)
}

/// Determinant of a correlation matrix, returning 0 when singular.
pub fn corr_det(corr: &[Vec<f64>]) -> f64 {
    det(corr)
}

/// Squared multiple correlations (SMC) of each variable with the others.
/// Returns `R^2_j = 1 - 1 / (R^{-1})_{jj}`.
pub fn smc_from_corr(corr: &[Vec<f64>]) -> Vec<f64> {
    let p = corr.len();
    let inv = inverse(corr).unwrap_or_else(|_| eye(p));
    (0..p)
        .map(|j| {
            let d = inv[j][j];
            if d > 0.0 {
                (1.0 - 1.0 / d).clamp(0.0, 1.0)
            } else {
                0.0
            }
        })
        .collect()
}

/// Solve a linear system `A x = b` through `invert_matrix`.
pub fn solve_linear(a: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    match inverse(a) {
        Ok(inv) => matvec(&inv, b),
        Err(_) => vec![f64::NAN; b.len()],
    }
}

/// Simple stable sort of f64 values.
pub fn sorted_f64(vals: &[f64]) -> Vec<f64> {
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    v
}

/// Compute ranks (1-based, average ranks for ties).
pub fn ranks(vals: &[f64]) -> Vec<f64> {
    let n = vals.len();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
    let mut out = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && vals[order[j]] == vals[order[i]] {
            j += 1;
        }
        let avg = ((i + 1 + j) as f64) / 2.0;
        for k in i..j {
            out[order[k]] = avg;
        }
        i = j;
    }
    out
}

/// Group rows by discrete keys preserving first-seen order.
pub fn group_rows(keys: &[String]) -> (Vec<String>, Vec<Vec<usize>>) {
    let mut order: Vec<String> = Vec::new();
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    for (r, k) in keys.iter().enumerate() {
        if let Some(&gi) = index.get(k) {
            groups[gi].push(r);
        } else {
            let gi = order.len();
            index.insert(k.clone(), gi);
            order.push(k.clone());
            groups.push(vec![r]);
        }
    }
    (order, groups)
}

/// Format helper: Stata's compact general number formatting used in tables.
pub fn fmt(x: f64, digits: usize) -> String {
    if x.is_nan() {
        return ".".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let s = format!("{:.*}", digits, x);
    if let Some(rest) = s.strip_prefix("0.") {
        format!(".{rest}")
    } else if let Some(rest) = s.strip_prefix("-0.") {
        format!("-.{rest}")
    } else {
        s
    }
}

/// Convert row-major dense matrix to StataMatrix with dimension validation.
pub fn to_stata_matrix(r: usize, c: usize, data: &[Vec<f64>]) -> crate::matrix::StataMatrix {
    assert!(
        data.len() >= r,
        "to_stata_matrix: expected at least {r} rows, got {}",
        data.len()
    );
    let mut flat = Vec::with_capacity(r * c);
    for (i, row) in data.iter().take(r).enumerate() {
        assert!(
            row.len() == c,
            "to_stata_matrix: row {i} has length {}, expected {c}",
            row.len()
        );
        flat.extend_from_slice(row);
    }
    crate::matrix::StataMatrix::new(r, c, flat)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn svd_rect_reconstructs_rectangular_matrix() {
        let a = vec![vec![3.0, 2.0, 2.0], vec![2.0, 3.0, -2.0]];
        let (u, s, vt) = svd_rect(&a);
        let mut s_mat = zeros(u[0].len(), vt.len());
        for (i, &sv) in s.iter().enumerate() {
            s_mat[i][i] = sv;
        }
        let rec = matmul(&matmul(&u, &s_mat), &vt);
        for i in 0..a.len() {
            for j in 0..a[0].len() {
                assert!((a[i][j] - rec[i][j]).abs() < 1e-8);
            }
        }
    }

    #[test]
    fn log_det_rejects_negative_det_and_matches_pd() {
        let pd = vec![vec![4.0, 1.0], vec![1.0, 3.0]];
        let expected = (11.0_f64).ln();
        assert!((log_det(&pd) - expected).abs() < 1e-10);
        assert!((log_det_pd(&pd).unwrap() - expected).abs() < 1e-10);
        let neg = vec![vec![1.0, 0.0], vec![0.0, -2.0]];
        assert!(log_det(&neg).is_nan());
        assert!(log_det_pd(&neg).is_none());
    }

    #[test]
    fn chi2_ppf_inverts_chi2_sf() {
        for &df in &[1.0, 5.0, 12.0] {
            for &p in &[0.5, 0.9, 0.95, 0.99] {
                let x = chi2_ppf(p, df);
                let cdf = 1.0 - crate::regression::chi2_sf(x, df);
                assert!((cdf - p).abs() < 1e-5, "df={df} p={p} got={cdf}");
            }
        }
    }

    #[test]
    fn generalized_eigen_handles_spd_pair() {
        let h = vec![vec![6.0, 2.0], vec![2.0, 4.0]];
        let e = vec![vec![2.0, 0.0], vec![0.0, 2.0]];
        let (vals, _) = generalized_eigen_symmetric(&h, &e);
        // Eigenvalues of E^-1 H = [[3, 1], [1, 2]] are (5 +/- sqrt(5))/2
        let l1 = 0.5 * (5.0 + 5.0_f64.sqrt());
        let l2 = 0.5 * (5.0 - 5.0_f64.sqrt());
        assert!((vals[0] - l1).abs() < 1e-9);
        assert!((vals[1] - l2).abs() < 1e-9);
    }
}
