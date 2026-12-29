//! Mata builtin functions (matrix algebra, statistics, strings, ordering).

#![allow(clippy::needless_range_loop)]

use super::interp::{Host, Mata};
use super::ops;
use super::value::{fix, is_miss, Mat, SMat, Value, MISSING};
use crate::errors::rc_err;
use crate::output::println;
use crate::regression::{chi2_sf, normal_cdf, normal_inv_cdf, t_inv_two_sided, t_two_sided_p};

type R<T> = Result<T, String>;

fn nargs(name: &str, vals: &[Value], lo: usize, hi: usize) -> R<()> {
    if vals.len() < lo || vals.len() > hi {
        return Err(rc_err(
            3001,
            format!("{name}(): {} arguments passed, {lo} to {hi} expected", vals.len()),
        ));
    }
    Ok(())
}

fn real<'a>(name: &str, vals: &'a [Value], i: usize) -> R<&'a Mat> {
    vals.get(i)
        .ok_or_else(|| rc_err(3001, format!("{name}(): missing argument {}", i + 1)))?
        .mat()
}

fn num(name: &str, vals: &[Value], i: usize) -> R<f64> {
    vals.get(i)
        .ok_or_else(|| rc_err(3001, format!("{name}(): missing argument {}", i + 1)))?
        .num()
}

fn text(name: &str, vals: &[Value], i: usize) -> R<String> {
    vals.get(i)
        .ok_or_else(|| rc_err(3001, format!("{name}(): missing argument {}", i + 1)))?
        .text()
}

fn dim(name: &str, v: f64) -> R<usize> {
    if is_miss(v) || v < 0.0 {
        return Err(rc_err(3300, format!("{name}(): invalid dimension")));
    }
    Ok(v.round() as usize)
}

pub fn map_real(m: &Mat, f: impl Fn(f64) -> f64) -> Mat {
    Mat {
        r: m.r,
        c: m.c,
        d: m.d.iter().map(|&x| if is_miss(x) { MISSING } else { fix(f(x)) }).collect(),
    }
}

fn nonmissing(v: &[f64]) -> impl Iterator<Item = f64> + '_ {
    v.iter().copied().filter(|&x| !is_miss(x))
}

fn colwise(m: &Mat, f: impl Fn(Vec<f64>) -> f64) -> Mat {
    let mut d = Vec::with_capacity(m.c);
    for j in 0..m.c {
        d.push(f(m.col_vec(j)));
    }
    Mat { r: 1, c: m.c, d }
}

fn rowwise(m: &Mat, f: impl Fn(&[f64]) -> f64) -> Mat {
    let mut d = Vec::with_capacity(m.r);
    for i in 0..m.r {
        d.push(f(m.row_vec(i)));
    }
    Mat { r: m.r, c: 1, d }
}

fn sum_nm(v: &[f64]) -> f64 {
    nonmissing(v).sum()
}

fn min_nm(v: &[f64]) -> f64 {
    nonmissing(v).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |y| y.min(x)))).unwrap_or(MISSING)
}

fn max_nm(v: &[f64]) -> f64 {
    nonmissing(v).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |y| y.max(x)))).unwrap_or(MISSING)
}

/// Sort row order: columns `cols` (negative = descending), stable.
fn order_rows(m: &Mat, cols: &[isize]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..m.r).collect();
    idx.sort_by(|&a, &b| {
        for &c in cols {
            let j = (c.unsigned_abs()) - 1;
            let (x, y) = (m.at(a, j), m.at(b, j));
            let ord = x.partial_cmp(&y).unwrap_or(std::cmp::Ordering::Equal);
            let ord = if c < 0 { ord.reverse() } else { ord };
            if ord != std::cmp::Ordering::Equal {
                return ord;
            }
        }
        std::cmp::Ordering::Equal
    });
    idx
}

fn order_rows_str(m: &SMat, cols: &[isize]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..m.r).collect();
    idx.sort_by(|&a, &b| {
        for &c in cols {
            let j = (c.unsigned_abs()) - 1;
            let ord = m.d[a * m.c + j].cmp(&m.d[b * m.c + j]);
            let ord = if c < 0 { ord.reverse() } else { ord };
            if ord != std::cmp::Ordering::Equal {
                return ord;
            }
        }
        std::cmp::Ordering::Equal
    });
    idx
}

fn sort_cols(spec: Option<&Value>, ncols: usize) -> R<Vec<isize>> {
    match spec {
        None => Ok((1..=ncols as isize).collect()),
        Some(v) => {
            let m = v.mat()?;
            let mut out = Vec::new();
            for &x in &m.d {
                let k = x.round() as isize;
                if k == 0 || k.unsigned_abs() > ncols {
                    return Err(rc_err(3300, "sort: column index out of range"));
                }
                out.push(k);
            }
            Ok(out)
        }
    }
}

pub fn cholesky_decomp(a: &Mat) -> R<Mat> {
    if a.r != a.c {
        return Err(rc_err(3205, "cholesky(): square matrix required"));
    }
    let n = a.r;
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = 0.5 * (a.at(i, j) + a.at(j, i));
            if is_miss(sum) {
                return Ok(Mat::filled(n, n, MISSING));
            }
            for k in 0..j {
                sum -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if sum <= 0.0 {
                    // Match Stata: cholesky() returns matrix of missings if not positive definite.
                    return Ok(Mat::filled(n, n, MISSING));
                }
                l[i * n + j] = sum.sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    Ok(Mat { r: n, c: n, d: l })
}

pub fn det_lu(a: &Mat) -> R<f64> {
    if a.r != a.c {
        return Err(rc_err(3205, "det(): square matrix required"));
    }
    let n = a.r;
    if n == 0 {
        return Ok(1.0);
    }
    if a.d.iter().any(|&x| is_miss(x)) {
        return Ok(MISSING);
    }
    let mut m = a.d.clone();
    let mut sign = 1.0;
    for k in 0..n {
        let mut piv = k;
        let mut max_v = m[k * n + k].abs();
        for i in (k + 1)..n {
            let v = m[i * n + k].abs();
            if v > max_v {
                max_v = v;
                piv = i;
            }
        }
        if max_v == 0.0 {
            return Ok(0.0);
        }
        if piv != k {
            for j in 0..n {
                m.swap(k * n + j, piv * n + j);
            }
            sign = -sign;
        }
        let diag = m[k * n + k];
        for i in (k + 1)..n {
            let factor = m[i * n + k] / diag;
            for j in (k + 1)..n {
                m[i * n + j] -= factor * m[k * n + j];
            }
        }
    }
    let prod: f64 = (0..n).map(|i| m[i * n + i]).product();
    Ok(fix(sign * prod))
}

/// Householder QR decomposition: `A = Q * R` (reduced/thin `m x p` and `p x n`).
pub fn qrd_decomp(a: &Mat) -> R<(Mat, Mat)> {
    let (m, n) = (a.r, a.c);
    if m == 0 || n == 0 {
        return Ok((Mat::empty(), Mat::empty()));
    }
    let p = m.min(n);
    let mut r = a.d.clone();
    let mut q = vec![0.0; m * m];
    for i in 0..m {
        q[i * m + i] = 1.0;
    }
    for k in 0..p {
        let mut scale = 0.0_f64;
        for i in k..m {
            let ax = r[i * n + k].abs();
            if ax > scale {
                scale = ax;
            }
        }
        if scale == 0.0 {
            continue;
        }
        let mut v = vec![0.0; m - k];
        let mut norm_sq = 0.0;
        for i in k..m {
            let s = r[i * n + k] / scale;
            v[i - k] = s;
            norm_sq += s * s;
        }
        let norm = norm_sq.sqrt();
        let sign = if v[0] >= 0.0 { 1.0 } else { -1.0 };
        v[0] += sign * norm;
        let vnorm_sq: f64 = v.iter().map(|x| x * x).sum();
        if vnorm_sq == 0.0 {
            continue;
        }
        let beta = 2.0 / vnorm_sq;
        for j in k..n {
            let mut dot = 0.0;
            for i in k..m {
                dot += v[i - k] * r[i * n + j];
            }
            let s = beta * dot;
            for i in k..m {
                r[i * n + j] -= s * v[i - k];
            }
        }
        for i in 0..m {
            let mut dot = 0.0;
            for j in k..m {
                dot += q[i * m + j] * v[j - k];
            }
            let s = beta * dot;
            for j in k..m {
                q[i * m + j] -= s * v[j - k];
            }
        }
    }
    // Stata [M-5] qrd() returns full Q (m x m orthogonal) and R (m x n upper triangular).
    let mut r_clean = vec![0.0; m * n];
    for i in 0..p {
        for j in i..n {
            r_clean[i * n + j] = r[i * n + j];
        }
    }
    Ok((Mat { r: m, c: m, d: q }, Mat { r: m, c: n, d: r_clean }))
}

/// Cyclic Jacobi symmetric eigendecomposition sorted descending by eigenvalue.
/// Returns `(eigenvectors_as_columns, eigenvalues_row_vector)` matching Stata's `symeigensystem()`.
pub fn symeigen_decomp(a: &Mat) -> R<(Mat, Mat)> {
    if a.r != a.c {
        return Err(rc_err(3205, "symeigensystem(): square matrix required"));
    }
    let n = a.r;
    if n == 0 {
        return Ok((Mat::empty(), Mat::row(vec![])));
    }
    let mut m = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..n {
            let val = 0.5 * (a.at(i, j) + a.at(j, i));
            if is_miss(val) {
                return Ok((Mat::filled(n, n, MISSING), Mat::filled(1, n, MISSING)));
            }
            m[i * n + j] = val;
        }
    }
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let scale = m.iter().map(|x| x.abs()).fold(0.0f64, f64::max).max(1.0);
    for _sweep in 0..100 {
        let mut max_off = 0.0f64;
        for p in 0..n {
            for q in (p + 1)..n {
                max_off = max_off.max(m[p * n + q].abs());
            }
        }
        if max_off <= 1e-15 * scale {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = m[p * n + q];
                if apq.abs() <= 1e-16 * scale {
                    continue;
                }
                let app = m[p * n + p];
                let aqq = m[q * n + q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                m[p * n + p] = app - t * apq;
                m[q * n + q] = aqq + t * apq;
                m[p * n + q] = 0.0;
                m[q * n + p] = 0.0;
                for i in 0..n {
                    if i != p && i != q {
                        let ip = m[i * n + p];
                        let iq = m[i * n + q];
                        m[i * n + p] = c * ip - s * iq;
                        m[p * n + i] = m[i * n + p];
                        m[i * n + q] = s * ip + c * iq;
                        m[q * n + i] = m[i * n + q];
                    }
                }
                for i in 0..n {
                    let ip = v[i * n + p];
                    let iq = v[i * n + q];
                    v[i * n + p] = c * ip - s * iq;
                    v[i * n + q] = s * ip + c * iq;
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| {
        m[j * n + j].partial_cmp(&m[i * n + i]).unwrap_or(std::cmp::Ordering::Equal)
    });
    let evals: Vec<f64> = order.iter().map(|&j| m[j * n + j]).collect();
    let mut vecs = vec![0.0; n * n];
    for i in 0..n {
        for (col, &orig_col) in order.iter().enumerate() {
            vecs[i * n + col] = v[i * n + orig_col];
        }
    }
    Ok((Mat { r: n, c: n, d: vecs }, Mat::row(evals)))
}

/// General square-matrix eigendecomposition (`[M-5] eigensystem()`), sorted descending by `|lambda|`.
/// Uses Householder reduction to upper Hessenberg form followed by Francis double-shift QR iteration
/// to real Schur form and back-substitution for eigenvectors.
pub fn eigen_decomp(a: &Mat) -> R<(Mat, Mat)> {
    if a.r != a.c {
        return Err(rc_err(3205, "eigensystem(): square matrix required"));
    }
    let n = a.r;
    if n == 0 {
        return Ok((Mat::empty(), Mat::row(vec![])));
    }
    if a.d.iter().any(|&x| is_miss(x)) {
        return Ok((Mat::filled(n, n, MISSING), Mat::filled(1, n, MISSING)));
    }
    if n == 1 {
        return Ok((Mat::scalar(1.0), Mat::scalar(a.d[0])));
    }
    let scale = a.d.iter().map(|x| x.abs()).fold(0.0f64, f64::max).max(1.0);
    let mut sym = true;
    'sym_chk: for i in 0..n {
        for j in (i + 1)..n {
            if (a.at(i, j) - a.at(j, i)).abs() > 1e-12 * scale {
                sym = false;
                break 'sym_chk;
            }
        }
    }
    if sym {
        let (vecs, vals) = symeigen_decomp(a)?;
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| {
            vals.d[j]
                .abs()
                .total_cmp(&vals.d[i].abs())
                .then_with(|| vals.d[j].total_cmp(&vals.d[i]))
        });
        let evals: Vec<f64> = order.iter().map(|&j| vals.d[j]).collect();
        let mut evecs = vec![0.0; n * n];
        for (col, &j) in order.iter().enumerate() {
            for i in 0..n {
                evecs[i * n + col] = vecs.at(i, j);
            }
        }
        return Ok((Mat { r: n, c: n, d: evecs }, Mat::row(evals)));
    }

    // 1. Householder reduction to upper Hessenberg form: H = Q^T A Q
    let mut h = a.d.clone();
    let mut q = vec![0.0; n * n];
    for i in 0..n {
        q[i * n + i] = 1.0;
    }
    for k in 0..n.saturating_sub(2) {
        let mut norm_sq = 0.0;
        for i in (k + 1)..n {
            norm_sq += h[i * n + k] * h[i * n + k];
        }
        let norm = norm_sq.sqrt();
        if norm <= 1e-15 * scale {
            continue;
        }
        let alpha = if h[(k + 1) * n + k] >= 0.0 { -norm } else { norm };
        let r_len = n - (k + 1);
        let mut u = vec![0.0; r_len];
        u[0] = h[(k + 1) * n + k] - alpha;
        for i in 1..r_len {
            u[i] = h[(k + 1 + i) * n + k];
        }
        let u_norm_sq: f64 = u.iter().map(|x| x * x).sum();
        if u_norm_sq <= 1e-30 {
            continue;
        }
        let beta = 2.0 / u_norm_sq;
        for j in k..n {
            let mut dot = 0.0;
            for i in 0..r_len {
                dot += u[i] * h[(k + 1 + i) * n + j];
            }
            let f = beta * dot;
            for i in 0..r_len {
                h[(k + 1 + i) * n + j] -= f * u[i];
            }
        }
        for i in 0..n {
            let mut dot = 0.0;
            for j in 0..r_len {
                dot += h[i * n + (k + 1 + j)] * u[j];
            }
            let f = beta * dot;
            for j in 0..r_len {
                h[i * n + (k + 1 + j)] -= f * u[j];
            }
        }
        for i in 0..n {
            let mut dot = 0.0;
            for j in 0..r_len {
                dot += q[i * n + (k + 1 + j)] * u[j];
            }
            let f = beta * dot;
            for j in 0..r_len {
                q[i * n + (k + 1 + j)] -= f * u[j];
            }
        }
        for i in (k + 2)..n {
            h[i * n + k] = 0.0;
        }
    }

    // 2. Francis double-shift QR iteration to upper quasi-triangular real Schur form
    let eps = 1e-14;
    let mut hi = n - 1;
    let mut iter_count = 0usize;
    let mut total_iters = 0usize;
    let max_total = 60 * n + 200;
    while hi > 0 && total_iters < max_total {
        total_iters += 1;
        let mut l = hi;
        while l > 0 {
            let s = h[(l - 1) * n + (l - 1)].abs() + h[l * n + l].abs();
            let thresh = eps * if s > 0.0 { s } else { scale };
            if h[l * n + (l - 1)].abs() <= thresh {
                h[l * n + (l - 1)] = 0.0;
                break;
            }
            l -= 1;
        }
        if l == hi {
            hi = hi.saturating_sub(1);
            iter_count = 0;
            continue;
        }
        if l + 1 == hi {
            let a11 = h[l * n + l];
            let a12 = h[l * n + hi];
            let a21 = h[hi * n + l];
            let a22 = h[hi * n + hi];
            let tr = a11 + a22;
            let det = a11 * a22 - a12 * a21;
            let disc = tr * tr - 4.0 * det;
            if disc >= 0.0 {
                let sd = disc.sqrt();
                let lam = if tr >= 0.0 { 0.5 * (tr + sd) } else { 0.5 * (tr - sd) };
                let x = a11 - lam;
                let y = a21;
                let r = x.hypot(y);
                if r > 0.0 {
                    let c = x / r;
                    let s = y / r;
                    for j in l..n {
                        let t1 = h[l * n + j];
                        let t2 = h[hi * n + j];
                        h[l * n + j] = c * t1 + s * t2;
                        h[hi * n + j] = -s * t1 + c * t2;
                    }
                    for i in 0..=hi {
                        let t1 = h[i * n + l];
                        let t2 = h[i * n + hi];
                        h[i * n + l] = c * t1 + s * t2;
                        h[i * n + hi] = -s * t1 + c * t2;
                    }
                    for i in 0..n {
                        let t1 = q[i * n + l];
                        let t2 = q[i * n + hi];
                        q[i * n + l] = c * t1 + s * t2;
                        q[i * n + hi] = -s * t1 + c * t2;
                    }
                    h[hi * n + l] = 0.0;
                }
            }
            if hi <= 1 {
                break;
            }
            hi -= 2;
            iter_count = 0;
            continue;
        }
        iter_count += 1;
        let (s, t) = if iter_count.is_multiple_of(10) {
            let ex = h[hi * n + (hi - 1)].abs() + h[(hi - 1) * n + (hi - 2)].abs();
            (1.5 * ex, ex * ex)
        } else {
            let a11 = h[(hi - 1) * n + (hi - 1)];
            let a12 = h[(hi - 1) * n + hi];
            let a21 = h[hi * n + (hi - 1)];
            let a22 = h[hi * n + hi];
            (a11 + a22, a11 * a22 - a12 * a21)
        };
        let h00 = h[l * n + l];
        let h01 = h[l * n + (l + 1)];
        let h10 = h[(l + 1) * n + l];
        let h11 = h[(l + 1) * n + (l + 1)];
        let h21 = h[(l + 2) * n + (l + 1)];
        let mut x = h00 * h00 + h01 * h10 - s * h00 + t;
        let mut y = h10 * (h00 + h11 - s);
        let mut z = h10 * h21;
        for k in l..hi {
            let last = k + 2 > hi;
            let len = if last { 2 } else { 3 };
            let mut v = if last { vec![x, y] } else { vec![x, y, z] };
            let vnorm: f64 = v.iter().map(|e| e * e).sum::<f64>().sqrt();
            if vnorm > 0.0 {
                let sign = if v[0] >= 0.0 { 1.0 } else { -1.0 };
                v[0] += sign * vnorm;
                let v2: f64 = v.iter().map(|e| e * e).sum();
                if v2 > 0.0 {
                    let beta = 2.0 / v2;
                    let col_start = k.saturating_sub(1).max(l);
                    for j in col_start..n {
                        let mut dot = 0.0;
                        for r in 0..len {
                            dot += v[r] * h[(k + r) * n + j];
                        }
                        let f = beta * dot;
                        for r in 0..len {
                            h[(k + r) * n + j] -= f * v[r];
                        }
                    }
                    let row_end = (k + len).min(hi);
                    for i in 0..=row_end {
                        let mut dot = 0.0;
                        for r in 0..len {
                            dot += h[i * n + (k + r)] * v[r];
                        }
                        let f = beta * dot;
                        for r in 0..len {
                            h[i * n + (k + r)] -= f * v[r];
                        }
                    }
                    for i in 0..n {
                        let mut dot = 0.0;
                        for r in 0..len {
                            dot += q[i * n + (k + r)] * v[r];
                        }
                        let f = beta * dot;
                        for r in 0..len {
                            q[i * n + (k + r)] -= f * v[r];
                        }
                    }
                }
            }
            if k + 1 < hi {
                x = h[(k + 1) * n + k];
                y = h[(k + 2) * n + k];
                z = if k + 3 <= hi { h[(k + 3) * n + k] } else { 0.0 };
            }
        }
    }

    // 3. Extract eigenvalues and eigenvectors from real Schur form T = h, Q = q
    let mut eigs: Vec<(f64, f64, Vec<f64>)> = Vec::with_capacity(n);
    let mut p = 0usize;
    while p < n {
        if p + 1 < n && h[(p + 1) * n + p].abs() > 1e-12 * scale {
            let a11 = h[p * n + p];
            let a12 = h[p * n + (p + 1)];
            let a21 = h[(p + 1) * n + p];
            let a22 = h[(p + 1) * n + (p + 1)];
            let re = 0.5 * (a11 + a22);
            let disc = ((a11 - a22) * (a11 - a22) + 4.0 * a12 * a21).min(0.0);
            let im = 0.5 * (-disc).sqrt();
            let mut v1 = vec![0.0; n];
            let mut v2 = vec![0.0; n];
            for i in 0..n {
                v1[i] = q[i * n + p];
                v2[i] = q[i * n + (p + 1)];
            }
            eigs.push((re, im, v1));
            eigs.push((re, -im, v2));
            p += 2;
        } else {
            let lam = h[p * n + p];
            let mut y = vec![0.0; n];
            y[p] = 1.0;
            let mut i = p;
            while i > 0 {
                i -= 1;
                if i > 0 && h[i * n + (i - 1)].abs() > 1e-12 * scale {
                    let mut r1 = 0.0;
                    let mut r2 = 0.0;
                    for j in (i + 1)..=p {
                        r1 += h[(i - 1) * n + j] * y[j];
                        r2 += h[i * n + j] * y[j];
                    }
                    let m11 = h[(i - 1) * n + (i - 1)] - lam;
                    let m12 = h[(i - 1) * n + i];
                    let m21 = h[i * n + (i - 1)];
                    let m22 = h[i * n + i] - lam;
                    let det = m11 * m22 - m12 * m21;
                    if det.abs() > 1e-30 {
                        y[i - 1] = (-m22 * r1 + m12 * r2) / det;
                        y[i] = (m21 * r1 - m11 * r2) / det;
                    }
                    i -= 1;
                } else {
                    let mut rhs = 0.0;
                    for j in (i + 1)..=p {
                        rhs += h[i * n + j] * y[j];
                    }
                    let diag = h[i * n + i] - lam;
                    if diag.abs() > 1e-15 * scale {
                        y[i] = -rhs / diag;
                    } else {
                        y[i] = 0.0;
                    }
                }
            }
            let mut ev = vec![0.0; n];
            for r in 0..n {
                let mut sum = 0.0;
                for c in 0..=p {
                    sum += q[r * n + c] * y[c];
                }
                ev[r] = sum;
            }
            let norm: f64 = ev.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm > 0.0 {
                for x in &mut ev {
                    *x /= norm;
                }
            }
            eigs.push((lam, 0.0, ev));
            p += 1;
        }
    }

    eigs.sort_by(|a, b| {
        let ma = a.0.hypot(a.1);
        let mb = b.0.hypot(b.1);
        mb.total_cmp(&ma).then_with(|| b.0.total_cmp(&a.0))
    });
    let evals: Vec<f64> = eigs.iter().map(|e| e.0).collect();
    let mut evecs = vec![0.0; n * n];
    for (col, e) in eigs.iter().enumerate() {
        for i in 0..n {
            evecs[i * n + col] = e.2[i];
        }
    }
    Ok((Mat { r: n, c: n, d: evecs }, Mat::row(evals)))
}

/// Thin SVD via symmetric eigendecomposition: `A = U * diag(s) * Vt`, `s` descending colvector.
fn complete_orthonormal_cols(mut cols: Vec<Vec<f64>>, dim: usize) -> Vec<Vec<f64>> {
    // Re-orthogonalize existing valid columns and extend to a full orthonormal basis of R^dim.
    let mut basis: Vec<Vec<f64>> = Vec::with_capacity(dim);
    for mut col in cols.drain(..) {
        for b in &basis {
            let dot: f64 = col.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
            for (x, y) in col.iter_mut().zip(b.iter()) {
                *x -= dot * y;
            }
        }
        let nrm = col.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nrm > 1e-12 {
            for x in &mut col {
                *x /= nrm;
            }
            basis.push(col);
        }
    }
    for e_idx in 0..dim {
        if basis.len() >= dim {
            break;
        }
        let mut cand = vec![0.0; dim];
        cand[e_idx] = 1.0;
        for _ in 0..2 {
            for b in &basis {
                let dot: f64 = cand.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
                for (x, y) in cand.iter_mut().zip(b.iter()) {
                    *x -= dot * y;
                }
            }
        }
        let nrm = cand.iter().map(|x| x * x).sum::<f64>().sqrt();
        if nrm > 1e-12 {
            for x in &mut cand {
                *x /= nrm;
            }
            basis.push(cand);
        }
    }
    basis
}

/// Range-safe One-Sided Jacobi SVD for `m >= n` without forming `A'A`.
/// Preserves singular values down to `1e-300` and up to `1e+300` without squaring
/// the condition number.
fn jacobi_svd_tall(a: &Mat, full_u: bool) -> R<(Mat, Mat, Mat)> {
    let (m, n) = (a.r, a.c);
    let mut scale = 0.0_f64;
    for &x in &a.d {
        if is_miss(x) || !x.is_finite() {
            return Err(rc_err(3351, "svd(): missing or non-finite value"));
        }
        let ax = x.abs();
        if ax > scale {
            scale = ax;
        }
    }
    if scale == 0.0 {
        let u_cols = if full_u { m } else { n };
        let mut u_d = vec![0.0; m * u_cols];
        for i in 0..m.min(u_cols) {
            u_d[i * u_cols + i] = 1.0;
        }
        let mut vt_d = vec![0.0; n * n];
        for i in 0..n {
            vt_d[i * n + i] = 1.0;
        }
        return Ok((
            Mat { r: m, c: u_cols, d: u_d },
            Mat::col(vec![0.0; n]),
            Mat { r: n, c: n, d: vt_d },
        ));
    }

    // Store scaled columns of B = A / scale and V = I_n in column-major layout for fast rotations.
    let mut b_cols: Vec<Vec<f64>> = (0..n)
        .map(|j| (0..m).map(|i| a.at(i, j) / scale).collect())
        .collect();
    let mut v_cols: Vec<Vec<f64>> = (0..n)
        .map(|j| {
            let mut col = vec![0.0; n];
            col[j] = 1.0;
            col
        })
        .collect();

    for _sweep in 0..60 {
        let mut converged = true;
        for p in 0..n {
            for q in (p + 1)..n {
                let mut alpha = 0.0_f64;
                let mut beta = 0.0_f64;
                let mut gamma = 0.0_f64;
                for i in 0..m {
                    let bp = b_cols[p][i];
                    let bq = b_cols[q][i];
                    alpha += bp * bp;
                    beta += bq * bq;
                    gamma += bp * bq;
                }
                if gamma.abs() <= 1e-15 * (alpha * beta).sqrt() {
                    continue;
                }
                converged = false;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = if zeta >= 0.0 {
                    1.0 / (zeta + (1.0 + zeta * zeta).sqrt())
                } else {
                    -1.0 / (-zeta + (1.0 + zeta * zeta).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = c * t;
                for i in 0..m {
                    let bp = b_cols[p][i];
                    let bq = b_cols[q][i];
                    b_cols[p][i] = c * bp - s * bq;
                    b_cols[q][i] = s * bp + c * bq;
                }
                for i in 0..n {
                    let vp = v_cols[p][i];
                    let vq = v_cols[q][i];
                    v_cols[p][i] = c * vp - s * vq;
                    v_cols[q][i] = s * vp + c * vq;
                }
            }
        }
        if converged {
            break;
        }
    }

    let mut norms: Vec<(usize, f64)> = (0..n)
        .map(|j| {
            let nrm = b_cols[j].iter().map(|&x| x * x).sum::<f64>().sqrt();
            (j, nrm)
        })
        .collect();
    norms.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));

    let mut s_vals = Vec::with_capacity(n);
    let mut valid_u: Vec<Vec<f64>> = Vec::with_capacity(n);
    let mut vt_d = vec![0.0; n * n];
    for (rank_idx, &(orig_j, nrm)) in norms.iter().enumerate() {
        s_vals.push(scale * nrm);
        for i in 0..n {
            vt_d[rank_idx * n + i] = v_cols[orig_j][i];
        }
        if nrm > 0.0 {
            let u_col: Vec<f64> = b_cols[orig_j].iter().map(|&x| x / nrm).collect();
            valid_u.push(u_col);
        }
    }

    let target_u_cols = if full_u { m } else { n };
    let u_cols = complete_orthonormal_cols(valid_u, m);
    let mut u_d = vec![0.0; m * target_u_cols];
    for (j, col) in u_cols.iter().enumerate().take(target_u_cols) {
        for i in 0..m {
            u_d[i * target_u_cols + j] = col[i];
        }
    }
    Ok((
        Mat { r: m, c: target_u_cols, d: u_d },
        Mat::col(s_vals),
        Mat { r: n, c: n, d: vt_d },
    ))
}

pub fn fullsvd_decomp(a: &Mat) -> R<(Mat, Mat, Mat)> {
    let (m, n) = (a.r, a.c);
    if m == 0 || n == 0 {
        let u = Mat { r: m, c: m, d: (0..m * m).map(|idx| if idx / m == idx % m { 1.0 } else { 0.0 }).collect() };
        let vt = Mat { r: n, c: n, d: (0..n * n).map(|idx| if idx / n == idx % n { 1.0 } else { 0.0 }).collect() };
        return Ok((u, Mat::col(vec![]), vt));
    }
    if m >= n {
        jacobi_svd_tall(a, true)
    } else {
        let at = a.t();
        let (v_full, s, ut_full) = jacobi_svd_tall(&at, true)?;
        Ok((ut_full.t(), s, v_full.t()))
    }
}

pub fn svd_decomp(a: &Mat) -> R<(Mat, Mat, Mat)> {
    let (m, n) = (a.r, a.c);
    if m == 0 || n == 0 {
        return Ok((Mat::empty(), Mat::col(vec![]), Mat::empty()));
    }
    if m >= n {
        jacobi_svd_tall(a, false)
    } else {
        let at = a.t();
        let (vt_t, s, ut) = jacobi_svd_tall(&at, false)?;
        Ok((ut.t(), s, vt_t.t()))
    }
}

pub fn minmax_index(vec_v: &Value, k_raw: f64, is_max: bool) -> R<(Mat, Mat)> {
    let m = vec_v.mat()?;
    let mut pairs: Vec<(usize, f64)> = m
        .d
        .iter()
        .enumerate()
        .filter(|(_, &x)| !is_miss(x))
        .map(|(i, &x)| (i + 1, x))
        .collect();
    pairs.sort_by(|a, b| {
        let ord = a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal);
        if is_max { ord.reverse() } else { ord }.then_with(|| a.0.cmp(&b.0))
    });
    let k = if is_miss(k_raw) { 1 } else { k_raw.max(0.0) as usize };
    if pairs.is_empty() || k == 0 {
        return Ok((Mat::col(vec![]), Mat { r: 0, c: 2, d: vec![] }));
    }
    let take = k.min(pairs.len());
    // Include ties matching the k-th value (Mata minindex/maxindex semantics).
    let cutoff = pairs[take - 1].1;
    let mut end = take;
    while end < pairs.len() && pairs[end].1 == cutoff {
        end += 1;
    }
    let idx: Vec<f64> = pairs[..end].iter().map(|&(i, _)| i as f64).collect();
    let mut w = Vec::new();
    let mut s = 0usize;
    while s < end {
        let val = pairs[s].1;
        let mut e = s + 1;
        while e < end && pairs[e].1 == val {
            e += 1;
        }
        w.push((s + 1) as f64);
        w.push(e as f64);
        s = e;
    }
    let nr = w.len() / 2;
    Ok((Mat::col(idx), Mat { r: nr, c: 2, d: w }))
}

fn fft_radix2(buf: &mut [(f64, f64)], inverse: bool) {
    let n = buf.len();
    if n <= 1 {
        return;
    }
    if n.is_power_of_two() {
        // bit-reversal permutation
        let mut j = 0usize;
        for i in 1..n {
            let mut bit = n >> 1;
            while j & bit != 0 {
                j ^= bit;
                bit >>= 1;
            }
            j ^= bit;
            if i < j {
                buf.swap(i, j);
            }
        }
        let sign = if inverse { 1.0 } else { -1.0 };
        let mut len = 2usize;
        while len <= n {
            let ang = sign * 2.0 * std::f64::consts::PI / (len as f64);
            let (wlen_s, wlen_c) = ang.sin_cos();
            let half = len / 2;
            let mut i = 0usize;
            while i < n {
                let (mut wr, mut wi) = (1.0, 0.0);
                for k in 0..half {
                    let u = buf[i + k];
                    let t = buf[i + k + half];
                    let vr = wr * t.0 - wi * t.1;
                    let vi = wr * t.1 + wi * t.0;
                    buf[i + k] = (u.0 + vr, u.1 + vi);
                    buf[i + k + half] = (u.0 - vr, u.1 - vi);
                    let nwr = wr * wlen_c - wi * wlen_s;
                    wi = wr * wlen_s + wi * wlen_c;
                    wr = nwr;
                }
                i += len;
            }
            len <<= 1;
        }
    } else {
        let sign = if inverse { 1.0 } else { -1.0 };
        let mut out = vec![(0.0, 0.0); n];
        for (k, slot) in out.iter_mut().enumerate() {
            let mut sr = 0.0;
            let mut si = 0.0;
            for (j, &(xr, xi)) in buf.iter().enumerate() {
                let ang = sign * 2.0 * std::f64::consts::PI * ((j * k) as f64) / (n as f64);
                let (s, c) = ang.sin_cos();
                sr += xr * c - xi * s;
                si += xr * s + xi * c;
            }
            *slot = (sr, si);
        }
        buf.copy_from_slice(&out);
    }
    if inverse {
        let inv_n = 1.0 / (n as f64);
        for z in buf.iter_mut() {
            z.0 *= inv_n;
            z.1 *= inv_n;
        }
    }
}

fn fft_cmat(m: &super::value::CMat, inverse: bool) -> super::value::CMat {
    let mut d = m.d.clone();
    fft_radix2(&mut d, inverse);
    super::value::CMat { r: m.r, c: m.c, d }
}

pub fn collate_value(v: &Value, p: &Mat) -> R<Value> {
    let idx: Vec<usize> = p
        .d
        .iter()
        .map(|&x| (x.round() as usize).saturating_sub(1))
        .collect();
    match v {
        Value::Real(m) => {
            if idx.len() != m.r {
                return Err(rc_err(3200, "_collate(): permutation length mismatch"));
            }
            let mut d = Vec::with_capacity(m.d.len());
            for &r in &idx {
                if r >= m.r {
                    return Err(rc_err(3300, "_collate(): index out of range"));
                }
                d.extend_from_slice(&m.d[r * m.c..(r + 1) * m.c]);
            }
            Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
        }
        Value::Str(m) => {
            if idx.len() != m.r {
                return Err(rc_err(3200, "_collate(): permutation length mismatch"));
            }
            let mut d = Vec::with_capacity(m.d.len());
            for &r in &idx {
                if r >= m.r {
                    return Err(rc_err(3300, "_collate(): index out of range"));
                }
                d.extend_from_slice(&m.d[r * m.c..(r + 1) * m.c]);
            }
            Ok(Value::Str(SMat { r: m.r, c: m.c, d }))
        }
        _ => Err(rc_err(3250, "_collate(): matrix expected")),
    }
}

pub fn sort_value(v: &Value, spec: Option<&Value>) -> R<Value> {
    match v {
        Value::Real(m) => {
            let cols = sort_cols(spec, m.c)?;
            let idx = order_rows(m, &cols);
            Ok(Value::Real(ops::index_real(m, &ops::Idx::List(idx), &ops::Idx::All)))
        }
        Value::Str(m) => {
            let cols = sort_cols(spec, m.c)?;
            let idx = order_rows_str(m, &cols);
            Ok(Value::Str(ops::index_str(m, &ops::Idx::List(idx), &ops::Idx::All)))
        }
        _ => Err(rc_err(3250, "sort(): type mismatch")),
    }
}

/// Stata-style `invsym`: symmetric sweep operator; a (near-)zero pivot marks a collinear
/// row/column, which is zeroed out in the result (as Stata does).
pub fn invsym(a: &Mat) -> R<Mat> {
    if a.r != a.c {
        return Err(rc_err(3200, "invsym(): matrix not square"));
    }
    let n = a.r;
    let mut m = a.d.clone();
    let tol = 1e-13;
    let scale: Vec<f64> = (0..n).map(|i| a.at(i, i).abs()).collect();
    for k in 0..n {
        let piv = m[k * n + k];
        if is_miss(piv) || piv.abs() <= tol * scale[k].max(1e-300) || piv.abs() < 1e-300 {
            for j in 0..n {
                m[k * n + j] = 0.0;
                m[j * n + k] = 0.0;
            }
            continue;
        }
        let inv = 1.0 / piv;
        let row: Vec<f64> = (0..n).map(|j| m[k * n + j]).collect();
        let col: Vec<f64> = (0..n).map(|i| m[i * n + k]).collect();
        for i in 0..n {
            if i == k {
                continue;
            }
            for j in 0..n {
                if j == k {
                    continue;
                }
                m[i * n + j] -= col[i] * row[j] * inv;
            }
        }
        for j in 0..n {
            if j != k {
                m[k * n + j] = row[j] * inv;
            }
        }
        for i in 0..n {
            if i != k {
                m[i * n + k] = -col[i] * inv;
            }
        }
        m[k * n + k] = inv;
    }
    // symmetrise
    for i in 0..n {
        for j in 0..i {
            let v = 0.5 * (m[i * n + j] + m[j * n + i]);
            m[i * n + j] = v;
            m[j * n + i] = v;
        }
    }
    Ok(Mat { r: n, c: n, d: m })
}

fn cross_mats(a: &Mat, ac: bool, w: Option<&Mat>, b: &Mat, bc: bool) -> R<Mat> {
    let n = if a.d.len() == 1 && !ac && b.r > 1 {
        b.r
    } else {
        a.r
    };
    let a_bcast = a.d.len() == 1 && !ac && n > 1;
    let b_bcast = b.d.len() == 1 && !bc && n > 1;
    if (!a_bcast && a.r != n) || (!b_bcast && b.r != n) {
        return Err(rc_err(3200, "cross(): matrices not conformable"));
    }
    let wv: Vec<f64> = match w {
        Some(w) => {
            if w.d.len() != n && w.d.len() != 1 {
                return Err(rc_err(3200, "cross(): weights not conformable"));
            }
            if w.d.len() == 1 { vec![w.d[0]; n] } else { w.d.clone() }
        }
        None => vec![1.0; n],
    };
    let ka = a.c + ac as usize;
    let kb = b.c + bc as usize;
    let mut d = vec![0.0; ka * kb];
    for i in 0..n {
        let wi = wv[i];
        let ia = if a_bcast { 0 } else { i };
        let ib = if b_bcast { 0 } else { i };
        for p in 0..ka {
            let x = if p < a.c { a.at(ia, p) } else { 1.0 };
            let wx = x * wi;
            for q in 0..kb {
                let y = if q < b.c { b.at(ib, q) } else { 1.0 };
                d[p * kb + q] += wx * y;
            }
        }
    }
    Ok(Mat { r: ka, c: kb, d: d.into_iter().map(fix).collect() })
}

fn tokens_of(s: &str, pchars: Option<&str>) -> Vec<String> {
    let chars: Vec<char> = s.chars().collect();
    let allow_quotes = pchars.map(|p| !p.contains('"')).unwrap_or(true);
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_q = false;
    let mut cq_depth = 0usize;
    let mut had = false;
    let mut i = 0usize;
    while i < chars.len() {
        let ch = chars[i];
        if allow_quotes && !in_q && ch == '`' && chars.get(i + 1) == Some(&'"') {
            cq_depth += 1;
            cur.push('`');
            cur.push('"');
            had = true;
            i += 2;
            continue;
        }
        if cq_depth > 0 && ch == '"' && chars.get(i + 1) == Some(&'\'') {
            cq_depth -= 1;
            cur.push('"');
            cur.push('\'');
            had = true;
            i += 2;
            continue;
        }
        if cq_depth == 0 && ch == '"' && allow_quotes {
            in_q = !in_q;
            cur.push(ch);
            had = true;
            i += 1;
            continue;
        }
        if !in_q && cq_depth == 0 {
            if let Some(pc) = pchars {
                if pc.contains(ch) {
                    if had {
                        out.push(std::mem::take(&mut cur));
                        had = false;
                    }
                    out.push(ch.to_string());
                    i += 1;
                    continue;
                }
            } else if ch.is_whitespace() {
                if had {
                    out.push(std::mem::take(&mut cur));
                    had = false;
                }
                i += 1;
                continue;
            }
        }
        cur.push(ch);
        had = true;
        i += 1;
    }
    if had {
        out.push(cur);
    }
    if pchars.is_none() {
        out.into_iter()
            .map(|t| {
                if t.len() >= 4 && t.starts_with("`\"") && t.ends_with("\"'") {
                    t[2..t.len() - 2].to_string()
                } else if t.len() >= 2 && t.starts_with('"') && t.ends_with('"') {
                    t[1..t.len() - 1].to_string()
                } else {
                    t
                }
            })
            .collect()
    } else {
        out
    }
}

fn mata_glob_match(pat: &str, text: &str) -> bool {
    let p: Vec<char> = pat.chars().collect();
    let t: Vec<char> = text.chars().collect();
    let (mut pi, mut ti) = (0usize, 0usize);
    let (mut star, mut match_ti) = (None, 0usize);
    while ti < t.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi] == t[ti]) {
            pi += 1;
            ti += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star = Some(pi);
            match_ti = ti;
            pi += 1;
        } else if let Some(sp) = star {
            pi = sp + 1;
            match_ti += 1;
            ti = match_ti;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' {
        pi += 1;
    }
    pi == p.len()
}

pub fn c_sprintf(fmt: &str, args: &[Value]) -> R<String> {
    // Mata printf processes \n \t \\ escapes in the format
    let fmt = fmt.replace("\\n", "\n").replace("\\t", "\t").replace("\\\\", "\\");
    let ch: Vec<char> = fmt.chars().collect();
    let mut out = String::new();
    let mut k = 0usize;
    let mut i = 0usize;
    while i < ch.len() {
        if ch[i] != '%' {
            out.push(ch[i]);
            i += 1;
            continue;
        }
        i += 1;
        if i < ch.len() && ch[i] == '%' {
            out.push('%');
            i += 1;
            continue;
        }
        let mut flags = String::new();
        while i < ch.len() && "-+ 0#".contains(ch[i]) {
            flags.push(ch[i]);
            i += 1;
        }
        let mut width = String::new();
        while i < ch.len() && ch[i].is_ascii_digit() {
            width.push(ch[i]);
            i += 1;
        }
        let mut prec: Option<usize> = None;
        if i < ch.len() && ch[i] == '.' {
            i += 1;
            let mut p = String::new();
            while i < ch.len() && ch[i].is_ascii_digit() {
                p.push(ch[i]);
                i += 1;
            }
            prec = Some(p.parse().unwrap_or(0));
        }
        if i >= ch.len() {
            break;
        }
        let conv = ch[i];
        i += 1;
        let arg = args.get(k).ok_or_else(|| rc_err(3001, "sprintf(): too few arguments"))?;
        k += 1;
        let body = match conv {
            's' => arg.text().or_else(|_| arg.num().map(super::interp::fmt_num))?,
            'd' | 'i' => {
                let x = arg.num()?;
                if super::value::is_miss(x) { super::value::miss_str(x) } else { format!("{}", x.round() as i64) }
            }
            // Mata's %f without a precision prints the shortest exact representation (so
            // sprintf("g%f", 2004) is "g2004"), unlike C's six fixed decimals.
            'f' if prec.is_none() => {
                let x = arg.num()?;
                if super::value::is_miss(x) { super::value::miss_str(x) } else { format!("{x}") }
            }
            'f' => {
                let x = arg.num()?;
                if super::value::is_miss(x) { super::value::miss_str(x) } else { format!("{:.*}", prec.unwrap_or(6), x) }
            }
            'e' | 'E' => {
                let x = arg.num()?;
                if super::value::is_miss(x) {
                    super::value::miss_str(x)
                } else {
                    let s = format!("{:.*e}", prec.unwrap_or(6), x);
                    // Rust prints 1.5e2; C prints 1.5e+02
                    if let Some(pos) = s.find('e') {
                        let (m, e) = s.split_at(pos);
                        let exp: i32 = e[1..].parse().unwrap_or(0);
                        format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
                    } else {
                        s
                    }
                }
            }
            'g' | 'G' => {
                let x = arg.num()?;
                if super::value::is_miss(x) {
                    super::value::miss_str(x)
                } else if prec == Some(0) && width.parse::<usize>().unwrap_or(0) >= 17 {
                    // Stata `%21.0g` / `%17.0g` round-trip exact double representation
                    format!("{x}")
                } else {
                    // Stata `%w.0g` uses as many significant digits as fit in width `w`.
                    let p = match prec {
                        Some(0) => width
                            .parse::<usize>()
                            .ok()
                            .map(|w| w.saturating_sub(5).clamp(8, 17))
                            .unwrap_or(15),
                        Some(n) => n.max(1),
                        None => 6,
                    };
                    if x == 0.0 {
                        "0".to_string()
                    } else {
                        let e = x.abs().log10().floor() as i32;
                        if e < -5 || e >= p as i32 {
                            let s = format!("{:.*e}", p - 1, x);
                            let (m, ex) = s.split_at(s.find('e').unwrap());
                            let m = if m.contains('.') { m.trim_end_matches('0').trim_end_matches('.') } else { m };
                            let exp: i32 = ex[1..].parse().unwrap_or(0);
                            format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
                        } else {
                            let s = format!("{:.*}", (p as i32 - 1 - e).max(0) as usize, x);
                            if s.contains('.') {
                                s.trim_end_matches('0').trim_end_matches('.').to_string()
                            } else {
                                s
                            }
                        }
                    }
                }
            }
            'x' | 'X' => {
                let x = arg.num()?;
                if super::value::is_miss(x) {
                    super::value::miss_str(x)
                } else if x == 0.0 {
                    "+0.0000000000000X+000".to_string()
                } else {
                    // Stata %21x IEEE-754 hexadecimal floating-point representation
                    let bits = x.to_bits();
                    let sign = if (bits >> 63) != 0 { '-' } else { '+' };
                    let exp_bits = ((bits >> 52) & 0x7ff) as i32;
                    let frac = bits & 0x000f_ffff_ffff_ffff;
                    if exp_bits == 0 {
                        format!("{sign}0.{frac:013x}X-3fe")
                    } else {
                        let exp = exp_bits - 1023;
                        let esign = if exp < 0 { '-' } else { '+' };
                        format!("{sign}1.{frac:013x}X{esign}{:03x}", exp.abs())
                    }
                }
            }
            't' => {
                // Stata date/time display format: %td, %tdCCYY-NN-DD, %tm, %tq, %th, %tw, %ty
                let mut tfmt = String::from("%t");
                if i < ch.len() {
                    tfmt.push(ch[i]);
                    i += 1;
                    // Consume optional Stata date format mask (e.g., CCYY-NN-DD)
                    while i < ch.len()
                        && (ch[i].is_ascii_alphanumeric() || matches!(ch[i], '-' | '/' | '.' | ':' | '_'))
                    {
                        tfmt.push(ch[i]);
                        i += 1;
                    }
                }
                let x = arg.num()?;
                if super::value::is_miss(x) {
                    super::value::miss_str(x)
                } else {
                    let s = crate::expression::format_with_stata_fmt(x, &tfmt);
                    if s.is_empty() {
                        super::interp::fmt_num(x)
                    } else {
                        s
                    }
                }
            }
            'u' => {
                // Stata `%#us` and `%#uds` Unicode string formats
                if i < ch.len() && matches!(ch[i], 'd' | 'D') {
                    i += 1;
                }
                if i < ch.len() && matches!(ch[i], 's' | 'S') {
                    i += 1;
                }
                let s = arg.text()?;
                if let Some(p) = prec {
                    s.chars().take(p).collect()
                } else {
                    s
                }
            }
            c => return Err(rc_err(3300, format!("sprintf(): unsupported conversion %{c}"))),
        };
        let w: usize = width.parse().unwrap_or(0);
        let padded = if body.chars().count() >= w {
            body
        } else if flags.contains('-') {
            format!("{body:<w$}")
        } else if flags.contains('0') && conv != 's' {
            format!("{body:0>w$}")
        } else {
            format!("{body:>w$}")
        };
        out.push_str(&padded);
    }
    Ok(out)
}

impl Mata {
    pub(super) fn call_builtin(&mut self, name: &str, vals: Vec<Value>, h: &mut dyn Host) -> R<Value> {
        if name.starts_with("moptimize") {
            return self.moptimize_dispatch(name, vals, h);
        }
        if name == "optimize" || name == "_optimize" || name.starts_with("optimize_") {
            return self.optimize_dispatch(name, vals, h);
        }
        if name == "deriv" || name == "_deriv" || name.starts_with("deriv_") {
            return self.deriv_dispatch(name, vals, h);
        }
        if name.starts_with("st_")
            || name.starts_with("_st_")
            || name == "stata"
            || name == "_stata"
            || name == "findfile"
            || name == "c"
            || name == "rseed"
            || name == "rngstate"
        {
            return super::stata_if::call(self, name, vals, h);
        }
        let v = &vals;
        match name {
            // ---------------------------------------------------------- shape
            "rows" | "cols" | "length" => {
                nargs(name, v, 1, 1)?;
                let (r, c) = match &v[0] {
                    Value::Real(m) => (m.r, m.c),
                    Value::Complex(m) => (m.r, m.c),
                    Value::Str(m) => (m.r, m.c),
                    Value::PMat(m) => (m.r, m.c),
                    _ => (1, 1),
                };
                Ok(Value::scalar(match name {
                    "rows" => r as f64,
                    "cols" => c as f64,
                    _ => (r * c) as f64,
                }))
            }
            "J" => {
                nargs(name, v, 3, 3)?;
                let r = dim("J", num(name, v, 0)?)?;
                let c = dim("J", num(name, v, 1)?)?;
                // J(r, c, X): X replicated r x c times (block replication for non-scalar X)
                match &v[2] {
                    Value::Real(m) if m.is_scalar() => Ok(Value::Real(Mat::filled(r, c, m.d[0]))),
                    Value::Real(m) => {
                        let (rr, cc) = (r * m.r, c * m.c);
                        let mut d = Vec::with_capacity(rr * cc);
                        for i in 0..rr {
                            for j in 0..cc {
                                d.push(m.at(i % m.r, j % m.c));
                            }
                        }
                        Ok(Value::Real(Mat { r: rr, c: cc, d }))
                    }
                    Value::Str(m) if m.d.len() == 1 => {
                        Ok(Value::Str(SMat { r, c, d: vec![m.d[0].clone(); r * c] }))
                    }
                    Value::Str(m) => {
                        let (rr, cc) = (r * m.r, c * m.c);
                        let mut d = Vec::with_capacity(rr * cc);
                        for i in 0..rr {
                            for j in 0..cc {
                                d.push(m.d[(i % m.r) * m.c + (j % m.c)].clone());
                            }
                        }
                        Ok(Value::Str(SMat { r: rr, c: cc, d }))
                    }
                    Value::Complex(m) if m.d.len() == 1 => {
                        Ok(Value::Complex(super::value::CMat { r, c, d: vec![m.d[0]; r * c] }))
                    }
                    Value::Complex(m) => {
                        let (rr, cc) = (r * m.r, c * m.c);
                        let mut d = Vec::with_capacity(rr * cc);
                        for i in 0..rr {
                            for j in 0..cc {
                                d.push(m.d[(i % m.r) * m.c + (j % m.c)]);
                            }
                        }
                        Ok(Value::Complex(super::value::CMat { r: rr, c: cc, d }))
                    }
                    Value::Ptr(_) | Value::Func(_) => {
                        Ok(Value::PMat(super::value::PMat {
                            r,
                            c,
                            d: vec![v[2].clone(); r * c],
                        }))
                    }
                    Value::PMat(pm) => {
                        let (rr, cc) = (r * pm.r, c * pm.c);
                        let mut d = Vec::with_capacity(rr * cc);
                        for i in 0..rr {
                            for j in 0..cc {
                                d.push(pm.d[(i % pm.r) * pm.c + (j % pm.c)].clone());
                            }
                        }
                        Ok(Value::PMat(super::value::PMat { r: rr, c: cc, d }))
                    }
                    _ => Err(rc_err(3250, "J(): third argument must be real or string")),
                }
            }
            "I" => {
                nargs(name, v, 1, 1)?;
                Ok(Value::Real(ops::identity(dim("I", num(name, v, 0)?)?)))
            }
            "diag" => {
                let m = real(name, v, 0)?;
                let n = m.d.len();
                let mut out = Mat::filled(n, n, 0.0);
                for i in 0..n {
                    out.d[i * n + i] = m.d[i];
                }
                Ok(Value::Real(out))
            }
            "diagonal" => {
                let m = real(name, v, 0)?;
                let n = m.r.min(m.c);
                Ok(Value::Real(Mat::col((0..n).map(|i| m.at(i, i)).collect())))
            }
            "trace" => {
                let m = real(name, v, 0)?;
                let n = m.r.min(m.c);
                Ok(Value::scalar((0..n).map(|i| m.at(i, i)).sum()))
            }
            "range" => {
                nargs(name, v, 3, 3)?;
                let (a, b, d_raw) = (num(name, v, 0)?, num(name, v, 1)?, num(name, v, 2)?);
                if d_raw == 0.0 || is_miss(a) || is_miss(b) || is_miss(d_raw) {
                    return Err(rc_err(3300, "range(): invalid arguments"));
                }
                // Stata/Mata range(a, b, d) steps by |d| from a toward b (descending if a > b).
                let d = if a <= b { d_raw.abs() } else { -d_raw.abs() };
                let mut out = Vec::new();
                let mut k = 0.0;
                loop {
                    let x = a + k * d;
                    if (d > 0.0 && x > b + 1e-9 * d.abs()) || (d < 0.0 && x < b - 1e-9 * d.abs()) {
                        break;
                    }
                    out.push(x);
                    k += 1.0;
                }
                Ok(Value::Real(Mat::col(out)))
            }
            "runningsum" | "quadrunningsum" => {
                nargs(name, v, 1, 2)?;
                let m = real(name, v, 0)?;
                let prop_miss = if v.len() >= 2 { num(name, v, 1)? != 0.0 } else { false };
                let mut out = m.clone();
                for j in 0..m.c {
                    let mut s = 0.0;
                    let mut hit_miss = false;
                    for i in 0..m.r {
                        let x = m.at(i, j);
                        if is_miss(x) {
                            if prop_miss {
                                hit_miss = true;
                            }
                        } else if !hit_miss {
                            s += x;
                        }
                        out.set(i, j, if hit_miss { MISSING } else { s });
                    }
                }
                Ok(Value::Real(out))
            }
            "invorder" => {
                let m = real(name, v, 0)?;
                let mut out = vec![0.0; m.d.len()];
                for (i, &p) in m.d.iter().enumerate() {
                    out[p as usize - 1] = (i + 1) as f64;
                }
                Ok(Value::Real(Mat { r: m.r, c: m.c, d: out }))
            }
            "order" => {
                nargs(name, v, 2, 2)?;
                match &v[0] {
                    Value::Real(m) => {
                        let cols = sort_cols(Some(&v[1]), m.c)?;
                        let idx = order_rows(m, &cols);
                        Ok(Value::Real(Mat::col(idx.into_iter().map(|i| (i + 1) as f64).collect())))
                    }
                    Value::Str(m) => {
                        let cols = sort_cols(Some(&v[1]), m.c)?;
                        let idx = order_rows_str(m, &cols);
                        Ok(Value::Real(Mat::col(idx.into_iter().map(|i| (i + 1) as f64).collect())))
                    }
                    _ => Err(rc_err(3250, "order(): type mismatch")),
                }
            }
            "sort" => {
                nargs(name, v, 2, 2)?;
                sort_value(&v[0], Some(&v[1]))
            }
            "uniqrows" => {
                nargs(name, v, 1, 2)?;
                let counts = v.get(1).map(|x| x.num()).transpose()?.unwrap_or(0.0) != 0.0;
                match &v[0] {
                    Value::Real(m) => {
                        let cols: Vec<isize> = (1..=m.c as isize).collect();
                        let idx = order_rows(m, &cols);
                        let mut rows: Vec<Vec<f64>> = Vec::new();
                        let mut cnt: Vec<f64> = Vec::new();
                        for i in idx {
                            let r = m.row_vec(i).to_vec();
                            if let Some(last) = rows.last() {
                                if *last == r {
                                    *cnt.last_mut().unwrap() += 1.0;
                                    continue;
                                }
                            }
                            rows.push(r);
                            cnt.push(1.0);
                        }
                        let c = m.c + counts as usize;
                        let mut d = Vec::with_capacity(rows.len() * c);
                        for (r, n) in rows.iter().zip(&cnt) {
                            d.extend_from_slice(r);
                            if counts {
                                d.push(*n);
                            }
                        }
                        Ok(Value::Real(Mat { r: rows.len(), c, d }))
                    }
                    Value::Str(m) => {
                        let cols: Vec<isize> = (1..=m.c as isize).collect();
                        let idx = order_rows_str(m, &cols);
                        let mut rows: Vec<Vec<String>> = Vec::new();
                        for i in idx {
                            let r = m.d[i * m.c..(i + 1) * m.c].to_vec();
                            if rows.last() != Some(&r) {
                                rows.push(r);
                            }
                        }
                        let d: Vec<String> = rows.iter().flatten().cloned().collect();
                        Ok(Value::Str(SMat { r: rows.len(), c: m.c, d }))
                    }
                    _ => Err(rc_err(3250, "uniqrows(): type mismatch")),
                }
            }
            "select" => {
                nargs(name, v, 2, 2)?;
                let sel = v[1].mat()?;
                let (rows, cols) = match &v[0] {
                    Value::Real(m) => (m.r, m.c),
                    Value::Complex(m) => (m.r, m.c),
                    Value::Str(m) => (m.r, m.c),
                    Value::PMat(m) => (m.r, m.c),
                    _ => return Err(rc_err(3250, "select(): type mismatch")),
                };
                if rows == 1 && cols == 1 && sel.r == 1 && sel.c == 1 && sel.d[0] == 0.0 {
                    return Ok(match &v[0] {
                        Value::Real(_) => Value::Real(Mat::empty()),
                        Value::Complex(_) => Value::Complex(super::value::CMat { r: 0, c: 0, d: Vec::new() }),
                        Value::Str(_) => Value::Str(SMat::empty()),
                        Value::PMat(_) => Value::PMat(super::value::PMat { r: 0, c: 0, d: Vec::new() }),
                        _ => unreachable!(),
                    });
                }
                let (ri, ci) = if sel.c == 1 && sel.r == rows {
                    (
                        ops::Idx::List((0..rows).filter(|&i| sel.d[i] != 0.0).collect()),
                        ops::Idx::All,
                    )
                } else if sel.r == 1 && sel.c == cols {
                    (
                        ops::Idx::All,
                        ops::Idx::List((0..cols).filter(|&j| sel.d[j] != 0.0).collect()),
                    )
                } else {
                    return Err(rc_err(3200, "select(): conformability error"));
                };
                match &v[0] {
                    Value::Real(m) => Ok(Value::Real(ops::index_real(m, &ri, &ci))),
                    Value::Complex(m) => Ok(Value::Complex(ops::index_complex(m, &ri, &ci))),
                    Value::Str(m) => Ok(Value::Str(ops::index_str(m, &ri, &ci))),
                    Value::PMat(m) => Ok(ops::index_ptr(m, &ri, &ci)),
                    _ => unreachable!(),
                }
            }
            "selectindex" => {
                let m = real(name, v, 0)?;
                let idx: Vec<f64> = (0..m.d.len()).filter(|&i| m.d[i] != 0.0).map(|i| (i + 1) as f64).collect();
                if idx.is_empty() && m.r == 1 && m.c == 1 {
                    Ok(Value::Real(Mat::empty()))
                } else {
                    Ok(Value::Real(if m.r == 1 { Mat::row(idx) } else { Mat::col(idx) }))
                }
            }
            "panelsetup" => {
                nargs(name, v, 2, 4)?;
                let cols: Vec<usize> = v[1].mat()?.d.iter().map(|&x| x as usize - 1).collect();
                let mut info: Vec<f64> = Vec::new();
                let mut start = 0usize;
                match &v[0] {
                    Value::Real(m) => {
                        for i in 1..=m.r {
                            let boundary = i == m.r
                                || cols.iter().any(|&c| m.at(i, c) != m.at(i - 1, c));
                            if boundary && m.r > 0 {
                                info.push((start + 1) as f64);
                                info.push(i as f64);
                                start = i;
                            }
                        }
                    }
                    Value::Str(s) => {
                        for i in 1..=s.r {
                            let boundary = i == s.r
                                || cols
                                    .iter()
                                    .any(|&c| s.d[i * s.c + c] != s.d[(i - 1) * s.c + c]);
                            if boundary && s.r > 0 {
                                info.push((start + 1) as f64);
                                info.push(i as f64);
                                start = i;
                            }
                        }
                    }
                    _ => {
                        return Err(rc_err(
                            3250,
                            "panelsetup(): real or string matrix expected",
                        ));
                    }
                }
                Ok(Value::Real(Mat { r: info.len() / 2, c: 2, d: info }))
            }
            "panelstats" => {
                nargs(name, v, 1, 1)?;
                let info = real(name, v, 0)?;
                if info.r == 0 || info.c < 2 {
                    return Ok(Value::Real(Mat { r: 1, c: 4, d: vec![0.0, 0.0, 0.0, 0.0] }));
                }
                let n_panels = info.r as f64;
                let mut total_obs = 0.0f64;
                let mut min_obs = f64::INFINITY;
                let mut max_obs = 0.0f64;
                for i in 0..info.r {
                    let len = (info.at(i, 1) - info.at(i, 0) + 1.0).max(0.0);
                    total_obs += len;
                    if len < min_obs {
                        min_obs = len;
                    }
                    if len > max_obs {
                        max_obs = len;
                    }
                }
                Ok(Value::Real(Mat {
                    r: 1,
                    c: 4,
                    d: vec![n_panels, total_obs, min_obs, max_obs],
                }))
            }
            "panelsum" => {
                nargs(name, v, 2, 3)?;
                let x = real(name, v, 0)?;
                let (w, info) = if v.len() == 3 { (Some(real(name, v, 1)?), real(name, v, 2)?) } else { (None, real(name, v, 1)?) };
                if let Some(wm) = w {
                    if wm.d.len() != 1 && wm.d.len() != x.r {
                        return Err(rc_err(3200, "panelsum(): weights not conformable"));
                    }
                }
                if info.r > 0 && info.c < 2 {
                    return Err(rc_err(3200, "panelsum(): info matrix must have 2 columns"));
                }
                let mut out = Mat::filled(info.r, x.c, 0.0);
                for p in 0..info.r {
                    let a = (info.at(p, 0) as usize).saturating_sub(1);
                    let b = (info.at(p, 1) as usize).saturating_sub(1).min(x.r.saturating_sub(1));
                    if x.r == 0 || a > b {
                        continue;
                    }
                    for i in a..=b {
                        let wi = w.map(|w| if w.d.len() == 1 { w.d[0] } else { w.d[i] }).unwrap_or(1.0);
                        for j in 0..x.c {
                            let xv = x.at(i, j);
                            if !is_miss(xv) {
                                out.d[p * x.c + j] += wi * xv;
                            }
                        }
                    }
                }
                Ok(Value::Real(out))
            }
            "editmissing" => {
                nargs(name, v, 2, 2)?;
                let m = real(name, v, 0)?;
                let to = num(name, v, 1)?;
                Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&x| if is_miss(x) { to } else { x }).collect(),
                }))
            }
            "editvalue" => {
                nargs(name, v, 3, 3)?;
                match &v[0] {
                    Value::Real(m) => {
                        let old = num(name, v, 1)?;
                        let to = num(name, v, 2)?;
                        let old_miss = is_miss(old);
                        Ok(Value::Real(Mat {
                            r: m.r,
                            c: m.c,
                            d: m
                                .d
                                .iter()
                                .map(|&x| {
                                    let hit = if old_miss { is_miss(x) } else { x == old };
                                    if hit { to } else { x }
                                })
                                .collect(),
                        }))
                    }
                    Value::Str(m) => {
                        let old = text(name, v, 1)?;
                        let to = text(name, v, 2)?;
                        Ok(Value::Str(SMat {
                            r: m.r,
                            c: m.c,
                            d: m
                                .d
                                .iter()
                                .map(|s| if *s == old { to.clone() } else { s.clone() })
                                .collect(),
                        }))
                    }
                    _ => Err(rc_err(3250, "editvalue(): real or string matrix expected")),
                }
            }
            // ---------------------------------------------------------- reductions
            "sum" => match &v[0] {
                Value::Complex(m) => {
                    let (mut sr, mut si) = (0.0, 0.0);
                    for &(a, b) in &m.d {
                        if !is_miss(a) && !is_miss(b) {
                            sr += a;
                            si += b;
                        }
                    }
                    Ok(Value::Complex(super::value::CMat::scalar(sr, si)))
                }
                _ => {
                    let m = real(name, v, 0)?;
                    Ok(Value::scalar(sum_nm(&m.d)))
                }
            },
            "colsum" | "quadcolsum" => match &v[0] {
                Value::Complex(m) => {
                    let mut d = Vec::with_capacity(m.c);
                    for j in 0..m.c {
                        let (mut sr, mut si) = (0.0, 0.0);
                        for i in 0..m.r {
                            let (a, b) = m.d[i * m.c + j];
                            if !is_miss(a) && !is_miss(b) {
                                sr += a;
                                si += b;
                            }
                        }
                        d.push((sr, si));
                    }
                    Ok(Value::Complex(super::value::CMat { r: 1, c: m.c, d }))
                }
                _ => Ok(Value::Real(colwise(real(name, v, 0)?, |c| sum_nm(&c)))),
            },
            "rowsum" | "quadrowsum" => match &v[0] {
                Value::Complex(m) => {
                    let mut d = Vec::with_capacity(m.r);
                    for i in 0..m.r {
                        let (mut sr, mut si) = (0.0, 0.0);
                        for j in 0..m.c {
                            let (a, b) = m.d[i * m.c + j];
                            if !is_miss(a) && !is_miss(b) {
                                sr += a;
                                si += b;
                            }
                        }
                        d.push((sr, si));
                    }
                    Ok(Value::Complex(super::value::CMat { r: m.r, c: 1, d }))
                }
                _ => {
                    let miss_flag = if v.len() >= 2 { num(name, v, 1)? != 0.0 } else { false };
                    let m = real(name, v, 0)?;
                    if miss_flag {
                        Ok(Value::Real(rowwise(m, |row| {
                            if row.iter().all(|&x| is_miss(x)) {
                                MISSING
                            } else {
                                sum_nm(row)
                            }
                        })))
                    } else {
                        Ok(Value::Real(rowwise(m, sum_nm)))
                    }
                }
            },
            "min" => Ok(Value::scalar(min_nm(&real(name, v, 0)?.d))),
            "max" => Ok(Value::scalar(max_nm(&real(name, v, 0)?.d))),
            "colmin" => Ok(Value::Real(colwise(real(name, v, 0)?, |c| min_nm(&c)))),
            "colmax" => Ok(Value::Real(colwise(real(name, v, 0)?, |c| max_nm(&c)))),
            "rowmin" => Ok(Value::Real(rowwise(real(name, v, 0)?, min_nm))),
            "rowmax" => Ok(Value::Real(rowwise(real(name, v, 0)?, max_nm))),
            "colnonmissing" => Ok(Value::Real(colwise(real(name, v, 0)?, |c| {
                c.iter().filter(|&&x| !is_miss(x)).count() as f64
            }))),
            "rownonmissing" => Ok(Value::Real(rowwise(real(name, v, 0)?, |r| {
                r.iter().filter(|&&x| !is_miss(x)).count() as f64
            }))),
            "colmissing" => Ok(Value::Real(colwise(real(name, v, 0)?, |c| {
                c.iter().filter(|&&x| is_miss(x)).count() as f64
            }))),
            "rowmissing" => Ok(Value::Real(rowwise(real(name, v, 0)?, |r| {
                r.iter().filter(|&&x| is_miss(x)).count() as f64
            }))),
            "nonmissing" => Ok(Value::scalar(real(name, v, 0)?.d.iter().filter(|&&x| !is_miss(x)).count() as f64)),
            "missing" => match &v[0] {
                Value::Real(m) => Ok(Value::scalar(m.d.iter().filter(|&&x| is_miss(x)).count() as f64)),
                Value::Str(m) => Ok(Value::scalar(m.d.iter().filter(|s| s.is_empty()).count() as f64)),
                _ => Ok(Value::scalar(0.0)),
            },
            "mean" => {
                nargs(name, v, 1, 2)?;
                let m = real(name, v, 0)?;
                let w = if v.len() == 2 { Some(real(name, v, 1)?) } else { None };
                let mut d = Vec::with_capacity(m.c);
                for j in 0..m.c {
                    let (mut s, mut sw) = (0.0, 0.0);
                    for i in 0..m.r {
                        let x = m.at(i, j);
                        let wi = w.map(|w| if w.d.len() == 1 { w.d[0] } else { w.d[i] }).unwrap_or(1.0);
                        if !is_miss(x) && !is_miss(wi) {
                            s += wi * x;
                            sw += wi;
                        }
                    }
                    d.push(if sw > 0.0 { s / sw } else { MISSING });
                }
                Ok(Value::Real(Mat { r: 1, c: m.c, d }))
            }
            "variance" | "quadvariance" | "meanvariance" | "quadmeanvariance" | "correlation" => {
                nargs(name, v, 1, 2)?;
                let m = real(name, v, 0)?;
                let w = if v.len() == 2 { Some(real(name, v, 1)?) } else { None };
                let rows: Vec<usize> = (0..m.r).filter(|&i| (0..m.c).all(|j| !is_miss(m.at(i, j)))).collect();
                let wv: Vec<f64> = rows.iter().map(|&i| w.map(|w| if w.d.len() == 1 { w.d[0] } else { w.d[i] }).unwrap_or(1.0)).collect();
                let sw: f64 = wv.iter().sum();
                let mut mean = vec![0.0; m.c];
                if sw > 0.0 {
                    for (k, &i) in rows.iter().enumerate() {
                        for j in 0..m.c {
                            mean[j] += wv[k] * m.at(i, j);
                        }
                    }
                    for x in mean.iter_mut() {
                        *x /= sw;
                    }
                } else {
                    mean.fill(MISSING);
                }
                let mut cov = Mat::filled(m.c, m.c, 0.0);
                for (k, &i) in rows.iter().enumerate() {
                    for a in 0..m.c {
                        for b in 0..m.c {
                            cov.d[a * m.c + b] += wv[k] * (m.at(i, a) - mean[a]) * (m.at(i, b) - mean[b]);
                        }
                    }
                }
                let denom = sw - 1.0;
                for x in cov.d.iter_mut() {
                    *x = if denom > 0.0 { *x / denom } else { MISSING };
                }
                if name == "meanvariance" || name == "quadmeanvariance" {
                    let mut d = Vec::with_capacity((m.c + 1) * m.c);
                    d.extend_from_slice(&mean);
                    d.extend_from_slice(&cov.d);
                    Ok(Value::Real(Mat { r: m.c + 1, c: m.c, d }))
                } else if name == "correlation" {
                    let mut corr = Mat::filled(m.c, m.c, MISSING);
                    for a in 0..m.c {
                        let va = cov.at(a, a);
                        for b in 0..m.c {
                            let vb = cov.at(b, b);
                            if !is_miss(va) && !is_miss(vb) && va > 0.0 && vb > 0.0 {
                                corr.d[a * m.c + b] = cov.at(a, b) / (va * vb).sqrt();
                            }
                        }
                    }
                    Ok(Value::Real(corr))
                } else {
                    Ok(Value::Real(cov))
                }
            }
            "cross" | "quadcross" => {
                nargs(name, v, 2, 5)?;
                match v.len() {
                    2 => Ok(Value::Real(cross_mats(real(name, v, 0)?, false, None, real(name, v, 1)?, false)?)),
                    3 => Ok(Value::Real(cross_mats(real(name, v, 0)?, false, Some(real(name, v, 1)?), real(name, v, 2)?, false)?)),
                    4 => Ok(Value::Real(cross_mats(
                        real(name, v, 0)?,
                        num(name, v, 1)? != 0.0,
                        None,
                        real(name, v, 2)?,
                        num(name, v, 3)? != 0.0,
                    )?)),
                    _ => Ok(Value::Real(cross_mats(
                        real(name, v, 0)?,
                        num(name, v, 1)? != 0.0,
                        Some(real(name, v, 2)?),
                        real(name, v, 3)?,
                        num(name, v, 4)? != 0.0,
                    )?)),
                }
            }
            "crossdev" | "quadcrossdev" => {
                nargs(name, v, 4, 7)?;
                let (x, xc_flag, xmean, w, z, zc_flag, zmean) = match v.len() {
                    4 => (real(name, v, 0)?, false, real(name, v, 1)?, None, real(name, v, 2)?, false, real(name, v, 3)?),
                    5 => (real(name, v, 0)?, false, real(name, v, 1)?, Some(real(name, v, 2)?), real(name, v, 3)?, false, real(name, v, 4)?),
                    6 => (real(name, v, 0)?, num(name, v, 1)? != 0.0, real(name, v, 2)?, None, real(name, v, 3)?, num(name, v, 4)? != 0.0, real(name, v, 5)?),
                    _ => (real(name, v, 0)?, num(name, v, 1)? != 0.0, real(name, v, 2)?, Some(real(name, v, 3)?), real(name, v, 4)?, num(name, v, 5)? != 0.0, real(name, v, 6)?),
                };
                let xd = ops::broadcast(x, xmean, |a, b| fix(a - b))?;
                let zd = ops::broadcast(z, zmean, |a, b| fix(a - b))?;
                Ok(Value::Real(cross_mats(&xd, xc_flag, w, &zd, zc_flag)?))
            }
            "invsym" => Ok(Value::Real(invsym(real(name, v, 0)?)?)),
            "cholinv" => {
                // Stata [M-5] cholinv(A): returns A^{-1} via Cholesky for symmetric
                // positive-definite A; returns a matrix of missing values (.) if A is
                // not positive definite instead of aborting.
                let m = real(name, v, 0)?;
                if m.r != m.c {
                    return Err(rc_err(3205, "cholinv(): square matrix expected"));
                }
                let n = m.r;
                if n == 0 {
                    return Ok(Value::Real(Mat::empty()));
                }
                let mut l = vec![0.0_f64; n * n];
                let mut pd = true;
                for i in 0..n {
                    for j in 0..=i {
                        let aij = 0.5 * (m.at(i, j) + m.at(j, i));
                        let mut sum = aij;
                        for k in 0..j {
                            sum -= l[i * n + k] * l[j * n + k];
                        }
                        if i == j {
                            if !sum.is_finite() || sum <= 0.0 {
                                pd = false;
                                break;
                            }
                            l[i * n + j] = sum.sqrt();
                        } else {
                            l[i * n + j] = sum / l[j * n + j];
                        }
                    }
                    if !pd {
                        break;
                    }
                }
                if !pd {
                    return Ok(Value::Real(Mat::filled(n, n, MISSING)));
                }
                // Solve L * L' * X = I column by column.
                let mut out = vec![0.0_f64; n * n];
                let mut y = vec![0.0_f64; n];
                let mut x = vec![0.0_f64; n];
                for col in 0..n {
                    for i in 0..n {
                        let mut sum = if i == col { 1.0 } else { 0.0 };
                        for k in 0..i {
                            sum -= l[i * n + k] * y[k];
                        }
                        y[i] = sum / l[i * n + i];
                    }
                    for i in (0..n).rev() {
                        let mut sum = y[i];
                        for k in (i + 1)..n {
                            sum -= l[k * n + i] * x[k];
                        }
                        x[i] = sum / l[i * n + i];
                    }
                    for i in 0..n {
                        out[i * n + col] = x[i];
                    }
                }
                Ok(Value::Real(Mat { r: n, c: n, d: out }))
            }
            "luinv" | "inv" => {
                let m = real(name, v, 0)?;
                if m.r != m.c {
                    return Err(rc_err(3200, format!("{name}(): matrix not square")));
                }
                let rows: Vec<Vec<f64>> = (0..m.r).map(|i| m.row_vec(i).to_vec()).collect();
                let inv = crate::regression::invert_matrix(&rows)
                    .map_err(|e| rc_err(3352, format!("{name}(): {e}")))?;
                let d: Vec<f64> = inv.into_iter().flatten().collect();
                Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
            }
            "pinv" => {
                let m = real(name, v, 0)?;
                let tol_override = if v.len() >= 2 {
                    let tm = real(name, v, 1)?;
                    if tm.r != 1 || tm.c != 1 {
                        return Err(rc_err(3200, "pinv(): tolerance must be a scalar"));
                    }
                    let t = tm.d.first().copied().unwrap_or(f64::NAN);
                    if !t.is_finite() || t < 0.0 {
                        None
                    } else {
                        Some(t)
                    }
                } else {
                    None
                };
                if m.r == 0 || m.c == 0 {
                    return Ok(Value::Real(Mat {
                        r: m.c,
                        c: m.r,
                        d: vec![0.0; m.c * m.r],
                    }));
                }
                if m.d.iter().any(|x| !x.is_finite()) {
                    return Ok(Value::Real(Mat {
                        r: m.c,
                        c: m.r,
                        d: vec![f64::NAN; m.c * m.r],
                    }));
                }
                // Compute SVD: A = U * diag(s) * V', then A+ = V * diag(s+) * U'
                let (u, s, vt) = svd_decomp(m)?;
                let k = s.d.len();
                let smax = s.d.iter().copied().fold(0.0_f64, f64::max);
                let tol = tol_override.unwrap_or_else(|| {
                    (m.r.max(m.c) as f64) * f64::EPSILON * smax
                });
                let mut s_inv = vec![0.0_f64; k];
                for i in 0..k {
                    if s.d[i] > tol {
                        s_inv[i] = 1.0 / s.d[i];
                    }
                }
                // A+ (m.c x m.r) = sum_{l=0..k} vt[l, i] * s_inv[l] * u[j, l]
                let mut d = vec![0.0_f64; m.c * m.r];
                for i in 0..m.c {
                    for j in 0..m.r {
                        let mut acc = 0.0_f64;
                        for l in 0..k {
                            let sl = s_inv[l];
                            if sl != 0.0 {
                                acc += vt.d[l * vt.c + i] * sl * u.d[j * u.c + l];
                            }
                        }
                        d[i * m.r + j] = acc;
                    }
                }
                Ok(Value::Real(Mat { r: m.c, c: m.r, d }))
            }
            // ---------------------------------------------------------- math
            "reldif" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |a, b| {
                    if a == b || (is_miss(a) && is_miss(b) && a.to_bits() == b.to_bits()) {
                        0.0
                    } else if is_miss(a) || is_miss(b) {
                        MISSING
                    } else {
                        (a - b).abs() / (b.abs() + 1.0)
                    }
                })?))
            }
            "mreldif" => {
                nargs(name, v, 2, 2)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                if a.r != b.r || a.c != b.c {
                    return Err(rc_err(3200, "mreldif(): conformability error"));
                }
                let mut mx = 0.0_f64;
                for (&x, &y) in a.d.iter().zip(&b.d) {
                    let d = if x == y || (is_miss(x) && is_miss(y) && x.to_bits() == y.to_bits()) {
                        0.0
                    } else if is_miss(x) || is_miss(y) {
                        return Ok(Value::scalar(MISSING));
                    } else {
                        (x - y).abs() / (y.abs() + 1.0)
                    };
                    if d > mx {
                        mx = d;
                    }
                }
                Ok(Value::scalar(mx))
            }
            "abs" => match &v[0] {
                Value::Complex(m) => Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&(re, im)| re.hypot(im)).collect(),
                })),
                _ => Ok(Value::Real(map_real(real(name, v, 0)?, f64::abs))),
            },
            "exp" => match &v[0] {
                Value::Complex(m) => Ok(Value::Complex(super::value::CMat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&(re, im)| {
                        let e = re.exp();
                        (e * im.cos(), e * im.sin())
                    }).collect(),
                })),
                _ => Ok(Value::Real(map_real(real(name, v, 0)?, |x| fix(x.exp())))),
            },
            "Re" => match &v[0] {
                Value::Complex(m) => Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&(re, _)| re).collect(),
                })),
                Value::Real(m) => Ok(Value::Real(m.clone())),
                _ => Err(rc_err(3250, "Re(): numeric matrix expected")),
            },
            "Im" => match &v[0] {
                Value::Complex(m) => Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&(_, im)| im).collect(),
                })),
                Value::Real(m) => Ok(Value::Real(Mat::filled(m.r, m.c, 0.0))),
                _ => Err(rc_err(3250, "Im(): numeric matrix expected")),
            },
            "Conj" => match &v[0] {
                Value::Complex(m) => Ok(Value::Complex(super::value::CMat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|&(re, im)| (re, -im)).collect(),
                })),
                Value::Real(m) => Ok(Value::Real(m.clone())),
                _ => Err(rc_err(3250, "Conj(): numeric matrix expected")),
            },
            "C" => {
                nargs(name, v, 1, 2)?;
                let re = real(name, v, 0)?;
                if v.len() == 1 {
                    Ok(Value::Complex(super::value::CMat::from_real(re)))
                } else {
                    let im = real(name, v, 1)?;
                    let r = re.r.max(im.r);
                    let c = re.c.max(im.c);
                    let ok = (re.r == 1 || re.r == r)
                        && (re.c == 1 || re.c == c)
                        && (im.r == 1 || im.r == r)
                        && (im.c == 1 || im.c == c);
                    if !ok {
                        return Err(rc_err(3200, "C(): matrices not conformable"));
                    }
                    let mut d = Vec::with_capacity(r * c);
                    for i in 0..r {
                        for j in 0..c {
                            let a = re.at(if re.r == 1 { 0 } else { i }, if re.c == 1 { 0 } else { j });
                            let b = im.at(if im.r == 1 { 0 } else { i }, if im.c == 1 { 0 } else { j });
                            d.push((a, b));
                        }
                    }
                    Ok(Value::Complex(super::value::CMat { r, c, d }))
                }
            }
            "arg" => {
                nargs(name, v, 1, 1)?;
                match &v[0] {
                    Value::Complex(m) => Ok(Value::Real(Mat {
                        r: m.r,
                        c: m.c,
                        d: m.d
                            .iter()
                            .map(|&(re, im)| {
                                if is_miss(re) || is_miss(im) {
                                    MISSING
                                } else {
                                    im.atan2(re)
                                }
                            })
                            .collect(),
                    })),
                    Value::Real(m) => Ok(Value::Real(map_real(m, |x| {
                        if x < 0.0 { std::f64::consts::PI } else { 0.0 }
                    }))),
                    _ => Err(rc_err(3250, "arg(): numeric expected")),
                }
            }
            "gamma" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x <= 0.0 && x.fract() == 0.0 {
                    MISSING
                } else if x > 0.0 {
                    crate::regression::ln_gamma(x).exp()
                } else {
                    std::f64::consts::PI / ((std::f64::consts::PI * x).sin() * crate::regression::ln_gamma(1.0 - x).exp())
                }
            }))),
            "fft" | "invfft" => {
                nargs(name, v, 1, 1)?;
                let cmat = match &v[0] {
                    Value::Complex(m) => m.clone(),
                    Value::Real(m) => super::value::CMat::from_real(m),
                    _ => return Err(rc_err(3250, format!("{name}(): numeric vector expected"))),
                };
                Ok(Value::Complex(fft_cmat(&cmat, name == "invfft")))
            }
            "sqrt" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| if x < 0.0 { MISSING } else { x.sqrt() }))),
            "ln" | "log" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| if x <= 0.0 { MISSING } else { x.ln() }))),
            "log10" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| if x <= 0.0 { MISSING } else { x.log10() }))),
            "sign" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { 0.0 }
            }))),
            "sin" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::sin))),
            "cos" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::cos))),
            "tan" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::tan))),
            "asin" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| if !(-1.0..=1.0).contains(&x) { MISSING } else { x.asin() }))),
            "acos" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| if !(-1.0..=1.0).contains(&x) { MISSING } else { x.acos() }))),
            "atan" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::atan))),
            "atan2" => {
                // Stata/Mata [M-5] atan2(x, y) reverses the C/Rust argument order!
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |x, y| {
                    if is_miss(x) || is_miss(y) { MISSING } else { y.atan2(x) }
                })?))
            }
            "floor" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::floor))),
            "floatround" => {
                nargs(name, v, 1, 1)?;
                Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                    if is_miss(x) {
                        x
                    } else {
                        (x as f32) as f64
                    }
                })))
            }
            "ceil" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::ceil))),
            "round" => {
                nargs(name, v, 1, 2)?;
                let x = real(name, v, 0)?;
                if v.len() == 1 {
                    Ok(Value::Real(map_real(x, |a| (a + 0.5).floor())))
                } else {
                    let u = real(name, v, 1)?;
                    Ok(Value::Real(ops::broadcast(x, u, |a, b| {
                        if is_miss(a) || is_miss(b) {
                            MISSING
                        } else if b == 0.0 {
                            a
                        } else {
                            ((a / b) + 0.5).floor() * b
                        }
                    })?))
                }
            }
            "inbase" => {
                nargs(name, v, 2, 4)?;
                let base = num(name, v, 0)?.trunc() as u32;
                let x = real(name, v, 1)?;
                let digs = if v.len() >= 3 && !is_miss(num(name, v, 2)?) {
                    num(name, v, 2)?.max(0.0) as usize
                } else {
                    0
                };
                let upper = if v.len() >= 4 { num(name, v, 3)? != 0.0 } else { false };
                if !(2..=62).contains(&base) {
                    return Err(rc_err(3300, "inbase(): base must be in 2..62"));
                }
                let digits: &[u8] = if upper {
                    b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz"
                } else {
                    b"0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"
                };
                let mut d = Vec::with_capacity(x.d.len());
                for &val in &x.d {
                    if is_miss(val) || val < 0.0 {
                        d.push(String::new());
                        continue;
                    }
                    let mut n = val.trunc() as u64;
                    let mut s = String::new();
                    if n == 0 {
                        s.push('0');
                    } else {
                        while n > 0 {
                            s.push(digits[(n % base as u64) as usize] as char);
                            n /= base as u64;
                        }
                        s = s.chars().rev().collect();
                    }
                    if digs > 0 && s.len() < digs {
                        let pad = digs - s.len();
                        s = format!("{}{s}", "0".repeat(pad));
                    }
                    d.push(s);
                }
                Ok(Value::Str(SMat { r: x.r, c: x.c, d }))
            }
            "frombase" => {
                nargs(name, v, 2, 2)?;
                let base = num(name, v, 0)?.trunc() as u32;
                let m = v[1].smat()?;
                if !(2..=62).contains(&base) {
                    return Err(rc_err(3300, "frombase(): base must be in 2..62"));
                }
                let mut d = Vec::with_capacity(m.d.len());
                for s in &m.d {
                    let s = s.trim();
                    if s.is_empty() {
                        d.push(MISSING);
                        continue;
                    }
                    let mut val: f64 = 0.0;
                    let mut ok = true;
                    for ch in s.chars() {
                        let dig = match ch {
                            '0'..='9' => (ch as u32) - ('0' as u32),
                            'a'..='z' => (ch as u32) - ('a' as u32) + 10,
                            'A'..='Z' => {
                                if base <= 36 {
                                    (ch as u32) - ('A' as u32) + 10
                                } else {
                                    (ch as u32) - ('A' as u32) + 36
                                }
                            }
                            _ => {
                                ok = false;
                                break;
                            }
                        };
                        if dig >= base {
                            ok = false;
                            break;
                        }
                        val = val * base as f64 + dig as f64;
                    }
                    d.push(if ok { val } else { MISSING });
                }
                Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
            }
            "int" | "trunc" => Ok(Value::Real(map_real(real(name, v, 0)?, f64::trunc))),
            "comb" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |n, k| {
                    if is_miss(n) || is_miss(k) || n < 0.0 || n.fract() != 0.0 || k.fract() != 0.0 {
                        MISSING
                    } else if k < 0.0 || k > n {
                        0.0
                    } else {
                        let kk = k.min(n - k);
                        if kk <= 50.0 {
                            let mut res = 1.0_f64;
                            let m = kk as usize;
                            for i in 1..=m {
                                res = res * (n - (m - i) as f64) / i as f64;
                            }
                            res.round()
                        } else {
                            let lg = crate::regression::ln_gamma;
                            (lg(n + 1.0) - lg(k + 1.0) - lg(n - k + 1.0)).exp().round()
                        }
                    }
                })?))
            }
            "lngamma" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x <= 0.0 { MISSING } else { crate::regression::ln_gamma(x) }
            }))),
            "digamma" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x <= 0.0 && x == x.floor() { MISSING } else { digamma_fn(x) }
            }))),
            "trigamma" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x <= 0.0 && x == x.floor() { MISSING } else { trigamma_fn(x) }
            }))),
            "lnfactorial" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x < 0.0 || x.fract() != 0.0 { MISSING } else { crate::regression::ln_gamma(x + 1.0) }
            }))),
            "factorial" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                if x < 0.0 || x.fract() != 0.0 || x > 170.0 {
                    MISSING
                } else if x <= 20.0 {
                    let mut p = 1.0_f64;
                    for k in 2..=(x as u64) {
                        p *= k as f64;
                    }
                    p
                } else {
                    crate::regression::ln_gamma(x + 1.0).exp()
                }
            }))),
            "ibeta" => {
                nargs(name, v, 3, 3)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                let x = real(name, v, 2)?;
                let ab = ops::broadcast(a, b, |ai, bi| {
                    if is_miss(ai) || is_miss(bi) { MISSING } else { ai }
                })?;
                let shape = ops::broadcast(&ab, x, |_, _| 0.0)?;
                let (r, c) = (shape.r, shape.c);
                let pick = |m: &Mat, i: usize, j: usize| m.at(if m.r == 1 { 0 } else { i }, if m.c == 1 { 0 } else { j });
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let ai = pick(a, i, j);
                        let bi = pick(b, i, j);
                        let xi = pick(x, i, j);
                        if is_miss(ai) || is_miss(bi) || is_miss(xi) || ai <= 0.0 || bi <= 0.0 {
                            d.push(MISSING);
                        } else if xi <= 0.0 {
                            d.push(0.0);
                        } else if xi >= 1.0 {
                            d.push(1.0);
                        } else {
                            d.push(fix(crate::regression::reg_incomplete_beta(xi, ai, bi)));
                        }
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "tukeyprob" | "invtukeyprob" => {
                nargs(name, v, 3, 3)?;
                let is_inv = name == "invtukeyprob";
                let km = real(name, v, 0)?;
                let dfm = real(name, v, 1)?;
                let xm = real(name, v, 2)?;
                let kdf = ops::broadcast(km, dfm, |_, _| 0.0)?;
                let shape = ops::broadcast(&kdf, xm, |_, _| 0.0)?;
                let (r, c) = (shape.r, shape.c);
                let pick = |m: &Mat, i: usize, j: usize| m.at(if m.r == 1 { 0 } else { i }, if m.c == 1 { 0 } else { j });
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let ki = pick(km, i, j);
                        let dfi = pick(dfm, i, j);
                        let xi = pick(xm, i, j);
                        if is_miss(ki) || is_miss(xi) {
                            d.push(MISSING);
                        } else {
                            let df_opt = if is_miss(dfi) { None } else { Some(dfi) };
                            let res = if is_inv {
                                crate::regression::invtukeyprob(ki, df_opt, xi)
                            } else {
                                crate::regression::tukeyprob(ki, df_opt, xi)
                            };
                            d.push(res.map(fix).unwrap_or(MISSING));
                        }
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "invibeta" | "invibetatail" => {
                nargs(name, v, 3, 3)?;
                let is_tail = name == "invibetatail";
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                let p = real(name, v, 2)?;
                let ab = ops::broadcast(a, b, |ai, bi| {
                    if is_miss(ai) || is_miss(bi) { MISSING } else { ai }
                })?;
                let shape = ops::broadcast(&ab, p, |_, _| 0.0)?;
                let (r, c) = (shape.r, shape.c);
                let pick = |m: &Mat, i: usize, j: usize| m.at(if m.r == 1 { 0 } else { i }, if m.c == 1 { 0 } else { j });
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let ai = pick(a, i, j);
                        let bi = pick(b, i, j);
                        let pi = pick(p, i, j);
                        if is_miss(ai) || is_miss(bi) || is_miss(pi) || ai <= 0.0 || bi <= 0.0 || !(0.0..=1.0).contains(&pi) {
                            d.push(MISSING);
                            continue;
                        }
                        let target = if is_tail { 1.0 - pi } else { pi };
                        if target <= 0.0 {
                            d.push(0.0);
                        } else if target >= 1.0 {
                            d.push(1.0);
                        } else {
                            let mut lo = 0.0_f64;
                            let mut hi = 1.0_f64;
                            for _ in 0..80 {
                                let mid = 0.5 * (lo + hi);
                                if crate::regression::reg_incomplete_beta(mid, ai, bi) < target {
                                    lo = mid;
                                } else {
                                    hi = mid;
                                }
                            }
                            d.push(fix(0.5 * (lo + hi)));
                        }
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "binomial" | "binomialtail" | "binomialp" => {
                nargs(name, v, 3, 3)?;
                let n = real(name, v, 0)?;
                let k = real(name, v, 1)?;
                let p = real(name, v, 2)?;
                let nk = ops::broadcast(n, k, |ni, ki| {
                    if is_miss(ni) || is_miss(ki) { MISSING } else { ni }
                })?;
                let shape = ops::broadcast(&nk, p, |_, _| 0.0)?;
                let (r, c) = (shape.r, shape.c);
                let pick = |m: &Mat, i: usize, j: usize| m.at(if m.r == 1 { 0 } else { i }, if m.c == 1 { 0 } else { j });
                let lg = crate::regression::ln_gamma;
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let ni = pick(n, i, j);
                        let ki = pick(k, i, j);
                        let pi = pick(p, i, j);
                        if is_miss(ni) || is_miss(ki) || is_miss(pi) || ni < 0.0 || !(0.0..=1.0).contains(&pi) {
                            d.push(MISSING);
                            continue;
                        }
                        let nf = ni.floor();
                        let kf = ki.floor();
                        let val = match name {
                            "binomial" => {
                                if kf < 0.0 || (pi == 1.0 && kf < nf) {
                                    0.0
                                } else if kf >= nf || pi == 0.0 {
                                    1.0
                                } else {
                                    crate::regression::reg_incomplete_beta(1.0 - pi, nf - kf, kf + 1.0)
                                }
                            }
                            "binomialtail" => {
                                if kf <= 0.0 || (pi == 1.0 && kf <= nf) {
                                    1.0
                                } else if kf > nf || pi == 0.0 {
                                    0.0
                                } else {
                                    crate::regression::reg_incomplete_beta(pi, kf, nf - kf + 1.0)
                                }
                            }
                            _ => {
                                if kf < 0.0 || kf > nf {
                                    0.0
                                } else if pi == 0.0 {
                                    if kf == 0.0 { 1.0 } else { 0.0 }
                                } else if pi == 1.0 {
                                    if kf == nf { 1.0 } else { 0.0 }
                                } else {
                                    (lg(nf + 1.0) - lg(kf + 1.0) - lg(nf - kf + 1.0)
                                        + kf * pi.ln()
                                        + (nf - kf) * (1.0 - pi).ln())
                                    .exp()
                                }
                            }
                        };
                        d.push(fix(val));
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "betaden" => {
                nargs(name, v, 3, 3)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                let x = real(name, v, 2)?;
                let ab = ops::broadcast(a, b, |ai, bi| {
                    if is_miss(ai) || is_miss(bi) { MISSING } else { ai }
                })?;
                let shape = ops::broadcast(&ab, x, |_, _| 0.0)?;
                let (r, c) = (shape.r, shape.c);
                let pick = |m: &Mat, i: usize, j: usize| m.at(if m.r == 1 { 0 } else { i }, if m.c == 1 { 0 } else { j });
                let lg = crate::regression::ln_gamma;
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let ai = pick(a, i, j);
                        let bi = pick(b, i, j);
                        let xi = pick(x, i, j);
                        if is_miss(ai) || is_miss(bi) || is_miss(xi) || ai <= 0.0 || bi <= 0.0 {
                            d.push(MISSING);
                        } else if !(0.0..=1.0).contains(&xi) {
                            d.push(0.0);
                        } else if xi == 0.0 {
                            d.push(if ai == 1.0 { bi } else if ai > 1.0 { 0.0 } else { MISSING });
                        } else if xi == 1.0 {
                            d.push(if bi == 1.0 { ai } else if bi > 1.0 { 0.0 } else { MISSING });
                        } else {
                            let val = (lg(ai + bi) - lg(ai) - lg(bi) + (ai - 1.0) * xi.ln() + (bi - 1.0) * (1.0 - xi).ln()).exp();
                            d.push(fix(val));
                        }
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "mod" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |a, b| {
                    if is_miss(a) || is_miss(b) || b == 0.0 { MISSING } else { a - b * (a / b).floor() }
                })?))
            }
            "normal" => Ok(Value::Real(map_real(real(name, v, 0)?, normal_cdf))),
            "normalden" => {
                nargs(name, v, 1, 3)?;
                let c = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
                match v.len() {
                    1 => Ok(Value::Real(map_real(real(name, v, 0)?, |x| (-0.5 * x * x).exp() * c))),
                    2 => Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |x, s| {
                        if is_miss(x) || is_miss(s) || s <= 0.0 { MISSING } else { let z = x / s; (-0.5 * z * z).exp() * c / s }
                    })?)),
                    _ => {
                        let xm = ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |x, m| {
                            if is_miss(x) || is_miss(m) { MISSING } else { x - m }
                        })?;
                        Ok(Value::Real(ops::broadcast(&xm, real(name, v, 2)?, |d, s| {
                            if is_miss(d) || is_miss(s) || s <= 0.0 { MISSING } else { let z = d / s; (-0.5 * z * z).exp() * c / s }
                        })?))
                    }
                }
            }
            "lnnormalden" => {
                nargs(name, v, 1, 3)?;
                let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
                match v.len() {
                    1 => Ok(Value::Real(map_real(real(name, v, 0)?, |x| -half_ln_2pi - 0.5 * x * x))),
                    2 => Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |x, s| {
                        if is_miss(x) || is_miss(s) || s <= 0.0 { MISSING } else { let z = x / s; -half_ln_2pi - 0.5 * z * z - s.ln() }
                    })?)),
                    _ => {
                        let xm = ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |x, m| {
                            if is_miss(x) || is_miss(m) { MISSING } else { x - m }
                        })?;
                        Ok(Value::Real(ops::broadcast(&xm, real(name, v, 2)?, |d, s| {
                            if is_miss(d) || is_miss(s) || s <= 0.0 { MISSING } else { let z = d / s; -half_ln_2pi - 0.5 * z * z - s.ln() }
                        })?))
                    }
                }
            }
            "invnormal" => Ok(Value::Real(map_real(real(name, v, 0)?, |p| {
                if p <= 0.0 || p >= 1.0 { MISSING } else { normal_inv_cdf(p) }
            }))),
            "logistic" | "invlogit" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| 1.0 / (1.0 + (-x).exp())))),
            "logisticden" => Ok(Value::Real(map_real(real(name, v, 0)?, |x| {
                let p = 1.0 / (1.0 + (-x).exp());
                p * (1.0 - p)
            }))),
            "binormal" => {
                nargs(name, v, 3, 3)?;
                let hm = real(name, v, 0)?;
                let km = real(name, v, 1)?;
                let rm = real(name, v, 2)?;
                let r_out = hm.r.max(km.r).max(rm.r);
                let c_out = hm.c.max(km.c).max(rm.c);
                let mut d = Vec::with_capacity(r_out * c_out);
                for i in 0..r_out {
                    for j in 0..c_out {
                        let hv = hm.at(i.min(hm.r - 1), j.min(hm.c - 1));
                        let kv = km.at(i.min(km.r - 1), j.min(km.c - 1));
                        let rv = rm.at(i.min(rm.r - 1), j.min(rm.c - 1));
                        if is_miss(hv) || is_miss(kv) || is_miss(rv) || !(-1.0..=1.0).contains(&rv) {
                            d.push(MISSING);
                        } else {
                            d.push(fix(bivariate_normal_cdf(hv, kv, rv)));
                        }
                    }
                }
                Ok(Value::Real(Mat { r: r_out, c: c_out, d }))
            }
            "logit" => Ok(Value::Real(map_real(real(name, v, 0)?, |p| {
                if p <= 0.0 || p >= 1.0 { MISSING } else { (p / (1.0 - p)).ln() }
            }))),
            "chi2" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |df, x| {
                    if is_miss(df) || is_miss(x) || df <= 0.0 {
                        MISSING
                    } else if x <= 0.0 {
                        0.0
                    } else {
                        1.0 - chi2_sf(x, df)
                    }
                })?))
            }
            "chi2tail" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |df, x| {
                    if is_miss(df) || is_miss(x) || df <= 0.0 { MISSING } else { chi2_sf(x.max(0.0), df) }
                })?))
            }
            "chi2den" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |df, x| {
                    if is_miss(df) || is_miss(x) || df <= 0.0 {
                        MISSING
                    } else if x < 0.0 {
                        0.0
                    } else if x == 0.0 {
                        if (df - 2.0).abs() < 1e-12 {
                            0.5
                        } else if df > 2.0 {
                            0.0
                        } else {
                            MISSING
                        }
                    } else {
                        let k2 = 0.5 * df;
                        ((k2 - 1.0) * x.ln() - 0.5 * x - k2 * std::f64::consts::LN_2 - crate::regression::ln_gamma(k2)).exp()
                    }
                })?))
            }
            "nchi2" | "nchi2tail" | "invnchi2" | "invnchi2tail" => {
                nargs(name, v, 3, 3)?;
                let df = real(name, v, 0)?;
                let np = real(name, v, 1)?;
                let x = real(name, v, 2)?;
                let is_inv = name.starts_with("inv");
                let is_tail = name.ends_with("tail");
                let r = df.r.max(np.r).max(x.r);
                let c = df.c.max(np.c).max(x.c);
                let mut out = Mat::filled(r, c, 0.0);
                for i in 0..r {
                    for j in 0..c {
                        let d = df.d[if df.r == 1 { 0 } else { i } * df.c + if df.c == 1 { 0 } else { j }];
                        let l = np.d[if np.r == 1 { 0 } else { i } * np.c + if np.c == 1 { 0 } else { j }];
                        let z = x.d[if x.r == 1 { 0 } else { i } * x.c + if x.c == 1 { 0 } else { j }];
                        let val = if is_miss(d) || is_miss(l) || is_miss(z) || d <= 0.0 || l < 0.0 {
                            MISSING
                        } else if is_inv {
                            let p = if is_tail { 1.0 - z } else { z };
                            let res = crate::regression::invnchi2(d, l, p);
                            if res.is_finite() { res } else { MISSING }
                        } else if is_tail {
                            let res = crate::regression::nchi2_sf(d, l, z);
                            if res.is_finite() { res } else { MISSING }
                        } else {
                            let res = crate::regression::nchi2_cdf(d, l, z);
                            if res.is_finite() { res } else { MISSING }
                        };
                        out.set(i, j, val);
                    }
                }
                Ok(Value::Real(out))
            }
            "invchi2" | "invchi2tail" => {
                nargs(name, v, 2, 2)?;
                let is_tail = name == "invchi2tail";
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |df, p| {
                    if is_miss(df) || is_miss(p) || df <= 0.0 || !(0.0..=1.0).contains(&p) {
                        return MISSING;
                    }
                    let target_sf = if is_tail { p } else { 1.0 - p };
                    if target_sf >= 1.0 {
                        return 0.0;
                    }
                    if target_sf <= 0.0 {
                        return MISSING;
                    }
                    let mut lo = 0.0_f64;
                    let mut hi = (df + 10.0 * df.sqrt()).max(20.0);
                    while chi2_sf(hi, df) > target_sf && hi < 1e150 {
                        hi *= 2.0;
                    }
                    for _ in 0..100 {
                        let mid = 0.5 * (lo + hi);
                        if chi2_sf(mid, df) > target_sf {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    fix(0.5 * (lo + hi))
                })?))
            }
            "ttail" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |df, t| {
                    if is_miss(df) || is_miss(t) {
                        MISSING
                    } else {
                        let p2 = t_two_sided_p(t.abs(), df);
                        if t >= 0.0 { p2 / 2.0 } else { 1.0 - p2 / 2.0 }
                    }
                })?))
            }
            "invttail" => {
                nargs(name, v, 2, 2)?;
                Ok(Value::Real(ops::broadcast(real(name, v, 0)?, real(name, v, 1)?, |df, p| {
                    if is_miss(df) || is_miss(p) || p <= 0.0 || p >= 1.0 { MISSING } else { t_inv_two_sided(2.0 * p, df) }
                })?))
            }
            "pi" => Ok(Value::scalar(std::f64::consts::PI)),
            "runiform" | "uniform" => {
                if v.is_empty() {
                    return Ok(Value::scalar(h.uniform()));
                }
                nargs(name, v, 2, 4)?;
                let r = dim(name, num(name, v, 0)?)?;
                let c = dim(name, num(name, v, 1)?)?;
                let a = if v.len() > 2 { num(name, v, 2)? } else { 0.0 };
                let b = if v.len() > 3 { num(name, v, 3)? } else { 1.0 };
                let d: Vec<f64> = (0..r * c).map(|_| a + (b - a) * h.uniform()).collect();
                Ok(Value::Real(Mat { r, c, d }))
            }
            "runiformint" => {
                nargs(name, v, 4, 4)?;
                let r = dim(name, num(name, v, 0)?)?;
                let c = dim(name, num(name, v, 1)?)?;
                let a = num(name, v, 2)?.ceil();
                let b = num(name, v, 3)?.floor();
                let span = b - a + 1.0;
                let d: Vec<f64> = (0..r * c)
                    .map(|_| {
                        if is_miss(a) || is_miss(b) || span < 1.0 {
                            MISSING
                        } else {
                            a + (h.uniform() * span).floor().min(span - 1.0)
                        }
                    })
                    .collect();
                Ok(Value::Real(Mat { r, c, d }))
            }
            "unorder" => {
                nargs(name, v, 1, 1)?;
                let n = dim(name, num(name, v, 0)?)?;
                let mut d: Vec<f64> = (1..=n).map(|i| i as f64).collect();
                for i in (1..n).rev() {
                    let j = (h.uniform() * (i + 1) as f64).floor() as usize;
                    d.swap(i, j.min(i));
                }
                Ok(Value::Real(Mat::col(d)))
            }
            "jumble" => {
                nargs(name, v, 1, 1)?;
                let nrows = match &v[0] {
                    Value::Real(m) => m.r,
                    Value::Str(m) => m.r,
                    Value::Complex(m) => m.r,
                    Value::PMat(m) => m.r,
                    _ => return Err(rc_err(3250, "jumble(): matrix expected")),
                };
                let mut perm: Vec<f64> = (1..=nrows).map(|i| i as f64).collect();
                for i in (1..nrows).rev() {
                    let j = (h.uniform() * (i + 1) as f64).floor() as usize;
                    perm.swap(i, j.min(i));
                }
                collate_value(&v[0], &Mat::col(perm))
            }
            "rnormal" => {
                nargs(name, v, 2, 4)?;
                let r = dim(name, num(name, v, 0)?)?;
                let c = dim(name, num(name, v, 1)?)?;
                let mu_default = Mat::scalar(0.0);
                let sd_default = Mat::scalar(1.0);
                let mu = if v.len() > 2 { real(name, v, 2)? } else { &mu_default };
                let sd = if v.len() > 3 { real(name, v, 3)? } else { &sd_default };
                let out_r = if r == 0 || mu.r == 0 || sd.r == 0 {
                    0
                } else {
                    r.max(mu.r).max(sd.r)
                };
                let out_c = if c == 0 || mu.c == 0 || sd.c == 0 {
                    0
                } else {
                    c.max(mu.c).max(sd.c)
                };
                let mut d = Vec::with_capacity(out_r * out_c);
                for i in 0..out_r {
                    for j in 0..out_c {
                        let m_ij = mu.at(i % mu.r, j % mu.c);
                        let s_ij = sd.at(i % sd.r, j % sd.c);
                        if is_miss(m_ij) || is_miss(s_ij) || s_ij < 0.0 {
                            d.push(MISSING);
                        } else {
                            let u = h.uniform().clamp(1e-15, 1.0 - 1e-15);
                            d.push(m_ij + s_ij * normal_inv_cdf(u));
                        }
                    }
                }
                Ok(Value::Real(Mat { r: out_r, c: out_c, d }))
            }
            "rbinomial" => {
                nargs(name, v, 4, 4)?;
                let r = dim(name, num(name, v, 0)?)?;
                let c = dim(name, num(name, v, 1)?)?;
                let n = real(name, v, 2)?;
                let p = real(name, v, 3)?;
                let mut d = Vec::with_capacity(r * c);
                for k in 0..r * c {
                    let nn = if n.d.len() == 1 { n.d[0] } else { n.d[k % n.d.len()] };
                    let pp = if p.d.len() == 1 { p.d[0] } else { p.d[k % p.d.len()] };
                    let mut s = 0.0;
                    for _ in 0..(nn.round() as usize) {
                        if h.uniform() < pp {
                            s += 1.0;
                        }
                    }
                    d.push(s);
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "rpoisson" => {
                nargs(name, v, 3, 3)?;
                let r = dim(name, num(name, v, 0)?)?;
                let c = dim(name, num(name, v, 1)?)?;
                let m = real(name, v, 2)?;
                let mut d = Vec::with_capacity(r * c);
                for k in 0..r * c {
                    let lam = if m.d.len() == 1 { m.d[0] } else { m.d[k % m.d.len()] };
                    if is_miss(lam) || lam <= 0.0 {
                        d.push(MISSING);
                    } else if lam < 30.0 {
                        let limit = (-lam).exp();
                        let mut prod = 1.0;
                        let mut cnt = 0usize;
                        loop {
                            prod *= h.uniform().max(1e-300);
                            if prod <= limit {
                                break;
                            }
                            cnt += 1;
                        }
                        d.push(cnt as f64);
                    } else {
                        let c_val = 0.767 - 3.36 / lam;
                        let beta = std::f64::consts::PI / (3.0 * lam).sqrt();
                        let alpha = beta * lam;
                        let k_val = c_val.ln() - lam - beta.ln();
                        let sample = loop {
                            let u = h.uniform().clamp(1e-15, 1.0 - 1e-15);
                            let x = (alpha - ((1.0 - u) / u).ln()) / beta;
                            let n_i = (x + 0.5).floor();
                            if n_i < 0.0 {
                                continue;
                            }
                            let v_u = h.uniform().max(1e-300);
                            let y = alpha - beta * x;
                            let lhs = y + (v_u / (1.0 + y.exp()).powi(2)).ln();
                            let rhs = k_val + n_i * lam.ln() - crate::regression::ln_gamma(n_i + 1.0);
                            if lhs <= rhs {
                                break n_i;
                            }
                        };
                        d.push(sample);
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "eigenvalues" => {
                nargs(name, v, 1, 1)?;
                let (_, vals) = eigen_decomp(real(name, v, 0)?)?;
                Ok(Value::Real(vals))
            }
            // ---------------------------------------------------------- strings
            "strlen" => match &v[0] {
                Value::Str(m) => Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|s| mata_str_to_bytes(s).len() as f64).collect(),
                })),
                _ => Err(rc_err(3250, "strlen(): string expected")),
            },
            "ustrlen" => match &v[0] {
                Value::Str(m) => Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|s| s.chars().count() as f64).collect(),
                })),
                _ => Err(rc_err(3250, "ustrlen(): string expected")),
            },
            "udstrlen" => match &v[0] {
                Value::Str(m) => Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d
                        .iter()
                        .map(|s| {
                            let w: usize = s
                                .chars()
                                .map(|ch| {
                                    let cp = ch as u32;
                                    if matches!(
                                        cp,
                                        0x0300..=0x036F | 0x1AB0..=0x1AFF | 0x1DC0..=0x1DFF | 0x20D0..=0x20FF | 0xFE20..=0xFE2F
                                    ) {
                                        0
                                    } else if matches!(
                                        cp,
                                        0x1100..=0x115F
                                            | 0x2E80..=0x303E
                                            | 0x3041..=0x33FF
                                            | 0x3400..=0x4DBF
                                            | 0x4E00..=0x9FFF
                                            | 0xAC00..=0xD7A3
                                            | 0xF900..=0xFAFF
                                            | 0xFE10..=0xFE19
                                            | 0xFE30..=0xFE6F
                                            | 0xFF00..=0xFF60
                                            | 0xFFE0..=0xFFE6
                                    ) {
                                        2
                                    } else {
                                        1
                                    }
                                })
                                .sum();
                            w as f64
                        })
                        .collect(),
                })),
                _ => Err(rc_err(3250, "udstrlen(): string expected")),
            },
            "ustrinvalidcnt" => {
                nargs(name, v, 1, 1)?;
                let m = v[0].smat()?;
                let d: Vec<f64> = m
                    .d
                    .iter()
                    .map(|s| {
                        s.chars()
                            .filter(|&ch| {
                                ch == '\u{FFFD}'
                                    || ((ch as u32) >= 0xE080 && (ch as u32) <= 0xE0FF)
                            })
                            .count() as f64
                    })
                    .collect();
                Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
            }
            "abbrev" => {
                nargs(name, v, 2, 2)?;
                let sm = v[0].smat()?;
                let nm = real(name, v, 1)?;
                let r = sm.r.max(nm.r);
                let c = sm.c.max(nm.c);
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let s = &sm.d[if sm.r == 1 { 0 } else { i } * sm.c + if sm.c == 1 { 0 } else { j }];
                        let n_raw = nm.d[if nm.r == 1 { 0 } else { i } * nm.c + if nm.c == 1 { 0 } else { j }];
                        let n = if is_miss(n_raw) { 12usize } else { n_raw.max(1.0) as usize };
                        let chars: Vec<char> = s.chars().collect();
                        let res = if chars.len() <= n {
                            s.clone()
                        } else if n <= 5 {
                            chars[..n].iter().collect()
                        } else {
                            let keep_end = 2usize.min(n - 3);
                            let keep_start = n - 1 - keep_end;
                            let mut out_s: String = chars[..keep_start].iter().collect();
                            out_s.push('~');
                            out_s.extend(&chars[chars.len() - keep_end..]);
                            out_s
                        };
                        d.push(res);
                    }
                }
                Ok(Value::Str(SMat { r, c, d }))
            }
            "strlower" | "strupper" | "strtrim" | "strltrim" | "strrtrim" | "stritrim"
            | "ustrlower" | "ustrupper" | "ustrtrim" | "ustrltrim" | "ustrrtrim" => {
                let m = v[0].smat()?;
                let f: fn(&str) -> String = match name {
                    "strlower" | "ustrlower" => |s| s.to_lowercase(),
                    "strupper" | "ustrupper" => |s| s.to_uppercase(),
                    "strtrim" | "ustrtrim" => |s| s.trim().to_string(),
                    "strltrim" | "ustrltrim" => |s| s.trim_start().to_string(),
                    "strrtrim" | "ustrrtrim" => |s| s.trim_end().to_string(),
                    _ => |s| s.split_whitespace().collect::<Vec<_>>().join(" "),
                };
                Ok(Value::Str(SMat { r: m.r, c: m.c, d: m.d.iter().map(|s| f(s)).collect() }))
            }
            "char" | "uchar" => {
                nargs(name, v, 1, 1)?;
                let m = v[0].mat()?;
                if name == "char" {
                    // [M-5] ascii(): char(real matrix) maps each row of byte codes to a string,
                    // preserving raw UTF-8 / non-UTF-8 byte sequences losslessly via bytes_to_mata_str.
                    let mut d = Vec::with_capacity(m.r);
                    for r in 0..m.r {
                        let mut bytes = Vec::with_capacity(m.c);
                        for c in 0..m.c {
                            let x = m.at(r, c);
                            if !is_miss(x) && x >= 0.0 {
                                let code = x.trunc() as u32;
                                if code <= 255 {
                                    bytes.push(code as u8);
                                }
                            }
                        }
                        d.push(mata_bytes_to_str(&bytes));
                    }
                    let out_c = if m.r == 0 { 0 } else { 1 };
                    Ok(Value::Str(SMat { r: m.r, c: out_c, d }))
                } else {
                    let d = m
                        .d
                        .iter()
                        .map(|&x| {
                            if is_miss(x) || x < 0.0 {
                                String::new()
                            } else if let Some(ch) = char::from_u32(x.trunc() as u32) {
                                ch.to_string()
                            } else {
                                String::new()
                            }
                        })
                        .collect();
                    Ok(Value::Str(SMat { r: m.r, c: m.c, d }))
                }
            }
            "ascii" => {
                nargs(name, v, 1, 1)?;
                let s = text(name, v, 0)?;
                let bytes = mata_str_to_bytes(&s);
                let c = bytes.len();
                let d: Vec<f64> = bytes.into_iter().map(|b| b as f64).collect();
                Ok(Value::Real(Mat { r: 1, c, d }))
            }
            "substr" => {
                nargs(name, v, 2, 3)?;
                let m = v[0].smat()?;
                let st_m = real(name, v, 1)?;
                let default_ln = Mat::scalar(MISSING);
                let ln_m = if v.len() == 3 {
                    real(name, v, 2)?
                } else {
                    &default_ln
                };
                let r = m.r.max(st_m.r).max(ln_m.r);
                let c = m.c.max(st_m.c).max(ln_m.c);
                let ok_dim = |dr: usize, dc: usize| (dr == 1 || dr == r) && (dc == 1 || dc == c);
                if !ok_dim(m.r, m.c) || !ok_dim(st_m.r, st_m.c) || !ok_dim(ln_m.r, ln_m.c) {
                    return Err(rc_err(3200, "substr(): arguments not conformable"));
                }
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let s = &m.d[(if m.r == 1 { 0 } else { i }) * m.c + if m.c == 1 { 0 } else { j }];
                        let st = st_m.d[(if st_m.r == 1 { 0 } else { i }) * st_m.c + if st_m.c == 1 { 0 } else { j }];
                        let ln = ln_m.d[(if ln_m.r == 1 { 0 } else { i }) * ln_m.c + if ln_m.c == 1 { 0 } else { j }];
                        if is_miss(st) {
                            d.push(String::new());
                            continue;
                        }
                        let bytes = mata_str_to_bytes(s);
                        let n = bytes.len() as isize;
                        let st_i = st.trunc() as isize;
                        let start = if st_i > 0 {
                            (st_i - 1).clamp(0, n) as usize
                        } else if st_i < 0 {
                            (n + st_i).clamp(0, n) as usize
                        } else {
                            0
                        };
                        let take = if is_miss(ln) {
                            bytes.len().saturating_sub(start)
                        } else {
                            (ln.trunc().max(0.0) as usize).min(bytes.len().saturating_sub(start))
                        };
                        d.push(mata_bytes_to_str(&bytes[start..start + take]));
                    }
                }
                Ok(Value::Str(SMat { r, c, d }))
            }
            "usubstr" | "udsubstr" => {
                nargs(name, v, 3, 3)?;
                let m = v[0].smat()?;
                let st_m = real(name, v, 1)?;
                let ln_m = real(name, v, 2)?;
                let r = m.r.max(st_m.r).max(ln_m.r);
                let c = m.c.max(st_m.c).max(ln_m.c);
                let pick_s = |i: usize, j: usize| &m.d[(if m.r == 1 { 0 } else { i }) * m.c + if m.c == 1 { 0 } else { j }];
                let pick_n = |x: &Mat, i: usize, j: usize| x.at(if x.r == 1 { 0 } else { i }, if x.c == 1 { 0 } else { j });
                let ok_dim = |dr: usize, dc: usize| (dr == 1 || dr == r) && (dc == 1 || dc == c);
                if !ok_dim(m.r, m.c) || !ok_dim(st_m.r, st_m.c) || !ok_dim(ln_m.r, ln_m.c) {
                    return Err(rc_err(3200, "substr(): arguments not conformable"));
                }
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let s = pick_s(i, j);
                        let start = pick_n(st_m, i, j);
                        let len = pick_n(ln_m, i, j);
                        let chars: Vec<char> = s.chars().collect();
                        let st = if start < 0.0 {
                            let from_end = (-start).trunc() as isize;
                            (chars.len() as isize - from_end).max(0) as usize
                        } else {
                            (start.max(1.0) as usize).saturating_sub(1)
                        };
                        let ln = if is_miss(len) || len < 0.0 { chars.len() } else { len as usize };
                        d.push(chars.iter().skip(st).take(ln).collect::<String>());
                    }
                }
                Ok(Value::Str(SMat { r, c, d }))
            }
            "subinstr" | "usubinstr" => {
                nargs(name, v, 3, 4)?;
                let m = v[0].smat()?;
                let from = text(name, v, 1)?;
                let to = text(name, v, 2)?;
                let count = if v.len() > 3 { num(name, v, 3)? } else { MISSING };
                let f = |s: &String| -> String {
                    if from.is_empty() {
                        return s.clone();
                    }
                    if is_miss(count) {
                        s.replace(&from, &to)
                    } else {
                        s.replacen(&from, &to, count as usize)
                    }
                };
                Ok(Value::Str(SMat { r: m.r, c: m.c, d: m.d.iter().map(f).collect() }))
            }
            "subinword" | "usubinword" => {
                nargs(name, v, 3, 4)?;
                let m = v[0].smat()?;
                let from = text(name, v, 1)?;
                let to = text(name, v, 2)?;
                let count = if v.len() > 3 { num(name, v, 3)? } else { MISSING };
                let max_rep = if is_miss(count) {
                    usize::MAX
                } else {
                    count.max(0.0) as usize
                };
                let f = |s: &String| -> String {
                    if from.is_empty() || max_rep == 0 {
                        return s.clone();
                    }
                    let mut out = String::with_capacity(s.len());
                    let bytes = s.as_bytes();
                    let mut i = 0usize;
                    let mut replaced = 0usize;
                    while i < bytes.len() {
                        if bytes[i].is_ascii_whitespace() {
                            out.push(bytes[i] as char);
                            i += 1;
                        } else {
                            let start = i;
                            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                                i += 1;
                            }
                            let word = &s[start..i];
                            if word == from && replaced < max_rep {
                                out.push_str(&to);
                                replaced += 1;
                            } else {
                                out.push_str(word);
                            }
                        }
                    }
                    out
                };
                Ok(Value::Str(SMat { r: m.r, c: m.c, d: m.d.iter().map(f).collect() }))
            }
            "strpos" => {
                nargs(name, v, 2, 2)?;
                let m = v[0].smat()?;
                let tm = v[1].smat()?;
                let r = m.r.max(tm.r);
                let c = m.c.max(tm.c);
                let ok_dim = |dr: usize, dc: usize| (dr == 1 || dr == r) && (dc == 1 || dc == c);
                if !ok_dim(m.r, m.c) || !ok_dim(tm.r, tm.c) {
                    return Err(rc_err(3200, "strpos(): arguments not conformable"));
                }
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let s = &m.d[(if m.r == 1 { 0 } else { i }) * m.c + if m.c == 1 { 0 } else { j }];
                        let t = &tm.d[(if tm.r == 1 { 0 } else { i }) * tm.c + if tm.c == 1 { 0 } else { j }];
                        d.push(match s.find(t.as_str()) {
                            Some(b) => (s[..b].chars().count() + 1) as f64,
                            None => 0.0,
                        });
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "strmatch" => {
                nargs(name, v, 2, 2)?;
                let m = v[0].smat()?;
                let tm = v[1].smat()?;
                let r = m.r.max(tm.r);
                let c = m.c.max(tm.c);
                let ok_dim = |dr: usize, dc: usize| (dr == 1 || dr == r) && (dc == 1 || dc == c);
                if !ok_dim(m.r, m.c) || !ok_dim(tm.r, tm.c) {
                    return Err(rc_err(3200, "strmatch(): arguments not conformable"));
                }
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let s = &m.d[(if m.r == 1 { 0 } else { i }) * m.c + if m.c == 1 { 0 } else { j }];
                        let pat = &tm.d[(if tm.r == 1 { 0 } else { i }) * tm.c + if tm.c == 1 { 0 } else { j }];
                        d.push(if crate::expression::stata_wildcard_match(s, pat) {
                            1.0
                        } else {
                            0.0
                        });
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "strrpos" | "ustrrpos" => {
                nargs(name, v, 2, 2)?;
                let m = v[0].smat()?;
                let tm = v[1].smat()?;
                let r = m.r.max(tm.r);
                let c = m.c.max(tm.c);
                let ok_dim = |dr: usize, dc: usize| (dr == 1 || dr == r) && (dc == 1 || dc == c);
                if !ok_dim(m.r, m.c) || !ok_dim(tm.r, tm.c) {
                    return Err(rc_err(3200, format!("{name}(): arguments not conformable")));
                }
                let is_uni = name == "ustrrpos";
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let s = &m.d[(if m.r == 1 { 0 } else { i }) * m.c + if m.c == 1 { 0 } else { j }];
                        let t = &tm.d[(if tm.r == 1 { 0 } else { i }) * tm.c + if tm.c == 1 { 0 } else { j }];
                        d.push(if t.is_empty() {
                            if is_uni {
                                (s.chars().count() + 1) as f64
                            } else {
                                (s.len() + 1) as f64
                            }
                        } else {
                            match s.rfind(t.as_str()) {
                                Some(b) => {
                                    if is_uni {
                                        (s[..b].chars().count() + 1) as f64
                                    } else {
                                        (b + 1) as f64
                                    }
                                }
                                None => 0.0,
                            }
                        });
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "strtoname" | "ustrtoname" => {
                nargs(name, v, 1, 2)?;
                let m = v[0].smat()?;
                let p = if v.len() == 2 {
                    let pm = real(name, v, 1)?;
                    pm.d.first().copied().unwrap_or(1.0)
                } else {
                    1.0
                };
                let is_uni = name == "ustrtoname";
                let d: Vec<String> = m
                    .d
                    .iter()
                    .map(|s| {
                        let mut out = String::new();
                        for ch in s.chars() {
                            let ok = if is_uni {
                                ch.is_alphanumeric() || ch == '_'
                            } else {
                                ch.is_ascii_alphanumeric() || ch == '_'
                            };
                            out.push(if ok { ch } else { '_' });
                        }
                        if p != 0.0 && out.chars().next().is_some_and(|c| c.is_ascii_digit()) {
                            out.insert(0, '_');
                        }
                        if out.len() > 32 {
                            let mut end = 32;
                            while end > 0 && !out.is_char_boundary(end) {
                                end -= 1;
                            }
                            out.truncate(end);
                        }
                        out
                    })
                    .collect();
                Ok(Value::Str(SMat { r: m.r, c: m.c, d }))
            }
            "strtoreal" => {
                let m = v[0].smat()?;
                Ok(Value::Real(Mat {
                    r: m.r,
                    c: m.c,
                    d: m.d.iter().map(|s| s.trim().parse::<f64>().unwrap_or(MISSING)).collect(),
                }))
            }
            "strofreal" => {
                nargs(name, v, 1, 2)?;
                let m = real(name, v, 0)?;
                let fmt_opt = if v.len() == 2 {
                    Some(text(name, v, 1)?)
                } else {
                    None
                };
                let mut d = Vec::with_capacity(m.d.len());
                for &x in &m.d {
                    if let Some(ref fmt) = fmt_opt {
                        let s = c_sprintf(fmt, &[Value::scalar(x)])?;
                        d.push(s.trim().to_string());
                    } else {
                        d.push(super::interp::fmt_num(x));
                    }
                }
                Ok(Value::Str(SMat { r: m.r, c: m.c, d }))
            }
            "sprintf" => {
                let fmt = text(name, v, 0)?;
                Ok(Value::string(c_sprintf(&fmt, &vals[1..])?))
            }
            "printf" => {
                let fmt = text(name, v, 0)?;
                let s = c_sprintf(&fmt, &vals[1..])?;
                let rendered = crate::interpreter::render_smcl_pub(&s);
                h.write_output(&rendered);
                Ok(Value::Void)
            }
            "plural" => {
                nargs(name, v, 2, 3)?;
                let n = v[0].num()?;
                let is_singular = !is_miss(n) && (n == 1.0 || n == -1.0);
                let s1 = v[1].text()?;
                if v.len() >= 3 {
                    let s2 = v[2].text()?;
                    let out = if is_singular {
                        s1
                    } else if let Some(suffix) = s2.strip_prefix('+') {
                        format!("{s1}{suffix}")
                    } else if let Some(strip) = s2.strip_prefix('-') {
                        s1.strip_suffix(strip).unwrap_or(&s1).to_string()
                    } else {
                        s2
                    };
                    Ok(Value::string(out))
                } else {
                    Ok(Value::string(if is_singular {
                        s1
                    } else {
                        format!("{s1}s")
                    }))
                }
            }
            "strproper" | "ustrtitle" => {
                nargs(name, v, 1, 1)?;
                let sm = v[0].smat()?;
                let d: Vec<String> = sm
                    .d
                    .iter()
                    .map(|s| {
                        let mut out = String::with_capacity(s.len());
                        let mut cap = true;
                        for ch in s.chars() {
                            if ch.is_alphabetic() {
                                if cap {
                                    for uc in ch.to_uppercase() {
                                        out.push(uc);
                                    }
                                    cap = false;
                                } else {
                                    for lc in ch.to_lowercase() {
                                        out.push(lc);
                                    }
                                }
                            } else {
                                out.push(ch);
                                cap = true;
                            }
                        }
                        out
                    })
                    .collect();
                Ok(Value::Str(SMat { r: sm.r, c: sm.c, d }))
            }
            "diag0cnt" => {
                nargs(name, v, 1, 1)?;
                let m = v[0].mat()?;
                let n = m.r.min(m.c);
                let cnt = (0..n).filter(|&i| m.at(i, i) == 0.0).count();
                Ok(Value::scalar(cnt as f64))
            }
            "edittozerotol" | "edittozero" => {
                nargs(name, v, 2, 2)?;
                let m = v[0].mat()?;
                let tol = v[1].num()?;
                let scale = if name == "edittozero" {
                    let s: f64 = m.d.iter().filter(|x| !is_miss(**x)).map(|x| x.abs()).sum();
                    let n = m.d.iter().filter(|x| !is_miss(**x)).count().max(1) as f64;
                    tol * f64::EPSILON * (s / n).max(1.0)
                } else {
                    tol
                };
                let d: Vec<f64> = m
                    .d
                    .iter()
                    .map(|&x| if !is_miss(x) && x.abs() <= scale { 0.0 } else { x })
                    .collect();
                Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
            }
            "makesymmetric" => {
                nargs(name, v, 1, 1)?;
                let m = v[0].mat()?;
                if m.r != m.c {
                    return Err(rc_err(3205, "makesymmetric(): square matrix required"));
                }
                let mut out = m.clone();
                for i in 0..m.r {
                    for j in (i + 1)..m.c {
                        out.d[i * m.c + j] = m.d[j * m.c + i];
                    }
                }
                Ok(Value::Real(out))
            }
            "convolve" => {
                nargs(name, v, 2, 2)?;
                let a = v[0].mat()?;
                let b = v[1].mat()?;
                let is_row = a.r == 1 && b.r == 1 && (a.c > 1 || b.c > 1);
                let na = a.d.len();
                let nb = b.d.len();
                if na == 0 || nb == 0 {
                    return Ok(Value::Real(if is_row {
                        Mat { r: 1, c: 0, d: vec![] }
                    } else {
                        Mat { r: 0, c: 1, d: vec![] }
                    }));
                }
                let n = na + nb - 1;
                let mut out = vec![0.0f64; n];
                for i in 0..na {
                    let ai = a.d[i];
                    for j in 0..nb {
                        out[i + j] += ai * b.d[j];
                    }
                }
                Ok(Value::Real(if is_row {
                    Mat { r: 1, c: n, d: out }
                } else {
                    Mat { r: n, c: 1, d: out }
                }))
            }
            "tokens" => {
                nargs(name, v, 1, 2)?;
                let s = text(name, v, 0)?;
                let pchars = if v.len() > 1 { Some(text(name, v, 1)?) } else { None };
                let t = tokens_of(&s, pchars.as_deref());
                if t.is_empty() {
                    Ok(Value::Str(SMat { r: 1, c: 0, d: vec![] }))
                } else {
                    Ok(Value::Str(SMat::row(t)))
                }
            }
            "ustrfrom" => {
                nargs(name, v, 3, 3)?;
                let sm = v[0].smat()?;
                let enc = text(name, v, 1)?.trim().to_ascii_lowercase();
                let d: Vec<String> = sm
                    .d
                    .iter()
                    .map(|s| {
                        let raw = mata_str_to_bytes(s);
                        decode_bytes_with_encoding(&raw, &enc)
                    })
                    .collect();
                Ok(Value::Str(SMat { r: sm.r, c: sm.c, d }))
            }
            "ustrto" => {
                nargs(name, v, 3, 3)?;
                let sm = v[0].smat()?;
                let enc = text(name, v, 1)?.trim().to_ascii_lowercase();
                let mode = v[2].num().unwrap_or(1.0).trunc() as i32;
                let d: Vec<String> = sm
                    .d
                    .iter()
                    .map(|s| {
                        let encoded = encode_str_with_encoding(s, &enc, mode);
                        mata_bytes_to_str(&encoded)
                    })
                    .collect();
                Ok(Value::Str(SMat { r: sm.r, c: sm.c, d }))
            }
            "invtokens" => {
                nargs(name, v, 1, 2)?;
                let m = v[0].smat()?;
                let sep = if v.len() > 1 { text(name, v, 1)? } else { " ".to_string() };
                Ok(Value::string(m.d.join(&sep)))
            }
            "display" => {
                if let Some(val) = v.first() {
                    match val {
                        Value::Str(m) if m.d.len() == 1 => {
                            let rendered = crate::interpreter::render_smcl_pub(&m.d[0]);
                            h.write_output(&format!("{rendered}\n"));
                        }
                        other => {
                            if !h.quiet() {
                                super::interp::print_value(other);
                            }
                        }
                    }
                }
                Ok(Value::Void)
            }
            "displayflush" => {
                use std::io::Write;
                let _ = std::io::stdout().flush();
                Ok(Value::Void)
            }
            "errprintf" => {
                let fmt = text(name, v, 0)?;
                let s = c_sprintf(&fmt, &vals[1..])?;
                if !h.quiet() {
                    let rendered = crate::interpreter::render_smcl_pub(&s);
                    eprint!("{rendered}");
                    crate::output::record_to_logs_only(&rendered);
                }
                Ok(Value::Void)
            }
            "liststruct" => {
                if !h.quiet() {
                    if let Some(val) = v.first() {
                        match val {
                            Value::Obj(o) => {
                                let b = o.borrow();
                                println!("  struct {}", b.class);
                                let mut keys: Vec<_> = b.fields.keys().collect();
                                keys.sort();
                                for k in keys {
                                    println!("    {k}: {:?}", b.fields[k]);
                                }
                            }
                            other => super::interp::print_value(other),
                        }
                    }
                }
                Ok(Value::Void)
            }
            "stataversion" => Ok(Value::scalar(1900.0)),
            "favorspeed" => Ok(Value::scalar(1.0)),
            "hasmissing" => {
                nargs(name, v, 1, 1)?;
                let m = real(name, v, 0)?;
                Ok(Value::bool(m.d.iter().any(|&x| is_miss(x))))
            }
            "any" => {
                let m = real(name, v, 0)?;
                Ok(Value::bool(m.d.iter().any(|&x| x != 0.0)))
            }
            "all" => {
                let m = real(name, v, 0)?;
                Ok(Value::bool(m.d.iter().all(|&x| x != 0.0)))
            }
            "anyof" | "allof" => {
                nargs(name, v, 2, 2)?;
                let is_any = name == "anyof";
                let res = match (&v[0], &v[1]) {
                    (Value::Real(a), Value::Real(b)) => {
                        let target = b.d.first().copied().unwrap_or(MISSING);
                        let eq = |&x: &f64| if is_miss(target) { is_miss(x) } else { x == target };
                        if is_any { a.d.iter().any(eq) } else { a.d.iter().all(eq) }
                    }
                    (Value::Str(a), Value::Str(b)) => {
                        let target = b.d.first().map(String::as_str).unwrap_or("");
                        if is_any { a.d.iter().any(|s| s == target) } else { a.d.iter().all(|s| s == target) }
                    }
                    _ => return Err(rc_err(3250, format!("{name}(): type mismatch"))),
                };
                Ok(Value::bool(res))
            }
            "eltype" => {
                nargs(name, v, 1, 1)?;
                Ok(Value::string(v[0].type_name()))
            }
            "orgtype" => {
                nargs(name, v, 1, 1)?;
                let (r, c) = match &v[0] {
                    Value::Real(m) => (m.r, m.c),
                    Value::Complex(m) => (m.r, m.c),
                    Value::Str(m) => (m.r, m.c),
                    Value::PMat(m) => (m.r, m.c),
                    _ => (1, 1),
                };
                let org = if r == 1 && c == 1 {
                    "scalar"
                } else if r == 1 {
                    "rowvector"
                } else if c == 1 {
                    "colvector"
                } else {
                    "matrix"
                };
                Ok(Value::string(org))
            }
            "classname" => {
                nargs(name, v, 1, 1)?;
                let cname = match &v[0] {
                    Value::Obj(o) => o.borrow().class.clone(),
                    Value::Assoc(_) => "AssociativeArray".to_string(),
                    _ => String::new(),
                };
                Ok(Value::string(cname))
            }
            "structname" => {
                nargs(name, v, 1, 1)?;
                let sname = match &v[0] {
                    Value::Obj(o) if o.borrow().is_struct => o.borrow().class.clone(),
                    _ => String::new(),
                };
                Ok(Value::string(sname))
            }
            "setbreakintr" => Ok(Value::scalar(0.0)),
            "missingof" => {
                nargs(name, v, 1, 1)?;
                match &v[0] {
                    Value::Str(_) => Ok(Value::string("")),
                    _ => Ok(Value::scalar(MISSING)),
                }
            }
            "rangen" => {
                nargs(name, v, 3, 3)?;
                let a = num(name, v, 0)?;
                let b = num(name, v, 1)?;
                let n = num(name, v, 2)?.round() as usize;
                if n == 0 {
                    return Ok(Value::Real(Mat::col(vec![])));
                }
                if n == 1 {
                    return Ok(Value::Real(Mat::col(vec![a])));
                }
                let step = (b - a) / ((n - 1) as f64);
                let d: Vec<f64> = (0..n).map(|i| if i == n - 1 { b } else { a + i as f64 * step }).collect();
                Ok(Value::Real(Mat::col(d)))
            }
            "colminmax" => {
                nargs(name, v, 1, 1)?;
                let m = real(name, v, 0)?;
                let mut mins = vec![MISSING; m.c];
                let mut maxs = vec![MISSING; m.c];
                for j in 0..m.c {
                    let mut lo = f64::INFINITY;
                    let mut hi = f64::NEG_INFINITY;
                    for i in 0..m.r {
                        let x = m.at(i, j);
                        if !is_miss(x) {
                            if x < lo { lo = x; }
                            if x > hi { hi = x; }
                        }
                    }
                    if lo.is_finite() {
                        mins[j] = lo;
                        maxs[j] = hi;
                    }
                }
                mins.extend(maxs);
                Ok(Value::Real(Mat { r: 2, c: m.c, d: mins }))
            }
            "minmax" => {
                let m = real(name, v, 0)?;
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for &x in &m.d {
                    if !is_miss(x) {
                        if x < lo { lo = x; }
                        if x > hi { hi = x; }
                    }
                }
                if lo.is_infinite() {
                    Ok(Value::Real(Mat::row(vec![MISSING, MISSING])))
                } else {
                    Ok(Value::Real(Mat::row(vec![lo, hi])))
                }
            }
            "quadsum" => {
                let m = real(name, v, 0)?;
                let s: f64 = m.d.iter().filter(|&&x| !is_miss(x)).sum();
                Ok(Value::scalar(s))
            }
            "panelsubmatrix" => {
                nargs(name, v, 3, 3)?;
                let x = real(name, v, 0)?;
                let i = num(name, v, 1)?.round() as usize;
                let info = real(name, v, 2)?;
                if i == 0 || i > info.r || info.c < 2 {
                    return Err(rc_err(3300, "panelsubmatrix(): panel index out of range"));
                }
                let r1 = (info.at(i - 1, 0) as usize).saturating_sub(1);
                let r2 = (info.at(i - 1, 1) as usize).min(x.r);
                if r1 >= r2 {
                    return Ok(Value::Real(Mat { r: 0, c: x.c, d: vec![] }));
                }
                let mut d = Vec::with_capacity((r2 - r1) * x.c);
                for r in r1..r2 {
                    d.extend_from_slice(&x.d[r * x.c..(r + 1) * x.c]);
                }
                Ok(Value::Real(Mat { r: r2 - r1, c: x.c, d }))
            }
            "fileexists" => {
                let raw = text(name, v, 0)?;
                let ok = h.resolve_path(&raw).map(|p| p.is_file()).unwrap_or(false);
                Ok(Value::bool(ok))
            }
            "direxists" => {
                let raw = text(name, v, 0)?;
                let ok = h.resolve_path(&raw).map(|p| p.is_dir()).unwrap_or(false);
                Ok(Value::bool(ok))
            }
            "_unlink" => {
                let raw = text(name, v, 0)?;
                let code = match h.resolve_path(&raw) {
                    Ok(p) => match std::fs::remove_file(&p) {
                        Ok(()) => 0.0,
                        Err(e) if e.kind() == std::io::ErrorKind::NotFound => 0.0,
                        Err(_) => -601.0,
                    },
                    Err(_) => -601.0,
                };
                Ok(Value::scalar(code))
            }
            "_rmdir" => {
                nargs(name, v, 1, 1)?;
                let raw = text(name, v, 0)?;
                let code = match h.resolve_path(&raw) {
                    Ok(p) => match std::fs::remove_dir(&p) {
                        Ok(()) => 0.0,
                        Err(_) => -693.0,
                    },
                    Err(_) => -693.0,
                };
                Ok(Value::scalar(code))
            }
            "pathjoin" => {
                nargs(name, v, 2, 2)?;
                let a = text(name, v, 0)?;
                let b = text(name, v, 1)?;
                let p = std::path::Path::new(&a).join(&b);
                Ok(Value::string(p.display().to_string()))
            }
            "pathisabs" => {
                nargs(name, v, 1, 1)?;
                let a = text(name, v, 0)?;
                let bytes = a.as_bytes();
                let is_abs = a.starts_with('/')
                    || a.starts_with('\\')
                    || (bytes.len() >= 2 && bytes[0].is_ascii_alphabetic() && bytes[1] == b':');
                Ok(Value::scalar(if is_abs { 1.0 } else { 0.0 }))
            }
            "pathisurl" => {
                nargs(name, v, 1, 1)?;
                let low = text(name, v, 0)?.trim().to_ascii_lowercase();
                let is_url = low.starts_with("http://")
                    || low.starts_with("https://")
                    || low.starts_with("ftp://")
                    || low.starts_with("file://");
                Ok(Value::scalar(if is_url { 1.0 } else { 0.0 }))
            }
            "pathbasename" => {
                let a = text(name, v, 0)?;
                let b = std::path::Path::new(&a)
                    .file_name()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default();
                Ok(Value::string(b))
            }
            "pathgetparent" => {
                let a = text(name, v, 0)?;
                let parent = std::path::Path::new(&a)
                    .parent()
                    .map(|p| p.display().to_string())
                    .unwrap_or_default();
                Ok(Value::string(parent))
            }
            "pathsuffix" => {
                let a = text(name, v, 0)?;
                let ext = std::path::Path::new(&a)
                    .extension()
                    .map(|e| format!(".{}", e.to_string_lossy()))
                    .unwrap_or_default();
                Ok(Value::string(ext))
            }
            "pwd" => h.c_value("pwd"),
            "chdir" => {
                nargs(name, v, 1, 1)?;
                let raw = text(name, v, 0)?;
                h.chdir(&raw)?;
                Ok(Value::Void)
            }
            "_chdir" => {
                nargs(name, v, 1, 1)?;
                let raw = text(name, v, 0)?;
                match h.chdir(&raw) {
                    Ok(()) => Ok(Value::scalar(0.0)),
                    Err(_) => Ok(Value::scalar(-170.0)),
                }
            }
            "dir" => {
                nargs(name, v, 3, 4)?;
                let raw_dir = text(name, v, 0)?;
                let kind = text(name, v, 1)?.trim().to_ascii_lowercase();
                let pattern = text(name, v, 2)?;
                let complete = if v.len() >= 4 {
                    num(name, v, 3).unwrap_or(0.0) != 0.0
                } else {
                    false
                };
                let dir_path = h.resolve_path(&raw_dir)?;
                let mut out: Vec<String> = Vec::new();
                if let Ok(entries) = std::fs::read_dir(&dir_path) {
                    let pat_low = pattern.to_ascii_lowercase();
                    for entry in entries.flatten() {
                        let fname = entry.file_name().to_string_lossy().into_owned();
                        if fname == "." || fname == ".." {
                            continue;
                        }
                        let Ok(ft) = entry.file_type() else {
                            continue;
                        };
                        let kind_ok = match kind.as_str() {
                            "files" | "file" => ft.is_file(),
                            "dirs" | "dir" => ft.is_dir(),
                            "other" => !ft.is_file() && !ft.is_dir(),
                            _ => false,
                        };
                        if !kind_ok {
                            continue;
                        }
                        if mata_glob_match(&pat_low, &fname.to_ascii_lowercase()) {
                            if complete {
                                out.push(dir_path.join(&fname).display().to_string());
                            } else {
                                out.push(fname);
                            }
                        }
                    }
                }
                out.sort();
                let r = out.len();
                Ok(Value::Str(SMat { r, c: 1, d: out }))
            }
            "norm" => {
                nargs(name, v, 1, 2)?;
                let m = real(name, v, 0)?;
                if m.r == 0 || m.c == 0 {
                    return Ok(Value::scalar(0.0));
                }
                if m.d.iter().any(|&x| is_miss(x)) {
                    return Ok(Value::scalar(MISSING));
                }
                let p = if v.len() == 2 { real(name, v, 1)?.at(0, 0) } else { 2.0 };
                let is_vec = m.r == 1 || m.c == 1;
                let res = if is_vec {
                    if is_miss(p) {
                        m.d.iter().map(|x| x.abs()).fold(0.0_f64, f64::max)
                    } else if p == 0.0 || p == 2.0 {
                        let sc = m.d.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
                        if sc == 0.0 {
                            0.0
                        } else {
                            sc * m.d.iter().map(|x| (x / sc).powi(2)).sum::<f64>().sqrt()
                        }
                    } else if p == 1.0 {
                        m.d.iter().map(|x| x.abs()).sum::<f64>()
                    } else if p > 0.0 {
                        let sc = m.d.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
                        if sc == 0.0 {
                            0.0
                        } else {
                            sc * m.d.iter().map(|x| (x.abs() / sc).powf(p)).sum::<f64>().powf(1.0 / p)
                        }
                    } else {
                        MISSING
                    }
                } else if p == 0.0 {
                    // Frobenius norm (range-safe)
                    let sc = m.d.iter().map(|x| x.abs()).fold(0.0_f64, f64::max);
                    if sc == 0.0 {
                        0.0
                    } else {
                        sc * m.d.iter().map(|x| (x / sc).powi(2)).sum::<f64>().sqrt()
                    }
                } else if p == 1.0 {
                    // max column sum of abs
                    let mut best = 0.0_f64;
                    for j in 0..m.c {
                        let s: f64 = (0..m.r).map(|i| m.at(i, j).abs()).sum();
                        best = best.max(s);
                    }
                    best
                } else if is_miss(p) {
                    // inf norm: max row sum of abs
                    let mut best = 0.0_f64;
                    for i in 0..m.r {
                        let s: f64 = (0..m.c).map(|j| m.at(i, j).abs()).sum();
                        best = best.max(s);
                    }
                    best
                } else if p == 2.0 {
                    let (_, s, _) = svd_decomp(m)?;
                    s.d.iter().copied().fold(0.0_f64, f64::max)
                } else {
                    MISSING
                };
                Ok(Value::scalar(res))
            }
            "maxdouble" => {
                nargs(name, v, 0, 0)?;
                Ok(Value::scalar(8.988465674311579e307))
            }
            "mindouble" => {
                nargs(name, v, 0, 0)?;
                Ok(Value::scalar(-f64::MAX))
            }
            "smallestdouble" => {
                nargs(name, v, 0, 0)?;
                Ok(Value::scalar(f64::MIN_POSITIVE))
            }
            "epsilon" => {
                nargs(name, v, 1, 1)?;
                let m = real(name, v, 0)?;
                let eps = |x: f64| -> f64 {
                    if is_miss(x) {
                        MISSING
                    } else if x == 0.0 || x.abs() < f64::MIN_POSITIVE {
                        f64::from_bits(1)
                    } else {
                        let a = x.abs();
                        f64::from_bits(a.to_bits() + 1) - a
                    }
                };
                Ok(Value::Real(Mat { r: m.r, c: m.c, d: m.d.iter().map(|&x| eps(x)).collect() }))
            }
            "pathrmsuffix" => {
                let a = text(name, v, 0)?;
                let s = match a.rfind('.') {
                    Some(dot) if a[dot..].find(['/', '\\']).is_none() => a[..dot].to_string(),
                    _ => a,
                };
                Ok(Value::string(s))
            }
            "unlink" => {
                let raw = text(name, v, 0)?;
                let path = h.resolve_path(&raw)?;
                std::fs::remove_file(&path).map_err(|e| rc_err(603, format!("unlink({raw}): {e}")))?;
                Ok(Value::Void)
            }
            "isfleeting" => Ok(Value::scalar(0.0)),
            "_mkdir" => {
                let raw = text(name, v, 0)?;
                let rc = match h.resolve_path(&raw) {
                    Ok(path) => match std::fs::create_dir(&path) {
                        Ok(()) => 0.0,
                        Err(_) => 693.0,
                    },
                    Err(_) => 693.0,
                };
                Ok(Value::scalar(rc))
            }
            "mkdir" => {
                let raw = text(name, v, 0)?;
                let path = h.resolve_path(&raw)?;
                std::fs::create_dir(&path).map_err(|e| rc_err(693, format!("mkdir({raw}): {e}")))?;
                Ok(Value::Void)
            }
            "isreal" => Ok(Value::bool(matches!(v[0], Value::Real(_)))),
            "isrealvalues" => Ok(Value::bool(match &v[0] {
                Value::Real(_) => true,
                Value::Complex(m) => m.d.iter().all(|&(_, im)| im == 0.0),
                _ => false,
            })),
            "iscomplex" => Ok(Value::bool(matches!(v[0], Value::Complex(_)))),
            "ispointer" => Ok(Value::bool(match &v[0] {
                Value::Ptr(_) | Value::Func(_) => true,
                Value::PMat(m) => m
                    .d
                    .first()
                    .is_none_or(|x| matches!(x, Value::Ptr(_) | Value::Func(_))),
                _ => false,
            })),
            "isstring" => Ok(Value::bool(matches!(v[0], Value::Str(_)))),
            "exit" | "_exit" => {
                let rc = if v.is_empty() { 0 } else { num(name, v, 0)? as i32 };
                if rc == 0 {
                    Ok(Value::Void)
                } else {
                    Err(rc_err(rc, ""))
                }
            }
            "assert" => {
                nargs(name, v, 1, 1)?;
                if !v[0].truthy()? {
                    return Err(rc_err(3498, "assertion is false"));
                }
                Ok(Value::Void)
            }
            "_error" | "error" => {
                let (rc, msg) = match v.first() {
                    Some(Value::Real(m)) => (m.d.first().copied().unwrap_or(3000.0) as i32, v.get(1).and_then(|x| x.text().ok()).unwrap_or_default()),
                    Some(Value::Str(s)) => (3498, s.d.first().cloned().unwrap_or_default()),
                    _ => (3000, String::new()),
                };
                Err(rc_err(rc, msg))
            }
            "hash1" => {
                nargs(name, v, 1, 3)?;
                let n: u64 = if v.len() >= 2 {
                    let nv = num(name, v, 1)?;
                    if is_miss(nv) {
                        2_147_483_647
                    } else if nv < 1.0 {
                        return Err(rc_err(3300, "hash1(): n must be >= 1"));
                    } else {
                        nv.round() as u64
                    }
                } else {
                    2_147_483_647
                };
                let case_sensitive = if v.len() >= 3 {
                    let cv = num(name, v, 2)?;
                    !is_miss(cv) && cv != 0.0
                } else {
                    true
                };
                // FNV-1a 64-bit hash mapped deterministically into 1..=n (matching Stata [M-5] hash1).
                let hash_bytes = |h: &mut u64, bytes: &[u8]| {
                    for &b in bytes {
                        *h ^= b as u64;
                        *h = h.wrapping_mul(0x100_0000_01b3);
                    }
                };
                let mut h: u64 = 0xcbf2_9ce4_8422_2325;
                match &v[0] {
                    Value::Real(m) => {
                        for &x in &m.d {
                            let y = if x == 0.0 { 0.0 } else { x };
                            hash_bytes(&mut h, &y.to_bits().to_le_bytes());
                        }
                    }
                    Value::Str(m) => {
                        for s in &m.d {
                            if case_sensitive {
                                hash_bytes(&mut h, s.as_bytes());
                            } else {
                                hash_bytes(&mut h, s.to_ascii_lowercase().as_bytes());
                            }
                            hash_bytes(&mut h, &[0xff]);
                        }
                    }
                    _ => return Err(rc_err(3250, "hash1(): real or string expected")),
                }
                Ok(Value::scalar(((h % n) + 1) as f64))
            }
            "vec" => {
                nargs(name, v, 1, 1)?;
                // Stata vec() is transmorphic and stacks columns top-to-bottom, left-to-right.
                match &v[0] {
                    Value::Real(m) => {
                        let mut d = Vec::with_capacity(m.d.len());
                        for j in 0..m.c {
                            for i in 0..m.r {
                                d.push(m.at(i, j));
                            }
                        }
                        Ok(Value::Real(Mat::col(d)))
                    }
                    Value::Str(m) => {
                        let mut d = Vec::with_capacity(m.d.len());
                        for j in 0..m.c {
                            for i in 0..m.r {
                                d.push(m.d[i * m.c + j].clone());
                            }
                        }
                        Ok(Value::Str(SMat { r: d.len(), c: 1, d }))
                    }
                    Value::Complex(m) => {
                        let mut d = Vec::with_capacity(m.d.len());
                        for j in 0..m.c {
                            for i in 0..m.r {
                                d.push(m.d[i * m.c + j]);
                            }
                        }
                        Ok(Value::Complex(super::value::CMat { r: d.len(), c: 1, d }))
                    }
                    Value::PMat(m) => {
                        let mut d = Vec::with_capacity(m.d.len());
                        for j in 0..m.c {
                            for i in 0..m.r {
                                d.push(m.d[i * m.c + j].clone());
                            }
                        }
                        Ok(Value::PMat(super::value::PMat { r: d.len(), c: 1, d }))
                    }
                    _ => Err(rc_err(3250, "vec(): matrix expected")),
                }
            }
            "polyroots" => {
                // [M-5] polyroots(p): complex roots of c[0] + c[1]*x + ... + c[n-1]*x^(n-1)
                nargs(name, v, 1, 1)?;
                let coeffs: Vec<(f64, f64)> = match &v[0] {
                    Value::Real(m) => m.d.iter().map(|&x| (x, 0.0)).collect(),
                    Value::Complex(m) => m.d.clone(),
                    _ => return Err(rc_err(3250, "polyroots(): numeric vector expected")),
                };
                if coeffs.iter().any(|&(re, im)| is_miss(re) || is_miss(im)) {
                    let n = coeffs.len().saturating_sub(1);
                    return Ok(Value::Complex(super::value::CMat {
                        r: 1,
                        c: n,
                        d: vec![(MISSING, MISSING); n],
                    }));
                }
                // Trim trailing zero coefficients (highest powers)
                let mut hi = coeffs.len();
                while hi > 0 && coeffs[hi - 1].0 == 0.0 && coeffs[hi - 1].1 == 0.0 {
                    hi -= 1;
                }
                if hi <= 1 {
                    return Ok(Value::Complex(super::value::CMat { r: 1, c: 0, d: Vec::new() }));
                }
                // Count leading zeros (roots at 0)
                let mut lo = 0usize;
                while lo < hi && coeffs[lo].0 == 0.0 && coeffs[lo].1 == 0.0 {
                    lo += 1;
                }
                let mut roots: Vec<(f64, f64)> = vec![(0.0, 0.0); lo];
                let slice = &coeffs[lo..hi];
                let deg = slice.len() - 1;
                if deg == 1 {
                    // c0 + c1*x = 0 => x = -c0 / c1
                    let (a0, b0) = slice[0];
                    let (a1, b1) = slice[1];
                    let den = a1 * a1 + b1 * b1;
                    roots.push((-(a0 * a1 + b0 * b1) / den, -(b0 * a1 - a0 * b1) / den));
                } else if deg >= 2 {
                    // Normalize monic: a[k] = c[k] / c[deg]
                    let (lr, li) = slice[deg];
                    let lden = lr * lr + li * li;
                    let cdiv = |(ar, ai): (f64, f64), (br, bi): (f64, f64)| -> (f64, f64) {
                        let d = br * br + bi * bi;
                        ((ar * br + ai * bi) / d, (ai * br - ar * bi) / d)
                    };
                    let cmul = |(ar, ai): (f64, f64), (br, bi): (f64, f64)| -> (f64, f64) {
                        (ar * br - ai * bi, ar * bi + ai * br)
                    };
                    let mut a: Vec<(f64, f64)> = Vec::with_capacity(deg + 1);
                    for &(cr, ci) in slice {
                        a.push(((cr * lr + ci * li) / lden, (ci * lr - cr * li) / lden));
                    }
                    // Cauchy upper bound for initial circle radius
                    let mut max_c = 0.0f64;
                    for &(cr, ci) in &a[..deg] {
                        let mag = cr.hypot(ci);
                        if mag > max_c {
                            max_c = mag;
                        }
                    }
                    let radius = (1.0 + max_c).clamp(0.5, 1e6);
                    // Asymmetric initial guesses on circle of radius `radius`
                    let mut z: Vec<(f64, f64)> = (0..deg)
                        .map(|k| {
                            let angle = 2.0 * std::f64::consts::PI * (k as f64) / (deg as f64) + 0.1234567;
                            let r_k = radius * (0.9 + 0.2 * ((k % 3) as f64) / 2.0);
                            (r_k * angle.cos(), r_k * angle.sin())
                        })
                        .collect();
                    // Aberth–Ehrlich iterations
                    for _iter in 0..400 {
                        let mut max_step = 0.0f64;
                        for k in 0..deg {
                            let zk = z[k];
                            // Horner evaluation of p(zk) and p'(zk)
                            let mut p = a[deg];
                            let mut dp = (0.0, 0.0);
                            for j in (0..deg).rev() {
                                let t = cmul(dp, zk);
                                dp = (t.0 + p.0, t.1 + p.1);
                                let tp = cmul(p, zk);
                                p = (tp.0 + a[j].0, tp.1 + a[j].1);
                            }
                            if p.0.hypot(p.1) < 1e-15 {
                                continue;
                            }
                            if dp.0.hypot(dp.1) < 1e-30 {
                                z[k] = (zk.0 + 1e-7, zk.1 + 1e-7);
                                continue;
                            }
                            let w = cdiv(p, dp);
                            let mut sum = (0.0, 0.0);
                            for j in 0..deg {
                                if j == k {
                                    continue;
                                }
                                let diff = (zk.0 - z[j].0, zk.1 - z[j].1);
                                if diff.0.hypot(diff.1) > 1e-30 {
                                    let inv = cdiv((1.0, 0.0), diff);
                                    sum = (sum.0 + inv.0, sum.1 + inv.1);
                                }
                            }
                            let ws = cmul(w, sum);
                            let denom = (1.0 - ws.0, -ws.1);
                            let step = if denom.0.hypot(denom.1) > 1e-30 {
                                cdiv(w, denom)
                            } else {
                                w
                            };
                            z[k] = (zk.0 - step.0, zk.1 - step.1);
                            let smag = step.0.hypot(step.1);
                            if smag > max_step {
                                max_step = smag;
                            }
                        }
                        if max_step < 1e-14 {
                            break;
                        }
                    }
                    // Clean near-zero imaginary noise for real roots
                    for (re, im) in &mut z {
                        if im.abs() < 1e-12 * re.abs().max(1.0) {
                            *im = 0.0;
                        }
                    }
                    // For real polynomials, symmetrize complex conjugate pairs so
                    // Re(z_i) == Re(z_j) bit-for-bit (matching Stata/LAPACK Schur output).
                    let all_real = coeffs.iter().all(|&(_, im)| im == 0.0);
                    if all_real {
                        let mut paired = vec![false; z.len()];
                        for i in 0..z.len() {
                            if paired[i] || z[i].1 == 0.0 {
                                continue;
                            }
                            let mut best_j = None;
                            let mut best_dist = f64::INFINITY;
                            for j in (i + 1)..z.len() {
                                if paired[j] || z[j].1 == 0.0 {
                                    continue;
                                }
                                let d = (z[i].0 - z[j].0).hypot(z[i].1 + z[j].1);
                                if d < best_dist {
                                    best_dist = d;
                                    best_j = Some(j);
                                }
                            }
                            if let Some(j) = best_j {
                                let scale = z[i].0.hypot(z[i].1).max(1.0);
                                if best_dist < 1e-7 * scale {
                                    let re = 0.5 * (z[i].0 + z[j].0);
                                    let im = 0.5 * (z[i].1.abs() + z[j].1.abs());
                                    z[i] = (re, im);
                                    z[j] = (re, -im);
                                    paired[i] = true;
                                    paired[j] = true;
                                }
                            }
                        }
                    }
                    roots.extend(z);
                }
                Ok(Value::Complex(super::value::CMat {
                    r: 1,
                    c: roots.len(),
                    d: roots,
                }))
            }
            "polyadd" => {
                nargs(name, v, 2, 2)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                let n = a.d.len().max(b.d.len());
                let mut d = Vec::with_capacity(n);
                for i in 0..n {
                    let av = a.d.get(i).copied().unwrap_or(0.0);
                    let bv = b.d.get(i).copied().unwrap_or(0.0);
                    d.push(if is_miss(av) || is_miss(bv) { MISSING } else { av + bv });
                }
                Ok(Value::Real(Mat::row(d)))
            }
            "polymult" => {
                nargs(name, v, 2, 2)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                if a.d.is_empty() || b.d.is_empty() {
                    return Ok(Value::Real(Mat::row(Vec::new())));
                }
                let n = a.d.len() + b.d.len() - 1;
                if a.d.iter().any(|&x| is_miss(x)) || b.d.iter().any(|&x| is_miss(x)) {
                    return Ok(Value::Real(Mat::row(vec![MISSING; n])));
                }
                let mut d = vec![0.0; n];
                for (i, &av) in a.d.iter().enumerate() {
                    for (j, &bv) in b.d.iter().enumerate() {
                        d[i + j] += av * bv;
                    }
                }
                Ok(Value::Real(Mat::row(d)))
            }
            "polyderiv" => {
                nargs(name, v, 2, 2)?;
                let c = real(name, v, 0)?;
                let k_f = v[1].num()?;
                if is_miss(k_f) || k_f < 0.0 {
                    return Err(rc_err(3300, "polyderiv(): derivative order must be >= 0"));
                }
                let k = k_f.trunc() as usize;
                if k == 0 {
                    return Ok(Value::Real(Mat::row(c.d.clone())));
                }
                if k >= c.d.len() {
                    return Ok(Value::Real(Mat::scalar(0.0)));
                }
                let mut cur = c.d.clone();
                for _ in 0..k {
                    if cur.len() <= 1 {
                        cur = vec![0.0];
                        break;
                    }
                    let mut next = Vec::with_capacity(cur.len() - 1);
                    for (i, &val) in cur.iter().enumerate().skip(1) {
                        next.push(if is_miss(val) { MISSING } else { val * (i as f64) });
                    }
                    cur = next;
                }
                Ok(Value::Real(Mat::row(cur)))
            }
            "polyinteg" => {
                nargs(name, v, 2, 2)?;
                let c = real(name, v, 0)?;
                let k_f = v[1].num()?;
                if is_miss(k_f) || k_f < 0.0 {
                    return Err(rc_err(3300, "polyinteg(): integration order must be >= 0"));
                }
                let k = k_f.trunc() as usize;
                let mut cur = c.d.clone();
                for _ in 0..k {
                    let mut next = Vec::with_capacity(cur.len() + 1);
                    next.push(0.0);
                    for (i, &val) in cur.iter().enumerate() {
                        next.push(if is_miss(val) { MISSING } else { val / ((i + 1) as f64) });
                    }
                    cur = next;
                }
                Ok(Value::Real(Mat::row(cur)))
            }
            "polyeval" => {
                nargs(name, v, 2, 2)?;
                let c = real(name, v, 0)?;
                let x = real(name, v, 1)?;
                let c_has_miss = c.d.iter().any(|&v| is_miss(v));
                let mut d = Vec::with_capacity(x.d.len());
                for &xv in &x.d {
                    if c_has_miss || is_miss(xv) {
                        d.push(MISSING);
                    } else {
                        let mut acc = 0.0;
                        for &cv in c.d.iter().rev() {
                            acc = acc * xv + cv;
                        }
                        d.push(acc);
                    }
                }
                Ok(Value::Real(Mat { r: x.r, c: x.c, d }))
            }
            // Stata date & calendar functions in Mata (elementwise / broadcast)
            "year" | "month" | "day" | "dow" | "doy" | "quarter" | "halfyear" | "week"
            | "mofd" | "dofm" | "qofd" | "dofq" | "hofd" | "dofh" | "yofd" | "dofy" => {
                nargs(name, v, 1, 1)?;
                let m = real(name, v, 0)?;
                let d: Vec<f64> = m
                    .d
                    .iter()
                    .map(|&x| {
                        if is_miss(x) {
                            return MISSING;
                        }
                        let di = x.floor() as i64;
                        match name {
                            "year" | "yofd" => crate::expression::stata_days_to_ymd(di).0 as f64,
                            "month" => crate::expression::stata_days_to_ymd(di).1 as f64,
                            "day" => crate::expression::stata_days_to_ymd(di).2 as f64,
                            "dow" => (di + 5).rem_euclid(7) as f64,
                            "doy" => {
                                let (y, _, _) = crate::expression::stata_days_to_ymd(di);
                                let jan1 = crate::expression::stata_mdy(1, 1, y).unwrap_or(0.0) as i64;
                                (di - jan1 + 1) as f64
                            }
                            "week" => {
                                let (y, _, _) = crate::expression::stata_days_to_ymd(di);
                                let jan1 = crate::expression::stata_mdy(1, 1, y).unwrap_or(0.0) as i64;
                                (((di - jan1) / 7) + 1).min(52) as f64
                            }
                            "quarter" => {
                                let (_, mo, _) = crate::expression::stata_days_to_ymd(di);
                                (((mo - 1) / 3) + 1) as f64
                            }
                            "halfyear" => {
                                let (_, mo, _) = crate::expression::stata_days_to_ymd(di);
                                (if mo <= 6 { 1 } else { 2 }) as f64
                            }
                            "mofd" => {
                                let (y, mo, _) = crate::expression::stata_days_to_ymd(di);
                                ((y as i64 - 1960) * 12 + (mo as i64 - 1)) as f64
                            }
                            "dofm" => {
                                let y = 1960 + di.div_euclid(12);
                                let mo = di.rem_euclid(12) + 1;
                                crate::expression::stata_mdy(mo as i32, 1, y as i32).unwrap_or(MISSING)
                            }
                            "qofd" => {
                                let (y, mo, _) = crate::expression::stata_days_to_ymd(di);
                                ((y as i64 - 1960) * 4 + ((mo as i64 - 1) / 3)) as f64
                            }
                            "dofq" => {
                                let y = 1960 + di.div_euclid(4);
                                let mo = di.rem_euclid(4) * 3 + 1;
                                crate::expression::stata_mdy(mo as i32, 1, y as i32).unwrap_or(MISSING)
                            }
                            "hofd" => {
                                let (y, mo, _) = crate::expression::stata_days_to_ymd(di);
                                ((y as i64 - 1960) * 2 + if mo <= 6 { 0 } else { 1 }) as f64
                            }
                            "dofh" => {
                                let y = 1960 + di.div_euclid(2);
                                let mo = di.rem_euclid(2) * 6 + 1;
                                crate::expression::stata_mdy(mo as i32, 1, y as i32).unwrap_or(MISSING)
                            }
                            "dofy" => {
                                crate::expression::stata_mdy(1, 1, di as i32).unwrap_or(MISSING)
                            }
                            _ => MISSING,
                        }
                    })
                    .collect();
                Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
            }
            "ym" | "yq" | "yh" | "yw" => {
                nargs(name, v, 2, 2)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                let res = ops::broadcast(a, b, |y, p| {
                    if is_miss(y) || is_miss(p) {
                        return MISSING;
                    }
                    let (yi, pi) = (y.trunc() as i64, p.trunc() as i64);
                    match name {
                        "ym" if (1..=12).contains(&pi) => ((yi - 1960) * 12 + (pi - 1)) as f64,
                        "yq" if (1..=4).contains(&pi) => ((yi - 1960) * 4 + (pi - 1)) as f64,
                        "yh" if (1..=2).contains(&pi) => ((yi - 1960) * 2 + (pi - 1)) as f64,
                        "yw" if (1..=52).contains(&pi) => ((yi - 1960) * 52 + (pi - 1)) as f64,
                        _ => MISSING,
                    }
                })?;
                Ok(Value::Real(res))
            }
            "mdy" => {
                nargs(name, v, 3, 3)?;
                let mm = real(name, v, 0)?;
                let dd = real(name, v, 1)?;
                let yy = real(name, v, 2)?;
                let r = mm.r.max(dd.r).max(yy.r);
                let c = mm.c.max(dd.c).max(yy.c);
                let get = |m: &Mat, i: usize, j: usize| -> f64 {
                    if m.r == 1 && m.c == 1 {
                        m.d[0]
                    } else if m.r == 1 {
                        m.d[j]
                    } else if m.c == 1 {
                        m.d[i]
                    } else {
                        m.at(i, j)
                    }
                };
                let mut d = Vec::with_capacity(r * c);
                for i in 0..r {
                    for j in 0..c {
                        let mv = get(mm, i, j);
                        let dv = get(dd, i, j);
                        let yv = get(yy, i, j);
                        if is_miss(mv) || is_miss(dv) || is_miss(yv) {
                            d.push(MISSING);
                        } else {
                            d.push(
                                crate::expression::stata_mdy(
                                    mv.trunc() as i32,
                                    dv.trunc() as i32,
                                    yv.trunc() as i32,
                                )
                                .unwrap_or(MISSING),
                            );
                        }
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "date" | "daily" => {
                nargs(name, v, 2, 3)?;
                let sm = v[0].smat()?;
                let mask = v[1].text()?;
                let topyear = if v.len() >= 3 {
                    let t = v[2].num()?;
                    if is_miss(t) { None } else { Some(t as i32) }
                } else {
                    None
                };
                let d: Vec<f64> = sm
                    .d
                    .iter()
                    .map(|s| {
                        crate::expression::parse_stata_date_mask(s, &mask, topyear)
                            .unwrap_or(MISSING)
                    })
                    .collect();
                Ok(Value::Real(Mat { r: sm.r, c: sm.c, d }))
            }
            "monthly" | "quarterly" | "halfyearly" | "yearly" => {
                nargs(name, v, 2, 3)?;
                let sm = v[0].smat()?;
                let mask = v[1].text()?;
                let topyear = if v.len() >= 3 {
                    let t = v[2].num()?;
                    if is_miss(t) { None } else { Some(t as i32) }
                } else {
                    None
                };
                let d: Vec<f64> = sm
                    .d
                    .iter()
                    .map(|s| parse_stata_periodic_str(s, &mask, name, topyear).unwrap_or(MISSING))
                    .collect();
                Ok(Value::Real(Mat { r: sm.r, c: sm.c, d }))
            }
            "rowshape" => {
                nargs(name, v, 2, 2)?;
                let r = dim(name, num(name, v, 1)?)?;
                match &v[0] {
                    Value::Real(m) => {
                        if r == 0 || m.d.len() % r != 0 {
                            return Err(rc_err(3200, "rowshape(): not conformable"));
                        }
                        let c = m.d.len() / r;
                        Ok(Value::Real(Mat { r, c, d: m.d.clone() }))
                    }
                    Value::Str(s) => {
                        if r == 0 || s.d.len() % r != 0 {
                            return Err(rc_err(3200, "rowshape(): not conformable"));
                        }
                        let c = s.d.len() / r;
                        Ok(Value::Str(SMat { r, c, d: s.d.clone() }))
                    }
                    _ => Err(rc_err(3250, "rowshape(): real or string matrix expected")),
                }
            }
            "colshape" => {
                nargs(name, v, 2, 2)?;
                let c = dim(name, num(name, v, 1)?)?;
                match &v[0] {
                    Value::Real(m) => {
                        if c == 0 || m.d.len() % c != 0 {
                            return Err(rc_err(3200, "colshape(): not conformable"));
                        }
                        let r = m.d.len() / c;
                        Ok(Value::Real(Mat { r, c, d: m.d.clone() }))
                    }
                    Value::Str(s) => {
                        if c == 0 || s.d.len() % c != 0 {
                            return Err(rc_err(3200, "colshape(): not conformable"));
                        }
                        let r = s.d.len() / c;
                        Ok(Value::Str(SMat { r, c, d: s.d.clone() }))
                    }
                    _ => Err(rc_err(3250, "colshape(): real or string matrix expected")),
                }
            }
            "vech" => {
                nargs(name, v, 1, 1)?;
                let m = real(name, v, 0)?;
                if m.r != m.c {
                    return Err(rc_err(3205, "vech(): square matrix expected"));
                }
                let n = m.r;
                let mut d = Vec::with_capacity(n * (n + 1) / 2);
                for j in 0..n {
                    for i in j..n {
                        d.push(m.at(i, j));
                    }
                }
                let len = d.len();
                Ok(Value::Real(Mat { r: len, c: 1, d }))
            }
            "invvech" => {
                nargs(name, v, 1, 1)?;
                let vec = real(name, v, 0)?;
                if vec.c != 1 && vec.r != 1 {
                    return Err(rc_err(3201, "invvech(): vector expected"));
                }
                let len = vec.d.len();
                let n = ((-1.0 + (1.0 + 8.0 * len as f64).sqrt()) / 2.0).round() as usize;
                if n * (n + 1) / 2 != len {
                    return Err(rc_err(3300, "invvech(): invalid vector length"));
                }
                let mut out = Mat::filled(n, n, 0.0);
                let mut idx = 0;
                for j in 0..n {
                    for i in j..n {
                        let val = vec.d[idx];
                        out.set(i, j, val);
                        out.set(j, i, val);
                        idx += 1;
                    }
                }
                Ok(Value::Real(out))
            }
            "lowertriangle" | "uppertriangle" => {
                nargs(name, v, 1, 2)?;
                let m = real(name, v, 0)?;
                let diag_override = if v.len() >= 2 { Some(num(name, v, 1)?) } else { None };
                let lower = name == "lowertriangle";
                let mut d = vec![0.0; m.r * m.c];
                for i in 0..m.r {
                    for j in 0..m.c {
                        d[i * m.c + j] = if i == j {
                            diag_override.unwrap_or_else(|| m.at(i, j))
                        } else if (lower && i > j) || (!lower && i < j) {
                            m.at(i, j)
                        } else {
                            0.0
                        };
                    }
                }
                Ok(Value::Real(Mat { r: m.r, c: m.c, d }))
            }
            "e" => {
                nargs(name, v, 2, 2)?;
                let i = dim(name, num(name, v, 0)?)?;
                let n = dim(name, num(name, v, 1)?)?;
                if i == 0 || i > n {
                    return Err(rc_err(3300, "e(): index out of range"));
                }
                let mut d = vec![0.0; n];
                d[i - 1] = 1.0;
                Ok(Value::Real(Mat::row(d)))
            }
            "cholsolve" => {
                nargs(name, v, 2, 2)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                if a.r != a.c || a.r != b.r {
                    return Err(rc_err(3200, "cholsolve(): not conformable"));
                }
                let l = cholesky_decomp(a)?;
                if l.d.iter().any(|&x| is_miss(x)) {
                    return Ok(Value::Real(Mat::filled(b.r, b.c, MISSING)));
                }
                let n = a.r;
                let mut x = vec![0.0; n * b.c];
                for col in 0..b.c {
                    // Forward solve L y = b
                    let mut y = vec![0.0; n];
                    for i in 0..n {
                        let mut s = b.at(i, col);
                        for k in 0..i {
                            s -= l.at(i, k) * y[k];
                        }
                        y[i] = s / l.at(i, i);
                    }
                    // Back solve L^T x = y
                    for i in (0..n).rev() {
                        let mut s = y[i];
                        for k in (i + 1)..n {
                            s -= l.at(k, i) * x[k * b.c + col];
                        }
                        x[i * b.c + col] = s / l.at(i, i);
                    }
                }
                Ok(Value::Real(Mat { r: n, c: b.c, d: x }))
            }
            "lusolve" => {
                nargs(name, v, 2, 2)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                if a.r != a.c || a.r != b.r {
                    return Err(rc_err(3200, "lusolve(): not conformable"));
                }
                let n = a.r;
                let mut aug = vec![0.0; n * (n + b.c)];
                for i in 0..n {
                    for j in 0..n {
                        aug[i * (n + b.c) + j] = a.at(i, j);
                    }
                    for j in 0..b.c {
                        aug[i * (n + b.c) + n + j] = b.at(i, j);
                    }
                }
                let w = n + b.c;
                for k in 0..n {
                    let mut piv = k;
                    let mut max_v = aug[k * w + k].abs();
                    for i in (k + 1)..n {
                        let vv = aug[i * w + k].abs();
                        if vv > max_v {
                            max_v = vv;
                            piv = i;
                        }
                    }
                    if max_v == 0.0 {
                        return Ok(Value::Real(Mat::filled(n, b.c, MISSING)));
                    }
                    if piv != k {
                        for j in k..w {
                            aug.swap(k * w + j, piv * w + j);
                        }
                    }
                    let d = aug[k * w + k];
                    for i in (k + 1)..n {
                        let f = aug[i * w + k] / d;
                        for j in k..w {
                            aug[i * w + j] -= f * aug[k * w + j];
                        }
                    }
                }
                let mut x = vec![0.0; n * b.c];
                for col in 0..b.c {
                    for i in (0..n).rev() {
                        let mut s = aug[i * w + n + col];
                        for j in (i + 1)..n {
                            s -= aug[i * w + j] * x[j * b.c + col];
                        }
                        x[i * b.c + col] = s / aug[i * w + i];
                    }
                }
                Ok(Value::Real(Mat { r: n, c: b.c, d: x }))
            }
            "hqrdmultq1t" | "hqrdmultq" => {
                nargs(name, v, 3, 4)?;
                let h_mat = real(name, v, 0)?;
                let tau = real(name, v, 1)?;
                let y = real(name, v, 2)?;
                let (transpose, thin) = if name == "hqrdmultq1t" {
                    (true, true)
                } else {
                    let tr = v
                        .get(3)
                        .and_then(|val| val.mat().ok())
                        .and_then(|m| m.d.first().copied())
                        .unwrap_or(0.0)
                        != 0.0;
                    (tr, false)
                };
                let out = hqrd_mult_q(h_mat, tau, y, transpose, thin)?;
                Ok(Value::Real(out))
            }
            "hqrdq" | "hqrdq1" => {
                nargs(name, v, 2, 2)?;
                let h_mat = real(name, v, 0)?;
                let tau = real(name, v, 1)?;
                let m = h_mat.r;
                let k = m.min(h_mat.c);
                let cols = if name == "hqrdq1" { k } else { m };
                let mut eye = Mat::filled(m, cols, 0.0);
                for i in 0..cols.min(m) {
                    eye.d[i * cols + i] = 1.0;
                }
                let q = hqrd_mult_q(h_mat, tau, &eye, false, false)?;
                Ok(Value::Real(q))
            }
            "solveupper" | "solvelower" => {
                nargs(name, v, 2, 3)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                let tol = v
                    .get(2)
                    .and_then(|val| val.mat().ok())
                    .and_then(|m| m.d.first().copied());
                let (x, _) = solve_triangular(a, b, name == "solveupper", tol)?;
                Ok(Value::Real(x))
            }
            "qrsolve" | "svsolve" => {
                nargs(name, v, 2, 3)?;
                let a = real(name, v, 0)?;
                let b = real(name, v, 1)?;
                if a.r != b.r {
                    return Err(rc_err(3200, format!("{name}(): not conformable")));
                }
                if a.r == 0 || a.c == 0 || b.c == 0 {
                    return Ok(Value::Real(Mat::filled(a.c, b.c, 0.0)));
                }
                // Fast O(m*n^2) Householder QR least-squares path for tall/square qrsolve()
                if name == "qrsolve" && a.r >= a.c {
                    let m = a.r;
                    let n = a.c;
                    let nb = b.c;
                    let mut r_mat = a.d.clone();
                    let mut qt_b = b.d.clone();
                    let mut max_diag = 0.0_f64;
                    let mut diag_ok = true;
                    for j in 0..n {
                        let mut norm2 = 0.0_f64;
                        for i in j..m {
                            let val = r_mat[i * n + j];
                            norm2 += val * val;
                        }
                        let norm = norm2.sqrt();
                        if !norm.is_finite() || norm == 0.0 {
                            diag_ok = false;
                            break;
                        }
                        max_diag = max_diag.max(norm);
                        let x0 = r_mat[j * n + j];
                        let alpha = if x0 >= 0.0 { -norm } else { norm };
                        let v0 = x0 - alpha;
                        let mut v_norm2 = v0 * v0;
                        for i in (j + 1)..m {
                            let val = r_mat[i * n + j];
                            v_norm2 += val * val;
                        }
                        if v_norm2 > 0.0 {
                            let beta = 2.0 / v_norm2;
                            // Apply reflector to remaining columns of R
                            for col in (j + 1)..n {
                                let mut dot = v0 * r_mat[j * n + col];
                                for i in (j + 1)..m {
                                    dot += r_mat[i * n + j] * r_mat[i * n + col];
                                }
                                let scale = beta * dot;
                                r_mat[j * n + col] -= scale * v0;
                                for i in (j + 1)..m {
                                    r_mat[i * n + col] -= scale * r_mat[i * n + j];
                                }
                            }
                            // Apply reflector to B
                            for col in 0..nb {
                                let mut dot = v0 * qt_b[j * nb + col];
                                for i in (j + 1)..m {
                                    dot += r_mat[i * n + j] * qt_b[i * nb + col];
                                }
                                let scale = beta * dot;
                                qt_b[j * nb + col] -= scale * v0;
                                for i in (j + 1)..m {
                                    qt_b[i * nb + col] -= scale * r_mat[i * n + j];
                                }
                            }
                        }
                        r_mat[j * n + j] = alpha;
                    }
                    let qr_tol = (m.max(n) as f64) * f64::EPSILON * max_diag * 100.0;
                    if diag_ok && (0..n).all(|j| r_mat[j * n + j].abs() > qr_tol) {
                        let mut x = vec![0.0_f64; n * nb];
                        for col in 0..nb {
                            for j in (0..n).rev() {
                                let mut rhs = qt_b[j * nb + col];
                                for k in (j + 1)..n {
                                    rhs -= r_mat[j * n + k] * x[k * nb + col];
                                }
                                x[j * nb + col] = fix(rhs / r_mat[j * n + j]);
                            }
                        }
                        return Ok(Value::Real(Mat { r: n, c: nb, d: x }));
                    }
                }
                let (u, s, vt) = svd_decomp(a)?;
                let k = s.d.len();
                let smax = s.d.iter().copied().fold(0.0_f64, f64::max);
                let tol = if v.len() >= 3 {
                    let t = num(name, v, 2)?;
                    if is_miss(t) || t <= 0.0 {
                        (a.r.max(a.c) as f64) * f64::EPSILON * smax
                    } else {
                        t * smax
                    }
                } else {
                    (a.r.max(a.c) as f64) * f64::EPSILON * smax
                };
                // X = V * diag(1/s_i) * U' * B
                // First compute utb = U' * B (k x b.c)
                let mut utb = vec![0.0; k * b.c];
                for i in 0..k {
                    for col in 0..b.c {
                        let mut acc = 0.0;
                        for r in 0..a.r {
                            acc += u.at(r, i) * b.at(r, col);
                        }
                        utb[i * b.c + col] = if s.d[i] > tol { acc / s.d[i] } else { 0.0 };
                    }
                }
                // Then X = V * utb = Vt' * utb (a.c x b.c)
                let mut x = vec![0.0; a.c * b.c];
                for row in 0..a.c {
                    for col in 0..b.c {
                        let mut acc = 0.0;
                        for i in 0..k {
                            acc += vt.at(i, row) * utb[i * b.c + col];
                        }
                        x[row * b.c + col] = fix(acc);
                    }
                }
                Ok(Value::Real(Mat { r: a.c, c: b.c, d: x }))
            }
            "cholesky" => Ok(Value::Real(cholesky_decomp(real(name, v, 0)?)?)),
            "det" => Ok(Value::scalar(det_lu(real(name, v, 0)?)?)),
            "symeigenvalues" => Ok(Value::Real(symeigen_decomp(real(name, v, 0)?)?.1)),
            "svdsv" => Ok(Value::Real(svd_decomp(real(name, v, 0)?)?.1)),
            "rank" => {
                nargs(name, v, 1, 1)?;
                let a = real(name, v, 0)?;
                if a.r == 0 || a.c == 0 {
                    return Ok(Value::scalar(0.0));
                }
                let (_, s, _) = svd_decomp(a)?;
                let s_max = s.d.iter().copied().fold(0.0_f64, f64::max);
                let tol = (a.r.max(a.c) as f64) * f64::EPSILON * s_max;
                let rk = s.d.iter().filter(|&&sv| sv > tol).count();
                Ok(Value::scalar(rk as f64))
            }
            "cond" => {
                nargs(name, v, 1, 1)?;
                let a = real(name, v, 0)?;
                if a.r == 0 || a.c == 0 {
                    return Ok(Value::scalar(MISSING));
                }
                let (_, s, _) = svd_decomp(a)?;
                if s.d.is_empty() {
                    return Ok(Value::scalar(MISSING));
                }
                let s_max = s.d.iter().copied().fold(0.0_f64, f64::max);
                let s_min = s.d.iter().copied().fold(f64::INFINITY, f64::min);
                if s_min == 0.0 || !s_min.is_finite() {
                    Ok(Value::scalar(MISSING))
                } else {
                    Ok(Value::scalar(s_max / s_min))
                }
            }
            "asarray_create" => Ok(Value::Assoc(std::rc::Rc::new(std::cell::RefCell::new(
                super::value::AssocMap::new(),
            )))),
            "asarray" => {
                nargs(name, v, 2, 3)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray(): associative array expected"));
                };
                let key = super::value::assoc_key(&v[1])?;
                if v.len() == 2 {
                    let b = a.borrow();
                    Ok(b.map.get(&key).cloned().unwrap_or_else(|| b.notfound.clone()))
                } else {
                    let mut b = a.borrow_mut();
                    b.keys.insert(key.clone(), v[1].clone());
                    b.map.insert(key, v[2].clone());
                    Ok(Value::Void)
                }
            }
            "asarray_contains" => {
                nargs(name, v, 2, 2)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_contains(): associative array expected"));
                };
                let key = super::value::assoc_key(&v[1])?;
                Ok(Value::bool(a.borrow().map.contains_key(&key)))
            }
            "asarray_elements" => {
                nargs(name, v, 1, 1)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_elements(): associative array expected"));
                };
                Ok(Value::scalar(a.borrow().map.len() as f64))
            }
            "asarray_remove" => {
                nargs(name, v, 2, 2)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_remove(): associative array expected"));
                };
                let key = super::value::assoc_key(&v[1])?;
                let mut b = a.borrow_mut();
                b.map.remove(&key);
                b.keys.remove(&key);
                Ok(Value::Void)
            }
            "asarray_notfound" => {
                nargs(name, v, 1, 2)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_notfound(): associative array expected"));
                };
                if v.len() == 1 {
                    Ok(a.borrow().notfound.clone())
                } else {
                    a.borrow_mut().notfound = v[1].clone();
                    Ok(Value::Void)
                }
            }
            "asarray_keys" => {
                nargs(name, v, 1, 1)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_keys(): associative array expected"));
                };
                let b = a.borrow();
                if b.keys.is_empty() {
                    return Ok(Value::Real(Mat::empty()));
                }
                let mut pairs: Vec<(&String, &Value)> = b.keys.iter().collect();
                pairs.sort_by_key(|(k, _)| *k);
                match pairs[0].1 {
                    Value::Str(first) => {
                        let c = first.c;
                        let mut d = Vec::new();
                        for (_, kv) in &pairs {
                            if let Value::Str(m) = kv {
                                d.extend_from_slice(&m.d);
                            }
                        }
                        Ok(Value::Str(SMat { r: pairs.len(), c, d }))
                    }
                    Value::Real(first) => {
                        let c = first.c;
                        let mut d = Vec::new();
                        for (_, kv) in &pairs {
                            if let Value::Real(m) = kv {
                                d.extend_from_slice(&m.d);
                            }
                        }
                        Ok(Value::Real(Mat { r: pairs.len(), c, d }))
                    }
                    Value::Complex(first) => {
                        let c = first.c;
                        let mut d = Vec::new();
                        for (_, kv) in &pairs {
                            if let Value::Complex(m) = kv {
                                d.extend_from_slice(&m.d);
                            }
                        }
                        Ok(Value::Complex(super::value::CMat { r: pairs.len(), c, d }))
                    }
                    Value::Ptr(_) | Value::Func(_) => {
                        let d: Vec<Value> = pairs.iter().map(|(_, kv)| (*kv).clone()).collect();
                        Ok(Value::PMat(super::value::PMat { r: pairs.len(), c: 1, d }))
                    }
                    _ => Err(rc_err(3250, "asarray_keys(): unsupported key type")),
                }
            }
            "cat" => {
                nargs(name, v, 1, 1)?;
                let raw = v[0].text()?;
                let path = h.resolve_path(&raw)?;
                let content = std::fs::read_to_string(&path)
                    .map_err(|e| rc_err(601, format!("cat(): {}: {e}", path.display())))?;
                let lines: Vec<String> = content
                    .lines()
                    .map(|l| l.trim_end_matches('\r').to_string())
                    .collect();
                let r = lines.len();
                Ok(Value::Str(SMat { r, c: if r == 0 { 0 } else { 1 }, d: lines }))
            }
            "blockdiag" => {
                nargs(name, v, 2, 2)?;
                let a = v[0].mat()?;
                let b = v[1].mat()?;
                let r = a.r + b.r;
                let c = a.c + b.c;
                let mut d = vec![0.0_f64; r * c];
                for i in 0..a.r {
                    for j in 0..a.c {
                        d[i * c + j] = a.at(i, j);
                    }
                }
                for i in 0..b.r {
                    for j in 0..b.c {
                        d[(a.r + i) * c + (a.c + j)] = b.at(i, j);
                    }
                }
                Ok(Value::Real(Mat { r, c, d }))
            }
            "asarray_first" => {
                nargs(name, v, 1, 1)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_first(): associative array expected"));
                };
                let b = a.borrow();
                let mut keys: Vec<&String> = b.keys.keys().collect();
                keys.sort();
                match keys.first() {
                    Some(k) => Ok(Value::Ptr(Some(std::rc::Rc::new(std::cell::RefCell::new(
                        Value::string((*k).clone()),
                    ))))),
                    None => Ok(Value::Ptr(None)),
                }
            }
            "asarray_next" => {
                nargs(name, v, 2, 2)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_next(): associative array expected"));
                };
                let Value::Ptr(Some(loc)) = &v[1] else {
                    return Ok(Value::Ptr(None));
                };
                let cur = loc.borrow().text()?;
                let b = a.borrow();
                let mut keys: Vec<&String> = b.keys.keys().collect();
                keys.sort();
                let next = keys.iter().find(|&&k| k.as_str() > cur.as_str()).copied();
                match next {
                    Some(k) => Ok(Value::Ptr(Some(std::rc::Rc::new(std::cell::RefCell::new(
                        Value::string(k.clone()),
                    ))))),
                    None => Ok(Value::Ptr(None)),
                }
            }
            "asarray_key" => {
                nargs(name, v, 2, 2)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_key(): associative array expected"));
                };
                let Value::Ptr(Some(loc)) = &v[1] else {
                    return Err(rc_err(3300, "asarray_key(): invalid location"));
                };
                let cur = loc.borrow().text()?;
                a.borrow()
                    .keys
                    .get(&cur)
                    .cloned()
                    .ok_or_else(|| rc_err(3300, "asarray_key(): key not found"))
            }
            "asarray_contents" => {
                nargs(name, v, 2, 2)?;
                let Value::Assoc(a) = &v[0] else {
                    return Err(rc_err(3250, "asarray_contents(): associative array expected"));
                };
                let Value::Ptr(Some(loc)) = &v[1] else {
                    return Err(rc_err(3300, "asarray_contents(): invalid location"));
                };
                let cur = loc.borrow().text()?;
                Ok(a.borrow().map.get(&cur).cloned().unwrap_or_else(|| a.borrow().notfound.clone()))
            }
            _ => Err(rc_err(3499, format!("{name}(): function not found"))),
        }
    }
}

/// Digamma function psi(x) = d/dx ln Gamma(x), accurate to ~1e-15.
fn digamma_fn(mut x: f64) -> f64 {
    if x < 0.0 {
        let pi = std::f64::consts::PI;
        return digamma_fn(1.0 - x) - pi / (pi * x).tan();
    }
    let mut res = 0.0;
    while x < 8.0 {
        res -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    res + x.ln()
        - 0.5 * inv
        - inv2
            * (1.0 / 12.0
                - inv2
                    * (1.0 / 120.0
                        - inv2
                            * (1.0 / 252.0
                                - inv2 * (1.0 / 240.0 - inv2 * (1.0 / 132.0 - inv2 * (691.0 / 32760.0))))))
}

/// Trigamma function psi_1(x) = d^2/dx^2 ln Gamma(x), accurate to ~1e-15.
fn trigamma_fn(mut x: f64) -> f64 {
    if x < 0.0 {
        let pi = std::f64::consts::PI;
        let s = (pi * x).sin();
        return (pi / s) * (pi / s) - trigamma_fn(1.0 - x);
    }
    let mut res = 0.0;
    while x < 8.0 {
        res += 1.0 / (x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    res + inv
        + 0.5 * inv2
        + inv2
            * inv
            * (1.0 / 6.0
                - inv2
                    * (1.0 / 30.0
                        - inv2
                            * (1.0 / 42.0
                                - inv2 * (1.0 / 30.0 - inv2 * (5.0 / 66.0 - inv2 * (691.0 / 2730.0))))))
}

/// Losslessly encodes raw bytes into a Rust `String`: valid UTF-8 runs are kept
/// verbatim, while invalid bytes `0x80..=0xFF` are stored as Private Use Area
/// sentinels `U+E080..=U+E0FF` so Mata's `fread()`/`strlen()`/`ascii()`/`ustrinvalidcnt()`
/// can inspect arbitrary binary or non-UTF-8 files identically to Stata.
pub(crate) fn mata_bytes_to_str(bytes: &[u8]) -> String {
    if let Ok(s) = std::str::from_utf8(bytes) {
        return s.to_string();
    }
    let mut out = String::with_capacity(bytes.len());
    let mut rem = bytes;
    while !rem.is_empty() {
        match std::str::from_utf8(rem) {
            Ok(valid) => {
                out.push_str(valid);
                break;
            }
            Err(e) => {
                let n = e.valid_up_to();
                if n > 0 {
                    out.push_str(std::str::from_utf8(&rem[..n]).unwrap_or(""));
                }
                let bad = rem[n];
                out.push(char::from_u32(0xE000 + bad as u32).unwrap_or('\u{FFFD}'));
                rem = &rem[n + 1..];
            }
        }
    }
    out
}

/// Decodes a Mata string (possibly containing `U+E080..=U+E0FF` raw-byte sentinels)
/// back to its raw byte sequence.
pub(crate) fn mata_str_to_bytes(s: &str) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    let mut buf = [0u8; 4];
    for ch in s.chars() {
        let cp = ch as u32;
        if (0xE080..=0xE0FF).contains(&cp) {
            out.push((cp - 0xE000) as u8);
        } else {
            out.extend_from_slice(ch.encode_utf8(&mut buf).as_bytes());
        }
    }
    out
}

/// Parse a Stata periodic date string for `monthly()`, `quarterly()`, `halfyearly()`, `yearly()`.
fn parse_stata_periodic_str(s: &str, mask: &str, kind: &str, topyear: Option<i32>) -> Option<f64> {
    let raw = s.trim();
    if raw.is_empty() {
        return None;
    }
    let mask_up = mask.trim().to_ascii_uppercase();
    // Extract tokens: contiguous digit runs or alpha runs
    let mut toks: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut cur_kind = 0u8; // 1=digit, 2=alpha
    for ch in raw.chars() {
        let k = if ch.is_ascii_digit() {
            1
        } else if ch.is_ascii_alphabetic() {
            2
        } else {
            0
        };
        if k == 0 {
            if !cur.is_empty() {
                toks.push(std::mem::take(&mut cur));
                cur_kind = 0;
            }
        } else if k == cur_kind {
            cur.push(ch);
        } else {
            if !cur.is_empty() {
                toks.push(std::mem::take(&mut cur));
            }
            cur.push(ch);
            cur_kind = k;
        }
    }
    if !cur.is_empty() {
        toks.push(cur);
    }
    let adjust_year = |y: i64| -> Option<i64> {
        if y >= 100 {
            Some(y)
        } else if let Some(top) = topyear {
            let mut full = (top as i64 / 100) * 100 + y;
            if full > top as i64 {
                full -= 100;
            }
            Some(full)
        } else if mask_up.contains("20Y") {
            Some(2000 + y)
        } else if mask_up.contains("19Y") {
            Some(1900 + y)
        } else {
            None
        }
    };
    let parse_month_name = |t: &str| -> Option<i64> {
        let low = t.to_ascii_lowercase();
        let m = if low.starts_with("jan") { 1 }
        else if low.starts_with("feb") { 2 }
        else if low.starts_with("mar") { 3 }
        else if low.starts_with("apr") { 4 }
        else if low.starts_with("may") { 5 }
        else if low.starts_with("jun") { 6 }
        else if low.starts_with("jul") { 7 }
        else if low.starts_with("aug") { 8 }
        else if low.starts_with("sep") { 9 }
        else if low.starts_with("oct") { 10 }
        else if low.starts_with("nov") { 11 }
        else if low.starts_with("dec") { 12 }
        else { return None; };
        Some(m)
    };
    match kind {
        "yearly" => {
            if toks.len() == 1 {
                let y: i64 = toks[0].parse().ok()?;
                return Some(adjust_year(y)? as f64);
            }
            None
        }
        "monthly" => {
            let clean: Vec<&str> = toks
                .iter()
                .map(String::as_str)
                .filter(|t| !t.eq_ignore_ascii_case("m"))
                .collect();
            if clean.len() != 2 {
                return None;
            }
            let ym_order = mask_up.find('Y').unwrap_or(0) < mask_up.find('M').unwrap_or(1);
            let (ys, ms) = if ym_order { (clean[0], clean[1]) } else { (clean[1], clean[0]) };
            let y = adjust_year(ys.parse::<i64>().ok()?)?;
            let m = ms.parse::<i64>().ok().or_else(|| parse_month_name(ms))?;
            if (1..=12).contains(&m) {
                Some(((y - 1960) * 12 + (m - 1)) as f64)
            } else {
                None
            }
        }
        "quarterly" => {
            let clean: Vec<&str> = toks
                .iter()
                .map(String::as_str)
                .filter(|t| !t.eq_ignore_ascii_case("q"))
                .collect();
            if clean.len() != 2 {
                return None;
            }
            let yq_order = mask_up.find('Y').unwrap_or(0) < mask_up.find('Q').unwrap_or(1);
            let (ys, qs) = if yq_order { (clean[0], clean[1]) } else { (clean[1], clean[0]) };
            let y = adjust_year(ys.parse::<i64>().ok()?)?;
            let q: i64 = qs.parse().ok()?;
            if (1..=4).contains(&q) {
                Some(((y - 1960) * 4 + (q - 1)) as f64)
            } else {
                None
            }
        }
        "halfyearly" => {
            let clean: Vec<&str> = toks
                .iter()
                .map(String::as_str)
                .filter(|t| !t.eq_ignore_ascii_case("h"))
                .collect();
            if clean.len() != 2 {
                return None;
            }
            let yh_order = mask_up.find('Y').unwrap_or(0) < mask_up.find('H').unwrap_or(1);
            let (ys, hs) = if yh_order { (clean[0], clean[1]) } else { (clean[1], clean[0]) };
            let y = adjust_year(ys.parse::<i64>().ok()?)?;
            let h: i64 = hs.parse().ok()?;
            if (1..=2).contains(&h) {
                Some(((y - 1960) * 2 + (h - 1)) as f64)
            } else {
                None
            }
        }
        _ => None,
    }
}

/// Decode raw bytes into UTF-8 according to common Stata/ICU encoding names (`ustrfrom`).
fn decode_bytes_with_encoding(raw: &[u8], enc: &str) -> String {
    match enc {
        "utf-8" | "utf8" => String::from_utf8_lossy(raw).into_owned(),
        "latin1" | "iso-8859-1" | "iso8859-1" | "iso_8859-1" => {
            raw.iter().map(|&b| b as char).collect()
        }
        "windows-1252" | "cp1252" | "win1252" => {
            const CP1252_HI: [char; 32] = [
                '\u{20AC}', '\u{FFFD}', '\u{201A}', '\u{0192}', '\u{201E}', '\u{2026}', '\u{2020}', '\u{2021}',
                '\u{02C6}', '\u{2030}', '\u{0160}', '\u{2039}', '\u{0152}', '\u{FFFD}', '\u{017D}', '\u{FFFD}',
                '\u{FFFD}', '\u{2018}', '\u{2019}', '\u{201C}', '\u{201D}', '\u{2022}', '\u{2013}', '\u{2014}',
                '\u{02DC}', '\u{2122}', '\u{0161}', '\u{203A}', '\u{0153}', '\u{FFFD}', '\u{017E}', '\u{0178}',
            ];
            raw.iter()
                .map(|&b| {
                    if (0x80..=0x9F).contains(&b) {
                        CP1252_HI[(b - 0x80) as usize]
                    } else {
                        b as char
                    }
                })
                .collect()
        }
        "windows-1250" | "cp1250" => {
            const CP1250_HI: [char; 128] = [
                '\u{20AC}','\u{FFFD}','\u{201A}','\u{FFFD}','\u{201E}','\u{2026}','\u{2020}','\u{2021}',
                '\u{FFFD}','\u{2030}','\u{0160}','\u{2039}','\u{015A}','\u{0164}','\u{017D}','\u{0179}',
                '\u{FFFD}','\u{2018}','\u{2019}','\u{201C}','\u{201D}','\u{2022}','\u{2013}','\u{2014}',
                '\u{FFFD}','\u{2122}','\u{0161}','\u{203A}','\u{015B}','\u{0165}','\u{017E}','\u{017A}',
                '\u{00A0}','\u{02C7}','\u{02D8}','\u{0141}','\u{00A4}','\u{0104}','\u{00A6}','\u{00A7}',
                '\u{00A8}','\u{00A9}','\u{015E}','\u{00AB}','\u{00AC}','\u{00AD}','\u{00AE}','\u{017B}',
                '\u{00B0}','\u{00B1}','\u{02DB}','\u{0142}','\u{00B4}','\u{00B5}','\u{00B6}','\u{00B7}',
                '\u{00B8}','\u{0105}','\u{015F}','\u{00BB}','\u{013D}','\u{02DD}','\u{013E}','\u{017C}',
                '\u{0154}','\u{00C1}','\u{00C2}','\u{0102}','\u{00C4}','\u{0139}','\u{0106}','\u{00C7}',
                '\u{010C}','\u{00C9}','\u{0118}','\u{00CB}','\u{011A}','\u{00CD}','\u{00CE}','\u{010E}',
                '\u{0110}','\u{0143}','\u{0147}','\u{00D3}','\u{00D4}','\u{0150}','\u{00D6}','\u{00D7}',
                '\u{0158}','\u{016E}','\u{00DA}','\u{0170}','\u{00DC}','\u{00DD}','\u{0162}','\u{00DF}',
                '\u{0155}','\u{00E1}','\u{00E2}','\u{0103}','\u{00E4}','\u{013A}','\u{0107}','\u{00E7}',
                '\u{010D}','\u{00E9}','\u{0119}','\u{00EB}','\u{011B}','\u{00ED}','\u{00EE}','\u{010F}',
                '\u{0111}','\u{0144}','\u{0148}','\u{00F3}','\u{00F4}','\u{0151}','\u{00F6}','\u{00F7}',
                '\u{0159}','\u{016F}','\u{00FA}','\u{0171}','\u{00FC}','\u{00FD}','\u{0163}','\u{02D9}',
            ];
            raw.iter()
                .map(|&b| if b >= 0x80 { CP1250_HI[(b - 0x80) as usize] } else { b as char })
                .collect()
        }
        _ => String::from_utf8_lossy(raw).into_owned(),
    }
}

/// Encode a UTF-8 string into target encoding bytes for `ustrto(s, enc, mode)`.
fn encode_str_with_encoding(s: &str, enc: &str, mode: i32) -> Vec<u8> {
    match enc {
        "utf-8" | "utf8" => mata_str_to_bytes(s),
        "ascii" => {
            let mut out = Vec::with_capacity(s.len());
            for ch in s.chars() {
                if (ch as u32) <= 0x7F {
                    out.push(ch as u8);
                } else if mode == 1 {
                    out.push(b'?');
                }
            }
            out
        }
        "latin1" | "iso-8859-1" | "iso8859-1" | "iso_8859-1" => {
            let mut out = Vec::with_capacity(s.len());
            for ch in s.chars() {
                let cp = ch as u32;
                if cp <= 0xFF {
                    out.push(cp as u8);
                } else if mode == 1 {
                    out.push(b'?');
                }
            }
            out
        }
        "windows-1252" | "cp1252" | "win1252" => {
            const CP1252_HI: [char; 32] = [
                '\u{20AC}', '\u{FFFD}', '\u{201A}', '\u{0192}', '\u{201E}', '\u{2026}', '\u{2020}', '\u{2021}',
                '\u{02C6}', '\u{2030}', '\u{0160}', '\u{2039}', '\u{0152}', '\u{FFFD}', '\u{017D}', '\u{FFFD}',
                '\u{FFFD}', '\u{2018}', '\u{2019}', '\u{201C}', '\u{201D}', '\u{2022}', '\u{2013}', '\u{2014}',
                '\u{02DC}', '\u{2122}', '\u{0161}', '\u{203A}', '\u{0153}', '\u{FFFD}', '\u{017E}', '\u{0178}',
            ];
            let mut out = Vec::with_capacity(s.len());
            for ch in s.chars() {
                let cp = ch as u32;
                if cp <= 0x7F || (0xA0..=0xFF).contains(&cp) {
                    out.push(cp as u8);
                } else if let Some(idx) = CP1252_HI.iter().position(|&c| c == ch && c != '\u{FFFD}') {
                    out.push(0x80 + idx as u8);
                } else if mode == 1 {
                    out.push(b'?');
                }
            }
            out
        }
        "windows-1250" | "cp1250" => {
            const CP1250_HI: [char; 128] = [
                '\u{20AC}','\u{FFFD}','\u{201A}','\u{FFFD}','\u{201E}','\u{2026}','\u{2020}','\u{2021}',
                '\u{FFFD}','\u{2030}','\u{0160}','\u{2039}','\u{015A}','\u{0164}','\u{017D}','\u{0179}',
                '\u{FFFD}','\u{2018}','\u{2019}','\u{201C}','\u{201D}','\u{2022}','\u{2013}','\u{2014}',
                '\u{FFFD}','\u{2122}','\u{0161}','\u{203A}','\u{015B}','\u{0165}','\u{017E}','\u{017A}',
                '\u{00A0}','\u{02C7}','\u{02D8}','\u{0141}','\u{00A4}','\u{0104}','\u{00A6}','\u{00A7}',
                '\u{00A8}','\u{00A9}','\u{015E}','\u{00AB}','\u{00AC}','\u{00AD}','\u{00AE}','\u{017B}',
                '\u{00B0}','\u{00B1}','\u{02DB}','\u{0142}','\u{00B4}','\u{00B5}','\u{00B6}','\u{00B7}',
                '\u{00B8}','\u{0105}','\u{015F}','\u{00BB}','\u{013D}','\u{02DD}','\u{013E}','\u{017C}',
                '\u{0154}','\u{00C1}','\u{00C2}','\u{0102}','\u{00C4}','\u{0139}','\u{0106}','\u{00C7}',
                '\u{010C}','\u{00C9}','\u{0118}','\u{00CB}','\u{011A}','\u{00CD}','\u{00CE}','\u{010E}',
                '\u{0110}','\u{0143}','\u{0147}','\u{00D3}','\u{00D4}','\u{0150}','\u{00D6}','\u{00D7}',
                '\u{0158}','\u{016E}','\u{00DA}','\u{0170}','\u{00DC}','\u{00DD}','\u{0162}','\u{00DF}',
                '\u{0155}','\u{00E1}','\u{00E2}','\u{0103}','\u{00E4}','\u{013A}','\u{0107}','\u{00E7}',
                '\u{010D}','\u{00E9}','\u{0119}','\u{00EB}','\u{011B}','\u{00ED}','\u{00EE}','\u{010F}',
                '\u{0111}','\u{0144}','\u{0148}','\u{00F3}','\u{00F4}','\u{0151}','\u{00F6}','\u{00F7}',
                '\u{0159}','\u{016F}','\u{00FA}','\u{0171}','\u{00FC}','\u{00FD}','\u{0163}','\u{02D9}',
            ];
            let mut out = Vec::with_capacity(s.len());
            for ch in s.chars() {
                let cp = ch as u32;
                if cp <= 0x7F {
                    out.push(cp as u8);
                } else if let Some(idx) = CP1250_HI.iter().position(|&c| c == ch && c != '\u{FFFD}') {
                    out.push(0x80 + idx as u8);
                } else if mode == 1 {
                    out.push(b'?');
                }
            }
            out
        }
        _ => mata_str_to_bytes(s),
    }
}

/// Exact double-precision bivariate normal CDF `P(X <= h, Y <= k)` with correlation `r`
/// using Genz (2004) 20-point Gauss–Legendre quadrature.
pub(crate) fn bivariate_normal_cdf(h: f64, k: f64, r: f64) -> f64 {
    if r == 0.0 {
        return normal_cdf(h) * normal_cdf(k);
    }
    if r >= 1.0 {
        return normal_cdf(h.min(k));
    }
    if r <= -1.0 {
        return (normal_cdf(h) + normal_cdf(k) - 1.0).max(0.0);
    }
    // 20-point Gauss-Legendre nodes and weights on [0, 1] (10 symmetric pairs from [-1, 1])
    const X: [f64; 10] = [
        0.07652652113349733,
        0.22778585114164508,
        0.37370608871541956,
        0.5108670019508271,
        0.636053680726515,
        0.7463319064601508,
        0.8391169718222188,
        0.912_234_428_251_326,
        0.9639719272779138,
        0.9931285991850949,
    ];
    const W: [f64; 10] = [
        0.15275338713072585,
        0.14917298647260375,
        0.14209610931838205,
        0.13168863844917663,
        0.11819453196151842,
        0.10193011981724044,
        0.08327674157670475,
        0.06267204833410906,
        0.04060142980038694,
        0.017614007139152118,
    ];
    let hk = h * k;
    let hs = 0.5 * (h * h + k * k);
    let asr = r.asin();
    if r.abs() < 0.925 {
        let mut bvn = 0.0;
        let half = 0.5 * asr;
        for i in 0..10 {
            for &sgn in &[-1.0_f64, 1.0_f64] {
                let sn = (half * (1.0 + sgn * X[i])).sin();
                let denom = 1.0 - sn * sn;
                if denom > 0.0 {
                    bvn += W[i] * ((sn * hk - hs) / denom).exp();
                }
            }
        }
        let val = normal_cdf(h) * normal_cdf(k) + bvn * half / (2.0 * std::f64::consts::PI);
        return val.clamp(0.0, 1.0);
    }
    // High |r| >= 0.925: use Genz tail transformation
    let mut bvn = 0.0;
    let (h_adj, k_adj, r_abs) = if r < 0.0 { (h, -k, -r) } else { (h, k, r) };
    let hk_adj = h_adj * k_adj;
    let ass = (1.0 - r_abs) * (1.0 + r_abs);
    let mut a = ass.sqrt();
    let bs = (h_adj - k_adj) * (h_adj - k_adj);
    let c = (4.0 - hk_adj) / 8.0;
    let d = (12.0 - hk_adj) / 16.0;
    let asr_hi = -(bs / ass + hk_adj) / 2.0;
    if asr_hi > -100.0 {
        bvn = a * asr_hi.exp() * (1.0 - c * (bs - ass) * (1.0 - d * bs / 5.0) / 3.0 + c * d * ass * ass / 5.0);
    }
    if -hk_adj < 100.0 {
        let b = bs.sqrt();
        bvn -= (-hk_adj / 2.0).exp() * (2.0 * std::f64::consts::PI).sqrt() * normal_cdf(-b / a) * b
            * (1.0 - c * bs * (1.0 - d * bs / 5.0) / 3.0);
    }
    a *= 0.5;
    for i in 0..10 {
        for &sgn in &[-1.0_f64, 1.0_f64] {
            let xs = (a * (1.0 + sgn * X[i])).powi(2);
            let rs = (1.0 - xs).sqrt();
            let asr_t = -(bs / xs + hk_adj) / 2.0;
            if asr_t > -100.0 {
                bvn += a * W[i] * asr_t.exp()
                    * ((-hk_adj * (1.0 - rs) / (2.0 * (1.0 + rs))).exp() / rs
                        - (1.0 + c * xs * (1.0 + d * xs)));
            }
        }
    }
    let pos_val = (-bvn / (2.0 * std::f64::consts::PI) + normal_cdf(h_adj.min(k_adj))).clamp(0.0, 1.0);
    if r < 0.0 {
        (normal_cdf(h) - pos_val).clamp(0.0, 1.0)
    } else {
        pos_val
    }
}

/// LAPACK-style Householder QR decomposition (optional column pivoting).
/// Returns `(H, tau, R, p)` where `A[, p] = Q * R`, `H` stores the unit-diagonal
/// Householder reflectors below the diagonal and `R` on/above the diagonal,
/// `tau` is `1 x min(m, n)`, `R` is `min(m, n) x n`, and `p` is `1 x n` (1-based).
pub fn hqrd_decomp(a: &Mat, pivoted: bool) -> Result<(Mat, Mat, Mat, Mat), String> {
    let m = a.r;
    let n = a.c;
    let k = m.min(n);
    let mut h = a.d.clone();
    let mut tau = vec![0.0_f64; k];
    let mut perm: Vec<usize> = (1..=n).collect();

    for j in 0..k {
        if pivoted {
            let mut piv = j;
            let mut best_norm2 = -1.0_f64;
            for col in j..n {
                let mut s = 0.0_f64;
                for i in j..m {
                    let v = h[i * n + col];
                    s += v * v;
                }
                if s > best_norm2 {
                    best_norm2 = s;
                    piv = col;
                }
            }
            if piv != j {
                for i in 0..m {
                    h.swap(i * n + j, i * n + piv);
                }
                perm.swap(j, piv);
            }
        }

        let mut norm2 = 0.0_f64;
        for i in j..m {
            let v = h[i * n + j];
            norm2 += v * v;
        }
        let norm = norm2.sqrt();
        if !norm.is_finite() || norm == 0.0 {
            tau[j] = 0.0;
            continue;
        }
        let x0 = h[j * n + j];
        let alpha = if x0 >= 0.0 { -norm } else { norm };
        let v0 = x0 - alpha;
        if v0 == 0.0 {
            tau[j] = 0.0;
            continue;
        }
        for i in (j + 1)..m {
            h[i * n + j] /= v0;
        }
        let tau_j = -v0 / alpha;
        tau[j] = tau_j;
        h[j * n + j] = alpha;

        for col in (j + 1)..n {
            let mut dot = h[j * n + col];
            for i in (j + 1)..m {
                dot += h[i * n + j] * h[i * n + col];
            }
            let scale = tau_j * dot;
            h[j * n + col] -= scale;
            for i in (j + 1)..m {
                h[i * n + col] -= scale * h[i * n + j];
            }
        }
    }

    let mut r_d = vec![0.0_f64; k * n];
    for i in 0..k {
        for j in i..n {
            r_d[i * n + j] = h[i * n + j];
        }
    }
    let p_d: Vec<f64> = perm.into_iter().map(|idx| idx as f64).collect();
    Ok((
        Mat { r: m, c: n, d: h },
        Mat { r: 1, c: k, d: tau },
        Mat { r: k, c: n, d: r_d },
        Mat { r: 1, c: n, d: p_d },
    ))
}

/// Apply compact Householder `Q` (or `Q'`) from `hqrd_decomp` to `y`.
/// When `thin` is true and `transpose` is true, returns top `min(m, n)` rows (`Q1' * y`).
pub fn hqrd_mult_q(
    h_mat: &Mat,
    tau: &Mat,
    y: &Mat,
    transpose: bool,
    thin: bool,
) -> Result<Mat, String> {
    let m = h_mat.r;
    let n = h_mat.c;
    let k = m.min(n).min(tau.d.len());
    if y.r != m {
        return Err(rc_err(
            3200,
            format!("hqrdmultq(): {}x{} and {}x{} not conformable", m, n, y.r, y.c),
        ));
    }
    let nb = y.c;
    let mut out = y.d.clone();
    let apply_step = |j: usize, out: &mut [f64]| {
        let tau_j = tau.d[j];
        if tau_j == 0.0 || is_miss(tau_j) {
            return;
        }
        for col in 0..nb {
            let mut dot = out[j * nb + col];
            for i in (j + 1)..m {
                dot += h_mat.d[i * n + j] * out[i * nb + col];
            }
            let scale = tau_j * dot;
            out[j * nb + col] -= scale;
            for i in (j + 1)..m {
                out[i * nb + col] -= scale * h_mat.d[i * n + j];
            }
        }
    };
    if transpose {
        for j in 0..k {
            apply_step(j, &mut out);
        }
    } else {
        for j in (0..k).rev() {
            apply_step(j, &mut out);
        }
    }
    if thin {
        out.truncate(k * nb);
        Ok(Mat { r: k, c: nb, d: out })
    } else {
        Ok(Mat { r: m, c: nb, d: out })
    }
}

/// Solve triangular linear system `A * X = B` (`upper == true` for upper triangular,
/// `false` for lower triangular). Returns `(X, singular_count)`.
pub fn solve_triangular(
    a: &Mat,
    b: &Mat,
    upper: bool,
    tol: Option<f64>,
) -> Result<(Mat, usize), String> {
    let r = a.r;
    let c = a.c;
    let k = r.min(c);
    if b.r != r {
        return Err(rc_err(
            3200,
            format!("solve_triangular(): {}x{} and {}x{} not conformable", r, c, b.r, b.c),
        ));
    }
    let nb = b.c;
    let max_diag = (0..k)
        .map(|i| a.d[i * c + i].abs())
        .fold(0.0_f64, f64::max);
    let eta = match tol {
        Some(t) if !is_miss(t) && t > 0.0 => t * max_diag.max(1.0),
        _ => 1e-13 * max_diag.max(1.0),
    };
    let mut x = vec![0.0_f64; c * nb];
    let mut singular = 0usize;
    if upper {
        for i in (0..k).rev() {
            let diag = a.d[i * c + i];
            if is_miss(diag) || diag.abs() <= eta {
                singular += 1;
                continue;
            }
            for col in 0..nb {
                let mut rhs = b.d[i * nb + col];
                for j in (i + 1)..k {
                    rhs -= a.d[i * c + j] * x[j * nb + col];
                }
                x[i * nb + col] = fix(rhs / diag);
            }
        }
    } else {
        for i in 0..k {
            let diag = a.d[i * c + i];
            if is_miss(diag) || diag.abs() <= eta {
                singular += 1;
                continue;
            }
            for col in 0..nb {
                let mut rhs = b.d[i * nb + col];
                for j in 0..i {
                    rhs -= a.d[i * c + j] * x[j * nb + col];
                }
                x[i * nb + col] = fix(rhs / diag);
            }
        }
    }
    Ok((Mat { r: c, c: nb, d: x }, singular))
}
