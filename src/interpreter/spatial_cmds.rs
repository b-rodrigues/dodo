//! Spatial autoregressive model commands (`sp*`).
//! Clean-room implementation based on the Stata 19 Spatial Reference Manual.

use super::*;
use crate::output::println;
use dta::stata::dta::characteristic::CharacteristicTarget;
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone)]
pub(super) struct SpatialMatrix {
    pub name: String,
    pub ids: Vec<f64>,
    pub mat: Vec<Vec<f64>>,
    pub kind: String, // contiguity / idistance / custom
    pub norm: String, // spectral / minmax / row / none
    pub note: String,
}

#[derive(Debug, Clone, Default)]
#[allow(dead_code)]
pub(super) struct SpatialModel {
    pub kind: String, // spregress / spivregress / spxtregress
    pub estimator: String, // gs2sls / ml / re / fe
    pub depvar: String,
    pub indep: Vec<String>,
    pub coef_names: Vec<String>,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    pub params: Vec<(String, f64, f64)>, // spatial terms: W:var, e.var, var lambda/rho
    pub lambda: f64,
    pub rho: f64,
    pub sigma2: f64,
    pub n: usize,
    pub sample_ids: Vec<f64>,
    pub w_ids: Vec<f64>,
    pub w: Vec<Vec<f64>>,
    pub dvarlag: Option<String>, // matrix name
    pub errorlag: Option<String>,
    pub ivarlags: Vec<(String, String)>,
    pub impact_vars: Vec<String>,
    pub r2_p: Option<f64>,
    pub chi2: Option<f64>,
    pub df_m: usize,
    // Additional state used by postestimation and panel models.
    pub dvarlags: Vec<String>,
    pub errorlags: Vec<String>,
    pub main_names: Vec<String>,
    pub main_coefs: Vec<f64>,
    pub ivlag_cols: Vec<(String, String, usize)>, // (matrix, variable, coef index)
    pub sample_rows: Vec<usize>,
    pub sample_groups: Vec<usize>,
    pub xb_values: Vec<f64>,
    pub wy_values: Vec<f64>,
    pub panel: bool,
    pub ml: bool,
    pub panel_model: String,
    // Display/replay metadata.
    pub title: String,
    pub estimator_line: String,
    pub display_rows: Vec<(Option<String>, String, usize)>,
    pub chi2_val: f64,
    pub p_val: f64,
    pub chi2_c: f64,
    pub p_c: f64,
    pub df_c: usize,
    pub loglik: Option<f64>,
    pub level: f64,
    pub idvar: String,
}

#[derive(Debug, Default)]
#[allow(dead_code)]
pub(super) struct SpatialState {
    pub mats: HashMap<String, SpatialMatrix>,
    pub order: Vec<String>,
    pub last_model: Option<SpatialModel>,
    pub stored_models: HashMap<String, SpatialModel>,
}

// ---------------------------------------------------------------------------
// Basic dense linear algebra helpers
// ---------------------------------------------------------------------------

pub(super) fn sp_zero(n: usize) -> Vec<Vec<f64>> {
    vec![vec![0.0; n]; n]
}

pub(super) fn sp_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let k = if n > 0 { a[0].len() } else { 0 };
    let m = if !b.is_empty() { b[0].len() } else { 0 };
    let mut out = vec![vec![0.0; m]; n];
    for i in 0..n {
        for t in 0..k {
            let ait = a[i][t];
            if ait == 0.0 { continue; }
            for j in 0..m {
                out[i][j] += ait * b[t][j];
            }
        }
    }
    out
}

pub(super) fn sp_mat_vec(a: &[Vec<f64>], x: &[f64]) -> Vec<f64> {
    a.iter().map(|row| row.iter().zip(x).map(|(v, z)| v * z).sum()).collect()
}

pub(super) fn sp_dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(super) fn sp_inv(a: &[Vec<f64>]) -> Result<Vec<Vec<f64>>, String> {
    crate::regression::invert_matrix(a)
}

/// Eigenvalues of a real symmetric matrix via Householder tridiagonalization
/// and implicit QL iteration. Uses a flat row-major buffer for cache efficiency.
fn sp_sym_eigenvalues(a: &[Vec<f64>]) -> Vec<f64> {
    let n = a.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![a[0][0]];
    }
    let mut z = vec![0.0_f64; n * n];
    for (i, row) in a.iter().enumerate() {
        z[i * n..(i + 1) * n].copy_from_slice(&row[..n]);
    }
    let mut d = vec![0.0_f64; n];
    let mut e = vec![0.0_f64; n];
    // Householder reduction to tridiagonal form (working from i = n-1 down to 1).
    for i in (1..n).rev() {
        let l = i - 1;
        let mut h = 0.0_f64;
        let mut scale = 0.0_f64;
        if l > 0 {
            let row = i * n;
            for k in 0..=l {
                scale += z[row + k].abs();
            }
            if scale == 0.0 {
                e[i] = z[row + l];
            } else {
                for k in 0..=l {
                    let v = z[row + k] / scale;
                    z[row + k] = v;
                    h += v * v;
                }
                let f = z[row + l];
                let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() };
                e[i] = scale * g;
                h -= f * g;
                z[row + l] = f - g;
                // Compute p = A * u / h in e[0..=l] (using lower triangle of z).
                for j in 0..=l {
                    let mut sum = 0.0_f64;
                    let jrow = j * n;
                    for k in 0..=j {
                        sum += z[jrow + k] * z[row + k];
                    }
                    for k in (j + 1)..=l {
                        sum += z[k * n + j] * z[row + k];
                    }
                    e[j] = sum / h;
                }
                let mut f2 = 0.0_f64;
                for j in 0..=l {
                    f2 += e[j] * z[row + j];
                }
                let hh = f2 / (h + h);
                for j in 0..=l {
                    e[j] -= hh * z[row + j];
                }
                // Rank-2 update of lower triangle.
                for j in 0..=l {
                    let fj = z[row + j];
                    let ej = e[j];
                    let jrow = j * n;
                    for k in 0..=j {
                        z[jrow + k] -= fj * e[k] + ej * z[row + k];
                    }
                }
                for k in 0..=l {
                    z[row + k] *= scale;
                }
            }
        } else {
            e[i] = z[i * n + l];
        }
        d[i] = h;
    }
    e[0] = 0.0;
    for i in 0..n {
        d[i] = z[i * n + i];
    }
    // Shift off-diagonal e so e[i] holds subdiagonal (i, i+1).
    for i in 0..(n - 1) {
        e[i] = e[i + 1];
    }
    e[n - 1] = 0.0;

    // Implicit QL iteration (tql1).
    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= 1e-15 * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            if iter > 60 {
                break;
            }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + if g >= 0.0 { r } else { -r });
            let mut s = 1.0_f64;
            let mut c = 1.0_f64;
            let mut p = 0.0_f64;
            let mut i = m;
            let mut broke = false;
            while i > l {
                i -= 1;
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    broke = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
            }
            if !broke {
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        }
    }
    d
}

/// Eigenvalues `(re, im)` of a general real square matrix via Householder
/// reduction to upper Hessenberg form and implicit double-shift QR iteration.
fn sp_general_eigenvalues(a_in: &[Vec<f64>]) -> Vec<(f64, f64)> {
    let n = a_in.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return vec![(a_in[0][0], 0.0)];
    }
    let mut h = vec![0.0_f64; n * n];
    for (i, row) in a_in.iter().enumerate() {
        h[i * n..(i + 1) * n].copy_from_slice(&row[..n]);
    }
    // 1. Reduce to upper Hessenberg form via Householder reflections.
    for k in 0..n.saturating_sub(2) {
        let mut norm_sq = 0.0_f64;
        for i in (k + 1)..n {
            norm_sq += h[i * n + k] * h[i * n + k];
        }
        if norm_sq < 1e-30 {
            continue;
        }
        let norm = norm_sq.sqrt();
        let alpha = if h[(k + 1) * n + k] >= 0.0 { -norm } else { norm };
        let r = (0.5 * (alpha * alpha - alpha * h[(k + 1) * n + k])).max(0.0).sqrt();
        if r < 1e-30 {
            continue;
        }
        let mut v = vec![0.0_f64; n];
        v[k + 1] = (h[(k + 1) * n + k] - alpha) / (2.0 * r);
        for i in (k + 2)..n {
            v[i] = h[i * n + k] / (2.0 * r);
        }
        // Left multiply: H = (I - 2vv') H
        for j in k..n {
            let mut dot = 0.0_f64;
            for i in (k + 1)..n {
                dot += v[i] * h[i * n + j];
            }
            for i in (k + 1)..n {
                h[i * n + j] -= 2.0 * v[i] * dot;
            }
        }
        // Right multiply: H = H (I - 2vv')
        for i in 0..n {
            let mut dot = 0.0_f64;
            let row = i * n;
            for j in (k + 1)..n {
                dot += h[row + j] * v[j];
            }
            for j in (k + 1)..n {
                h[row + j] -= 2.0 * dot * v[j];
            }
        }
    }

    // 2. Implicit QR iteration with Wilkinson / Francis shifts.
    let mut eigs = Vec::with_capacity(n);
    let mut m = n;
    let mut iter = 0usize;
    while m > 0 {
        if m == 1 {
            eigs.push((h[0], 0.0));
            break;
        }
        if iter > 200 * n {
            for i in 0..m {
                eigs.push((h[i * n + i], 0.0));
            }
            break;
        }
        let l = m - 1;
        if h[l * n + (l - 1)].abs() <= 1e-13 * (h[(l - 1) * n + (l - 1)].abs() + h[l * n + l].abs() + 1e-15) {
            eigs.push((h[l * n + l], 0.0));
            m -= 1;
            iter = 0;
            continue;
        }
        if m == 2 || h[(l - 1) * n + (l - 2)].abs() <= 1e-13 * (h[(l - 2) * n + (l - 2)].abs() + h[(l - 1) * n + (l - 1)].abs() + 1e-15) {
            let a = h[(l - 1) * n + (l - 1)];
            let b = h[(l - 1) * n + l];
            let c = h[l * n + (l - 1)];
            let d = h[l * n + l];
            let tr = a + d;
            let det = a * d - b * c;
            let disc = tr * tr - 4.0 * det;
            if disc >= 0.0 {
                let sd = disc.sqrt();
                eigs.push((0.5 * (tr + sd), 0.0));
                eigs.push((0.5 * (tr - sd), 0.0));
            } else {
                let im = 0.5 * (-disc).sqrt();
                eigs.push((0.5 * tr, im));
                eigs.push((0.5 * tr, -im));
            }
            m -= 2;
            iter = 0;
            continue;
        }
        // Deflate any tiny subdiagonal inside [0..m-1].
        let mut p = l - 1;
        while p > 0 {
            if h[p * n + (p - 1)].abs() <= 1e-13 * (h[(p - 1) * n + (p - 1)].abs() + h[p * n + p].abs() + 1e-15) {
                break;
            }
            p -= 1;
        }
        let a = h[(l - 1) * n + (l - 1)];
        let b = h[(l - 1) * n + l];
        let c = h[l * n + (l - 1)];
        let d = h[l * n + l];
        let (s, t) = if iter % 15 == 10 {
            let w = h[l * n + (l - 1)].abs() + h[(l - 1) * n + (l - 2)].abs();
            (1.5 * w, w * w)
        } else {
            (a + d, a * d - b * c)
        };
        // Francis double-shift bulge chase on [p..m].
        let mut x = h[p * n + p] * h[p * n + p] + h[p * n + (p + 1)] * h[(p + 1) * n + p] - s * h[p * n + p] + t;
        let mut y = h[(p + 1) * n + p] * (h[p * n + p] + h[(p + 1) * n + (p + 1)] - s);
        let mut z = if p + 2 < m { h[(p + 1) * n + p] * h[(p + 2) * n + (p + 1)] } else { 0.0 };
        for k in p..=(m - 2) {
            let last = k == m - 2;
            let mut v = if last { vec![x, y] } else { vec![x, y, z] };
            let vnorm = v.iter().map(|q| q * q).sum::<f64>().sqrt();
            if vnorm > 1e-30 {
                let sign = if v[0] >= 0.0 { 1.0 } else { -1.0 };
                v[0] += sign * vnorm;
                let u_sq: f64 = v.iter().map(|q| q * q).sum();
                if u_sq > 1e-30 {
                    let beta = 2.0 / u_sq;
                    let r_len = v.len();
                    let j_start = k.saturating_sub(1);
                    // Left multiply
                    for j in j_start..m {
                        let mut dot = 0.0_f64;
                        for ii in 0..r_len {
                            dot += v[ii] * h[(k + ii) * n + j];
                        }
                        for ii in 0..r_len {
                            h[(k + ii) * n + j] -= beta * v[ii] * dot;
                        }
                    }
                    // Right multiply
                    let i_end = (k + r_len + 1).min(m);
                    for i in 0..i_end {
                        let mut dot = 0.0_f64;
                        let row = i * n;
                        for jj in 0..r_len {
                            dot += h[row + (k + jj)] * v[jj];
                        }
                        for jj in 0..r_len {
                            h[row + (k + jj)] -= beta * dot * v[jj];
                        }
                    }
                }
            }
            if !last {
                x = h[(k + 1) * n + k];
                y = h[(k + 2) * n + k];
                z = if k + 3 < m { h[(k + 3) * n + k] } else { 0.0 };
            }
        }
        iter += 1;
    }
    eigs
}

/// If a sparse matrix is symmetric or diagonally symmetrizable (e.g., row-normalized
/// symmetric contiguity), return the similar symmetric dense matrix.
#[allow(clippy::needless_range_loop)]
fn sp_try_diagonally_symmetrize(rows: &[Vec<(usize, f64)>]) -> Option<Vec<Vec<f64>>> {
    let n = rows.len();
    if n == 0 {
        return Some(Vec::new());
    }
    let mut dense = vec![vec![0.0_f64; n]; n];
    for (i, row) in rows.iter().enumerate() {
        for &(j, v) in row {
            if j < n {
                dense[i][j] += v;
            }
        }
    }
    // Check direct symmetry first.
    let mut sym = true;
    'chk_sym: for i in 0..n {
        for j in (i + 1)..n {
            if (dense[i][j] - dense[j][i]).abs() > 1e-11 * (1.0 + dense[i][j].abs().max(dense[j][i].abs())) {
                sym = false;
                break 'chk_sym;
            }
        }
    }
    if sym {
        for i in 0..n {
            for j in (i + 1)..n {
                let avg = 0.5 * (dense[i][j] + dense[j][i]);
                dense[i][j] = avg;
                dense[j][i] = avg;
            }
        }
        return Some(dense);
    }
    // Check diagonal similarity via component-wise BFS (handles row-normalized
    // symmetric contiguity and general D^{-1} A matrices).
    for (i, row) in rows.iter().enumerate() {
        for &(j, w_ij) in row {
            if j >= n || i == j || w_ij.abs() <= 1e-14 {
                continue;
            }
            if dense[j][i] * w_ij <= 0.0 {
                return None;
            }
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let a = dense[i][j];
            let b = dense[j][i];
            if (a.abs() > 1e-14) != (b.abs() > 1e-14) {
                return None;
            }
            if a.abs() > 1e-14 && a * b <= 0.0 {
                return None;
            }
        }
    }
    let mut d = vec![0.0_f64; n];
    let mut queue = std::collections::VecDeque::new();
    for start in 0..n {
        if d[start] != 0.0 {
            continue;
        }
        d[start] = 1.0;
        queue.push_back(start);
        while let Some(u) = queue.pop_front() {
            for &(v, w_uv) in &rows[u] {
                if v >= n || v == u || w_uv.abs() <= 1e-14 {
                    continue;
                }
                let w_vu = dense[v][u];
                let d_v = d[u] * (w_uv / w_vu);
                if !d_v.is_finite() || d_v <= 1e-100 || d_v >= 1e100 {
                    return None;
                }
                if d[v] == 0.0 {
                    d[v] = d_v;
                    queue.push_back(v);
                } else {
                    let lhs = d[u] * w_uv;
                    let rhs = d[v] * w_vu;
                    if (lhs - rhs).abs() > 1e-9 * (1.0 + lhs.abs().max(rhs.abs())) {
                        return None;
                    }
                }
            }
        }
    }
    let mut s = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        s[i][i] = dense[i][i];
        for &(j, w_ij) in &rows[i] {
            if j < n && j != i && d[i] > 0.0 && d[j] > 0.0 {
                s[i][j] = (d[i] / d[j]).sqrt() * w_ij;
            }
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let avg = 0.5 * (s[i][j] + s[j][i]);
            s[i][j] = avg;
            s[j][i] = avg;
        }
    }
    Some(s)
}

/// Exact `ln|det(I_n - alpha * W)|` via dense flat-array LU with partial pivoting.
fn sp_lu_logdet_i_minus_a_w(rows: &[Vec<(usize, f64)>], alpha: f64) -> Option<f64> {
    let n = rows.len();
    if n == 0 {
        return Some(0.0);
    }
    if alpha == 0.0 {
        return Some(0.0);
    }
    let mut a = vec![0.0_f64; n * n];
    for (i, row) in rows.iter().enumerate() {
        a[i * n + i] = 1.0;
        for &(j, w) in row {
            if j < n {
                a[i * n + j] -= alpha * w;
            }
        }
    }
    let mut logdet = 0.0_f64;
    for k in 0..n {
        let mut piv = k;
        let mut maxv = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > maxv {
                maxv = v;
                piv = i;
            }
        }
        if !maxv.is_finite() || maxv <= 1e-14 {
            return None;
        }
        if piv != k {
            for j in k..n {
                a.swap(k * n + j, piv * n + j);
            }
        }
        let diag = a[k * n + k];
        logdet += diag.abs().ln();
        let inv_diag = 1.0 / diag;
        for i in (k + 1)..n {
            let f = a[i * n + k] * inv_diag;
            if f == 0.0 {
                continue;
            }
            for j in (k + 1)..n {
                a[i * n + j] -= f * a[k * n + j];
            }
        }
    }
    if logdet.is_finite() { Some(logdet) } else { None }
}

/// Exact dense LU solve of `(I_n - sum_k lam_k * W_k) y = rhs`.
fn sp_lu_solve_i_minus_comb(ops: &[SpWOp], lambdas: &[f64], rhs: &[f64]) -> Option<Vec<f64>> {
    let n = rhs.len();
    if n == 0 {
        return Some(Vec::new());
    }
    if n > 2000 {
        return None;
    }
    let mut a = vec![0.0_f64; n * n];
    for i in 0..n {
        a[i * n + i] = 1.0;
    }
    for (k, op) in ops.iter().enumerate() {
        let lam = lambdas.get(k).copied().unwrap_or(0.0);
        if lam == 0.0 {
            continue;
        }
        for (i, row) in op.sub_rows.iter().enumerate().take(n) {
            for &(j, w) in row {
                if j < n {
                    a[i * n + j] -= lam * w;
                }
            }
        }
    }
    let mut b = rhs.to_vec();
    for k in 0..n {
        let mut piv = k;
        let mut maxv = a[k * n + k].abs();
        for i in (k + 1)..n {
            let v = a[i * n + k].abs();
            if v > maxv {
                maxv = v;
                piv = i;
            }
        }
        if !maxv.is_finite() || maxv <= 1e-14 {
            return None;
        }
        if piv != k {
            for j in k..n {
                a.swap(k * n + j, piv * n + j);
            }
            b.swap(k, piv);
        }
        let inv_diag = 1.0 / a[k * n + k];
        for i in (k + 1)..n {
            let f = a[i * n + k] * inv_diag;
            if f == 0.0 {
                continue;
            }
            for j in (k + 1)..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i * n + j] * x[j];
        }
        x[i] = s / a[i * n + i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
}

#[allow(clippy::needless_range_loop)]
pub(super) fn sp_spectral_radius(a: &[Vec<f64>]) -> f64 {
    let n = a.len();
    if n == 0 {
        return 0.0;
    }
    if n == 1 {
        return a[0][0].abs();
    }
    if n <= 200 {
        let mut sym = true;
        'sym: for i in 0..n {
            for j in (i + 1)..n {
                if (a[i][j] - a[j][i]).abs() > 1e-12 * (1.0 + a[i][j].abs().max(a[j][i].abs())) {
                    sym = false;
                    break 'sym;
                }
            }
        }
        if sym {
            return sp_sym_eigenvalues(a)
                .into_iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max);
        }
        return sp_general_eigenvalues(a)
            .into_iter()
            .map(|(re, im)| re.hypot(im))
            .fold(0.0_f64, f64::max);
    }
    // For large nonnegative matrices, shifted power iteration on B = A + alpha*I
    // avoids bipartite +/-lambda oscillation and 1-orthogonality.
    let nonneg = a.iter().all(|row| row.iter().all(|&v| v >= -1e-15));
    if nonneg {
        let alpha = a
            .iter()
            .map(|row| row.iter().map(|v| v.abs()).sum::<f64>())
            .fold(0.0_f64, f64::max);
        if alpha <= 0.0 {
            return 0.0;
        }
        let mut v: Vec<f64> = (0..n)
            .map(|i| 1.0 + 0.01 * (((i.wrapping_mul(2654435761)) % 97) as f64) / 97.0)
            .collect();
        let vn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut v {
            *x /= vn;
        }
        let mut lam = 0.0_f64;
        for iter_i in 0..2000 {
            let mut y = sp_mat_vec(a, &v);
            for i in 0..n {
                y[i] += alpha * v[i];
            }
            let norm = y.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm == 0.0 || !norm.is_finite() {
                return 0.0;
            }
            let new_lam = sp_dot(&v, &y) / sp_dot(&v, &v);
            if (new_lam - lam).abs() <= 1e-13 * (1.0 + new_lam.abs()) && iter_i > 10 {
                lam = new_lam;
                break;
            }
            lam = new_lam;
            for i in 0..n {
                v[i] = y[i] / norm;
            }
        }
        return (lam - alpha).max(0.0);
    }
    // Large signed/asymmetric matrix: m-step Arnoldi iteration.
    let m = n.min(60);
    let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut next_u = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        ((state as f64) / (u64::MAX as f64)) - 0.5
    };
    let mut v0: Vec<f64> = (0..n).map(|_| next_u()).collect();
    let v0n = v0.iter().map(|x| x * x).sum::<f64>().sqrt();
    if v0n == 0.0 {
        return 0.0;
    }
    for x in &mut v0 {
        *x /= v0n;
    }
    let mut basis: Vec<Vec<f64>> = vec![v0];
    let mut hm = vec![vec![0.0_f64; m]; m];
    let mut actual = m;
    for j in 0..m {
        let mut w = sp_mat_vec(a, &basis[j]);
        for i in 0..=j {
            let h = sp_dot(&basis[i], &w);
            hm[i][j] = h;
            for k in 0..n {
                w[k] -= h * basis[i][k];
            }
        }
        let h_next = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        if j + 1 < m {
            if h_next <= 1e-13 {
                actual = j + 1;
                break;
            }
            hm[j + 1][j] = h_next;
            for x in &mut w {
                *x /= h_next;
            }
            basis.push(w);
        }
    }
    let h_sub: Vec<Vec<f64>> = hm.into_iter().take(actual).map(|r| r.into_iter().take(actual).collect()).collect();
    sp_general_eigenvalues(&h_sub)
        .into_iter()
        .map(|(re, im)| re.hypot(im))
        .fold(0.0_f64, f64::max)
}

pub(super) fn sp_normalize_matrix(mat: &mut [Vec<f64>], mode: &str) {
    let n = mat.len();
    match mode {
        "none" => {}
        "row" => {
            for row in mat.iter_mut() {
                let sum: f64 = row.iter().sum();
                if sum.abs() > 0.0 {
                    for x in row.iter_mut() { *x /= sum; }
                }
            }
        }
        "minmax" => {
            let max_row = mat.iter().map(|r| r.iter().map(|v| v.abs()).sum::<f64>()).fold(0.0_f64, f64::max);
            let mut max_col = 0.0_f64;
            for j in 0..n {
                let s: f64 = mat.iter().take(n).map(|row| row[j].abs()).sum();
                if s > max_col { max_col = s; }
            }
            let c = max_row.min(max_col);
            if c > 0.0 {
                for row in mat.iter_mut() {
                    for x in row.iter_mut() { *x /= c; }
                }
            }
        }
        _ => {
            let lam = sp_spectral_radius(mat);
            if lam > 0.0 && lam.is_finite() {
                for row in mat.iter_mut() {
                    for x in row.iter_mut() { *x /= lam; }
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Dataset / Sp metadata helpers
// ---------------------------------------------------------------------------

fn sp_char(ds: &Dataset, name: &str) -> Option<String> {
    ds.characteristics
        .iter()
        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name)
        .map(|c| c.value().trim().to_string())
        .filter(|s| !s.is_empty())
}

fn sp_set_char(ds: &mut Dataset, name: &str, value: &str) -> Result<(), String> {
    ds.set_characteristic(CharacteristicTarget::Dataset, name, value)
}

pub(super) fn sp_is_set(ds: &Dataset) -> bool {
    sp_char(ds, "sp__ver").is_some()
}

fn sp_id_var(ds: &Dataset) -> String {
    sp_char(ds, "sp__ID").unwrap_or_else(|| "_ID".to_string())
}

fn sp_id_source(ds: &Dataset) -> String {
    sp_char(ds, "sp__ID_var").unwrap_or_default()
}

fn sp_cx_var(ds: &Dataset) -> Option<String> {
    sp_char(ds, "sp__CX")
}

fn sp_cy_var(ds: &Dataset) -> Option<String> {
    sp_char(ds, "sp__CY")
}

fn sp_coordsys(ds: &Dataset) -> (String, String) {
    let cs = sp_char(ds, "sp__coord_sys").unwrap_or_else(|| "planar".to_string());
    let du = sp_char(ds, "sp__coord_sys_dunit").unwrap_or_else(|| {
        if cs == "latlong" { "miles".to_string() } else { String::new() }
    });
    (cs, du)
}

fn sp_shpfile(ds: &Dataset) -> Option<String> {
    sp_char(ds, "sp__shp_dta")
}

fn sp_ids_for_dataset(ds: &Dataset, mask: Option<&[bool]>) -> Result<Vec<f64>, String> {
    let idcol = ds.column_index(&sp_id_var(ds))?;
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if let Some(m) = mask {
            if !m[r] { continue; }
        }
        if let Some(v) = row[idcol].as_number() {
            if !v.is_finite() { continue; }
            let bits = v.to_bits();
            if seen.insert(bits) {
                out.push(v);
            }
        }
    }
    Ok(out)
}

fn sp_int_id(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{}", v)
    }
}

fn sp_fmt_num(v: f64) -> String {
    if !v.is_finite() { return ".".to_string(); }
    let s = format!("{:.10}", v);
    let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
    if s.is_empty() || s == "-0" { "0".to_string() } else { s }
}

fn sp_qualifiers(rest: &str) -> Result<(String, Qualifiers), String> {
    let (main, quals) = parser::split_qualifiers(rest)?;
    match parser::split_weight_clause(&main) {
        Ok((_, Some(_))) | Err(_) => return Err(rc_err(101, "weights not allowed")),
        Ok((_, None)) => {}
    }
    Ok((main, quals))
}

fn sp_parse_qualifiers_after(main_and_opts: &str) -> Result<(String, Option<String>, Qualifiers), String> {
    // Split unquoted top-level comma first.
    let (head, opts) = split_comma(main_and_opts);
    let (body, quals) = sp_qualifiers(head.trim())?;
    Ok((body, if opts.trim().is_empty() { None } else { Some(opts.trim().to_string()) }, quals))
}

// ---------------------------------------------------------------------------
// Spatial matrix construction
// ---------------------------------------------------------------------------


// ---------------------------------------------------------------------------
// Shapefile / DBF readers and spshape2dta
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
#[allow(dead_code)]
struct ShpPolygon {
    parts: Vec<Vec<(f64, f64)>>,
    bbox: (f64, f64, f64, f64),
}

fn shp_read_i32_be(b: &[u8]) -> i32 {
    i32::from_be_bytes([b[0], b[1], b[2], b[3]])
}
fn shp_read_i32_le(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}
fn shp_read_f64_le(b: &[u8]) -> f64 {
    f64::from_le_bytes([b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7]])
}

fn read_shp_polygons(path: &Path) -> Result<Vec<ShpPolygon>, String> {
    let data = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if data.len() < 100 {
        return Err(format!("{}: invalid shapefile header", path.display()));
    }
    if shp_read_i32_be(&data[0..4]) != 9994 {
        return Err(format!("{}: invalid shapefile file code", path.display()));
    }
    let mut polys = Vec::new();
    let mut off = 100usize;
    while off + 8 <= data.len() {
        let _rec_num = shp_read_i32_be(&data[off..off + 4]);
        let content_words_raw = shp_read_i32_be(&data[off + 4..off + 8]);
        if content_words_raw < 2 {
            break;
        }
        let content_len = (content_words_raw as usize).saturating_mul(2);
        off += 8;
        if content_len > data.len().saturating_sub(off) {
            break;
        }
        let c = &data[off..off + content_len];
        let shape_type = shp_read_i32_le(&c[0..4]);
        if shape_type == 0 {
            polys.push(ShpPolygon { parts: Vec::new(), bbox: (0.0, 0.0, 0.0, 0.0) });
        } else if shape_type == 5 || shape_type == 15 || shape_type == 25 {
            if content_len < 44 {
                return Err(format!("{}: truncated polygon record", path.display()));
            }
            let xmin = shp_read_f64_le(&c[4..12]);
            let ymin = shp_read_f64_le(&c[12..20]);
            let xmax = shp_read_f64_le(&c[20..28]);
            let ymax = shp_read_f64_le(&c[28..36]);
            let num_parts = shp_read_i32_le(&c[36..40]).max(0) as usize;
            let num_points = shp_read_i32_le(&c[40..44]).max(0) as usize;
            let parts_end = 44 + 4 * num_parts;
            let pts_end = parts_end + 16 * num_points;
            if pts_end > content_len {
                return Err(format!("{}: truncated polygon geometry", path.display()));
            }
            let mut starts = Vec::with_capacity(num_parts);
            for i in 0..num_parts {
                starts.push(shp_read_i32_le(&c[44 + 4 * i..48 + 4 * i]).max(0) as usize);
            }
            if starts.is_empty() && num_points > 0 {
                starts.push(0);
            }
            let mut parts = Vec::new();
            for k in 0..starts.len() {
                let s = starts[k].min(num_points);
                let e = if k + 1 < starts.len() { starts[k + 1].min(num_points) } else { num_points };
                let mut ring = Vec::with_capacity(e.saturating_sub(s));
                for pi in s..e {
                    let p = parts_end + 16 * pi;
                    ring.push((shp_read_f64_le(&c[p..p + 8]), shp_read_f64_le(&c[p + 8..p + 16])));
                }
                if !ring.is_empty() {
                    parts.push(ring);
                }
            }
            polys.push(ShpPolygon { parts, bbox: (xmin, ymin, xmax, ymax) });
        } else {
            // Unsupported non-polygon shape type; keep placeholder so IDs align.
            polys.push(ShpPolygon { parts: Vec::new(), bbox: (0.0, 0.0, 0.0, 0.0) });
        }
        off += content_len;
    }
    Ok(polys)
}

fn polygon_centroid(poly: &ShpPolygon) -> (f64, f64) {
    let mut area2 = 0.0;
    let mut cx6 = 0.0;
    let mut cy6 = 0.0;
    let mut sx = 0.0;
    let mut sy = 0.0;
    let mut cnt = 0.0;
    for ring in &poly.parts {
        if ring.is_empty() { continue; }
        let n = ring.len();
        let mut pts: Vec<(f64, f64)> = ring.clone();
        if n > 0 && (ring[0].0 != ring[n - 1].0 || ring[0].1 != ring[n - 1].1) {
            pts.push(ring[0]);
        }
        for w in pts.windows(2) {
            let (x0, y0) = w[0];
            let (x1, y1) = w[1];
            let cross = x0 * y1 - x1 * y0;
            area2 += cross;
            cx6 += (x0 + x1) * cross;
            cy6 += (y0 + y1) * cross;
        }
        for &(x, y) in &pts[..pts.len().saturating_sub(1)] {
            sx += x;
            sy += y;
            cnt += 1.0;
        }
    }
    if area2.abs() > 1e-18 {
        (cx6 / (3.0 * area2), cy6 / (3.0 * area2))
    } else if cnt > 0.0 {
        (sx / cnt, sy / cnt)
    } else {
        (f64::NAN, f64::NAN)
    }
}

#[derive(Debug, Clone)]
struct DbfField {
    name: String,
    kind: char,
    len: usize,
    dec: usize,
}

type DbfRows = Vec<Option<Vec<Cell>>>;

fn read_dbf(path: &Path) -> Result<(Vec<DbfField>, DbfRows), String> {
    let data = fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if data.len() < 32 {
        return Err(format!("{}: invalid DBF file", path.display()));
    }
    let nrec = u32::from_le_bytes([data[4], data[5], data[6], data[7]]) as usize;
    let header_len = u16::from_le_bytes([data[8], data[9]]) as usize;
    let record_len = u16::from_le_bytes([data[10], data[11]]) as usize;
    let mut fields = Vec::new();
    let mut pos = 32usize;
    while pos + 32 <= data.len() && data[pos] != 0x0D {
        let fd = &data[pos..pos + 32];
        let name_bytes: Vec<u8> = fd[0..11].iter().copied().take_while(|&b| b != 0).collect();
        let name = String::from_utf8_lossy(&name_bytes).trim().to_string();
        let kind = fd[11] as char;
        let len = fd[16] as usize;
        let dec = fd[17] as usize;
        if !name.is_empty() {
            fields.push(DbfField { name, kind, len, dec });
        }
        pos += 32;
    }
    if record_len == 0 {
        return Err(format!("{}: invalid DBF record length", path.display()));
    }
    let max_rec = data.len().saturating_sub(header_len) / record_len;
    let nrec_safe = nrec.min(max_rec);
    let mut rows = Vec::with_capacity(nrec_safe);
    let mut rec_pos = header_len;
    for _ in 0..nrec_safe {
        if rec_pos + record_len > data.len() {
            break;
        }
        let rec = &data[rec_pos..rec_pos + record_len];
        rec_pos += record_len;
        if rec.first().copied() == Some(b'*') {
            rows.push(None);
            continue;
        }
        let mut row = Vec::with_capacity(fields.len());
        let mut fpos = 1usize;
        for f in &fields {
            let end = (fpos + f.len).min(rec.len());
            let raw = if fpos < rec.len() { &rec[fpos..end] } else { &[][..] };
            let text = String::from_utf8_lossy(raw);
            let trimmed = text.trim();
            let cell = match f.kind {
                'N' | 'F' if f.dec > 0 => {
                    if trimmed.is_empty() {
                        Cell::Missing
                    } else {
                        match trimmed.parse::<f64>() {
                            Ok(v) if v.is_finite() => Cell::Number(v),
                            _ => Cell::Missing,
                        }
                    }
                }
                'N' | 'F' => {
                    if trimmed.is_empty() {
                        Cell::Missing
                    } else if let Ok(v) = trimmed.parse::<i64>() {
                        Cell::Number(v as f64)
                    } else {
                        match trimmed.parse::<f64>() {
                            Ok(v) if v.is_finite() => Cell::Number(v),
                            _ => Cell::Missing,
                        }
                    }
                }
                'L' => match trimmed.chars().next().unwrap_or(' ').to_ascii_uppercase() {
                    'T' | 'Y' => Cell::Number(1.0),
                    'F' | 'N' => Cell::Number(0.0),
                    _ => Cell::Missing,
                },
                _ => Cell::String(trimmed.to_string()),
            };
            row.push(cell);
            fpos += f.len;
        }
        rows.push(Some(row));
    }
    Ok((fields, rows))
}

impl Interpreter {
    pub(super) fn exec_spshape2dta(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let name = strip_quotes(main.trim()).to_string();
        if name.is_empty() {
            return Err(rc_err(198, "spshape2dta requires a shapefile name"));
        }
        let base = name.trim_end_matches(".shp").trim_end_matches(".dbf").trim_end_matches(".zip").to_string();
        let opts_list = split_option_tokens(opts);
        let clear = opts_list.iter().any(|o| o.eq_ignore_ascii_case("clear"));
        let replace = opts_list.iter().any(|o| o.eq_ignore_ascii_case("replace"));
        let mut out_stem = base.clone();
        for opt in &opts_list {
            if let Some(inner) = parse_paren_option(opt, &["saving", "sav"]) {
                out_stem = strip_quotes(inner.trim()).to_string();
            } else if opt.trim().is_empty() || opt.eq_ignore_ascii_case("clear") || opt.eq_ignore_ascii_case("replace") {
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        if !clear && self.dataset.is_some() {
            return Err(rc_err(198, "spshape2dta requires option clear when data are in memory"));
        }
        let shp_path = self.resolve_path(&format!("{base}.shp"))?;
        let dbf_path = self.resolve_path(&format!("{base}.dbf"))?;
        if !shp_path.is_file() {
            return Err(rc_err(601, format!("file {base}.shp not found")));
        }
        if !dbf_path.is_file() {
            return Err(rc_err(601, format!("file {base}.dbf not found")));
        }
        let out_data_name = format!("{out_stem}.dta");
        let out_shp_name = format!("{out_stem}_shp.dta");
        let out_data_path = self.resolve_path(&out_data_name)?;
        let out_shp_path = self.resolve_path(&out_shp_name)?;
        if !replace {
            if out_data_path.exists() {
                return Err(rc_err(602, format!("file {out_data_name} already exists")));
            }
            if out_shp_path.exists() {
                return Err(rc_err(602, format!("file {out_shp_name} already exists")));
            }
        }
        if clear {
            self.dataset = None;
            self.panel_var = None;
            self.time_var = None;
        }

        let polys = read_shp_polygons(&shp_path)?;
        let (fields, dbf_rows_opt) = read_dbf(&dbf_path)?;
        if dbf_rows_opt.len() < polys.len() {
            return Err(rc_err(198, format!("shapefile has {} shapes but DBF has {} records", polys.len(), dbf_rows_opt.len())));
        }
        let mut kept_polys: Vec<ShpPolygon> = Vec::with_capacity(polys.len());
        let mut dbf_rows: Vec<Vec<Cell>> = Vec::with_capacity(polys.len());
        for (poly, opt_row) in polys.into_iter().zip(dbf_rows_opt) {
            if let Some(row) = opt_row {
                kept_polys.push(poly);
                dbf_rows.push(row);
            }
        }
        let n = kept_polys.len();
        if !quiet {
            println!("  (importing .shp file)");
            println!("  (importing .dbf file)");
            println!("  (creating _ID spatial-unit id)");
            println!("  (creating _CX coordinate)");
            println!("  (creating _CY coordinate)");
        }

        // Build attribute dataset: _ID, _CX, _CY, then DBF fields.
        let mut variables: Vec<VariableMeta> = Vec::new();
        let mut rows: Vec<Vec<Cell>> = vec![Vec::new(); n];
        let mut add_var = |name: &str, ty: VariableType, fmt: &str, label: &str, vals: Vec<Cell>| -> Result<(), String> {
            if variables.iter().any(|v| v.name.eq_ignore_ascii_case(name)) {
                return Err(rc_err(110, format!("variable {name} already defined")));
            }
            variables.push(VariableMeta {
                name: name.to_string(),
                storage_type: ty,
                format: fmt.to_string(),
                label: label.to_string(),
                value_label: String::new(),
            });
            for (i, v) in vals.into_iter().enumerate() {
                rows[i].push(v);
            }
            Ok(())
        };
        let ids_vals: Vec<Cell> = (0..n).map(|i| Cell::Number((i + 1) as f64)).collect();
        add_var("_ID", VariableType::Long, "%12.0g", "Spatial-unit ID", ids_vals)?;
        let centroids: Vec<(f64, f64)> = kept_polys.iter().map(polygon_centroid).collect();
        add_var(
            "_CX",
            VariableType::Double,
            "%10.0g",
            "x-coordinate of area centroid",
            centroids
                .iter()
                .map(|c| if c.0.is_finite() { Cell::Number(c.0) } else { Cell::Missing })
                .collect(),
        )?;
        add_var(
            "_CY",
            VariableType::Double,
            "%10.0g",
            "y-coordinate of area centroid",
            centroids
                .iter()
                .map(|c| if c.1.is_finite() { Cell::Number(c.1) } else { Cell::Missing })
                .collect(),
        )?;
        for (fi, f) in fields.iter().enumerate() {
            let vals: Vec<Cell> = (0..n).map(|r| dbf_rows[r].get(fi).cloned().unwrap_or(Cell::Missing)).collect();
            let (ty, fmt) = match f.kind {
                'C' | 'D' => {
                    let maxlen = vals.iter().map(|c| match c {
                        Cell::String(s) => s.len(),
                        _ => 0,
                    }).max().unwrap_or(0).clamp(1, 2045);
                    (VariableType::FixedString(maxlen as u16), format!("%{}s", maxlen))
                }
                _ => {
                    if f.dec > 0 {
                        (VariableType::Double, "%10.0g".to_string())
                    } else {
                        (VariableType::Double, format!("%{}.0f", f.len.max(9)))
                    }
                }
            };
            add_var(&f.name, ty, &fmt, &f.name, vals)?;
        }
        let data_release = Release::V118;
        let data_byte_order = ByteOrder::LittleEndian;
        let mut data_ds = Dataset {
            release: data_release,
            byte_order: data_byte_order,
            dataset_label: String::new(),
            timestamp: None,
            variables,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: vec![0],
            sort_preserve_tags: Vec::new(),
        };
        sp_set_char(&mut data_ds, "sp__ver", "1")?;
        sp_set_char(&mut data_ds, "sp__ID", "_ID")?;
        sp_set_char(&mut data_ds, "sp__CX", "_CX")?;
        sp_set_char(&mut data_ds, "sp__CY", "_CY")?;
        sp_set_char(&mut data_ds, "sp__coord_sys", "planar")?;
        let shp_base_name = Path::new(&out_shp_name)
            .file_name()
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| out_shp_name.clone());
        sp_set_char(&mut data_ds, "sp__shp_dta", &shp_base_name)?;
        data_ds.to_dta(&out_data_path)?;

        // Build translated shapefile dataset.
        let mut shp_vars = vec![
            VariableMeta { name: "_ID".to_string(), storage_type: VariableType::Long, format: "%12.0g".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "_X".to_string(), storage_type: VariableType::Double, format: "%10.0g".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "_Y".to_string(), storage_type: VariableType::Double, format: "%10.0g".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "rec_header".to_string(), storage_type: VariableType::LongString, format: "%9s".to_string(), label: String::new(), value_label: String::new() },
            VariableMeta { name: "shape_order".to_string(), storage_type: VariableType::Long, format: "%12.0g".to_string(), label: String::new(), value_label: String::new() },
        ];
        let mut shp_rows: Vec<Vec<Cell>> = Vec::new();
        for (pi, poly) in kept_polys.iter().enumerate() {
            let id = (pi + 1) as f64;
            let mut order = 1i64;
            let mut parts: Vec<&Vec<(f64, f64)>> = poly.parts.iter().collect();
            if parts.is_empty() {
                shp_rows.push(vec![Cell::Number(id), Cell::Missing, Cell::Missing, Cell::String(String::new()), Cell::Number(order as f64)]);
            } else {
                for ring in parts.drain(..) {
                    shp_rows.push(vec![Cell::Number(id), Cell::Missing, Cell::Missing, Cell::String(String::new()), Cell::Number(order as f64)]);
                    order += 1;
                    for &(x, y) in ring {
                        shp_rows.push(vec![Cell::Number(id), Cell::Number(x), Cell::Number(y), Cell::String(String::new()), Cell::Number(order as f64)]);
                        order += 1;
                    }
                }
            }
        }
        let shp_ds = Dataset {
            release: data_release,
            byte_order: data_byte_order,
            dataset_label: String::new(),
            timestamp: None,
            variables: std::mem::take(&mut shp_vars),
            rows: shp_rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: vec![0, 4],
            sort_preserve_tags: Vec::new(),
        };
        shp_ds.to_dta(&out_shp_path)?;

        if !quiet {
            println!("  file {out_shp_name} created");
            println!("  file {out_data_name} created");
        }
        Ok(())
    }
}

type BitPoint = (u64, u64);
type ShpRingsMap = HashMap<i64, Vec<Vec<(f64, f64)>>>;
type SegMap = HashMap<(BitPoint, BitPoint), Vec<usize>>;

#[inline]
fn f64_key(v: f64) -> u64 {
    if v == 0.0 { 0.0_f64.to_bits() } else { v.to_bits() }
}

fn shapefile_geoms(path: &Path) -> Result<ShpRingsMap, String> {
    let ds = Dataset::from_dta(path)?;
    let idcol = ds.column_index("_ID")?;
    let xcol = ds.column_index("_X")?;
    let ycol = ds.column_index("_Y")?;
    let mut out: ShpRingsMap = HashMap::new();
    let mut cur_id: Option<i64> = None;
    let mut cur_ring: Vec<(f64, f64)> = Vec::new();
    for row in &ds.rows {
        let id = row[idcol].as_number().map(|v| v.round() as i64);
        let x = row[xcol].as_number();
        let y = row[ycol].as_number();
        match (id, x, y) {
            (Some(idv), Some(xv), Some(yv)) if xv.is_finite() && yv.is_finite() => {
                if cur_id != Some(idv) {
                    if let Some(prev) = cur_id {
                        if !cur_ring.is_empty() {
                            out.entry(prev).or_default().push(std::mem::take(&mut cur_ring));
                        }
                    }
                    cur_id = Some(idv);
                }
                cur_ring.push((xv, yv));
            }
            _ => {
                if let Some(prev) = cur_id {
                    if !cur_ring.is_empty() {
                        out.entry(prev).or_default().push(std::mem::take(&mut cur_ring));
                    }
                }
                cur_ring.clear();
            }
        }
    }
    if let Some(prev) = cur_id {
        if !cur_ring.is_empty() {
            out.entry(prev).or_default().push(cur_ring);
        }
    }
    Ok(out)
}

fn build_contiguity(
    ids: &[f64],
    geoms: &ShpRingsMap,
    rook: bool,
    first: bool,
    second_weight: Option<f64>,
) -> Vec<Vec<f64>> {
    let n = ids.len();
    let mut adj = sp_zero(n);
    let idx_of: HashMap<i64, usize> = ids.iter().enumerate()
        .filter_map(|(i, &id)| if id.is_finite() { Some((id.round() as i64, i)) } else { None })
        .collect();
    let mut pair_set: HashSet<(usize, usize)> = HashSet::new();
    if rook {
        let mut seg_map: SegMap = HashMap::new();
        for (&id, rings) in geoms {
            let Some(&idx) = idx_of.get(&id) else { continue; };
            for ring in rings {
                if ring.len() < 2 { continue; }
                let mut add_seg = |p0: (f64, f64), p1: (f64, f64)| {
                    let mut a = (f64_key(p0.0), f64_key(p0.1));
                    let mut b = (f64_key(p1.0), f64_key(p1.1));
                    if a == b { return; }
                    if b < a { std::mem::swap(&mut a, &mut b); }
                    seg_map.entry((a, b)).or_default().push(idx);
                };
                for pair in ring.windows(2) {
                    add_seg(pair[0], pair[1]);
                }
                let first_p = ring[0];
                let last_p = ring[ring.len() - 1];
                if (f64_key(first_p.0), f64_key(first_p.1)) != (f64_key(last_p.0), f64_key(last_p.1)) {
                    add_seg(last_p, first_p);
                }
            }
        }
        for us in seg_map.values() {
            let mut us2 = us.clone();
            us2.sort_unstable();
            us2.dedup();
            for i in 0..us2.len() {
                for j in i + 1..us2.len() {
                    pair_set.insert((us2[i], us2[j]));
                    pair_set.insert((us2[j], us2[i]));
                }
            }
        }
    } else {
        let mut pt_map: HashMap<BitPoint, Vec<usize>> = HashMap::new();
        for (&id, rings) in geoms {
            let Some(&idx) = idx_of.get(&id) else { continue; };
            let mut seen_pts: HashSet<BitPoint> = HashSet::new();
            for ring in rings {
                for &p in ring {
                    let key = (f64_key(p.0), f64_key(p.1));
                    if seen_pts.insert(key) {
                        pt_map.entry(key).or_default().push(idx);
                    }
                }
            }
        }
        for us in pt_map.values() {
            let mut us2 = us.clone();
            us2.sort_unstable();
            us2.dedup();
            for i in 0..us2.len() {
                for j in i + 1..us2.len() {
                    pair_set.insert((us2[i], us2[j]));
                    pair_set.insert((us2[j], us2[i]));
                }
            }
        }
    }
    for (i, j) in pair_set {
        adj[i][j] = 1.0;
    }
    let mut out = sp_zero(n);
    if first {
        for i in 0..n {
            for j in 0..n { out[i][j] = adj[i][j]; }
        }
    }
    if let Some(w) = second_weight {
        for i in 0..n {
            for j in 0..n {
                if i == j || adj[i][j] > 0.0 { continue; }
                let found = adj.iter().take(n).enumerate().any(|(k, row)| adj[i][k] > 0.0 && row[j] > 0.0);
                if found { out[i][j] = w; }
            }
        }
    }
    out
}

fn haversine_distance(lat1: f64, lon1: f64, lat2: f64, lon2: f64, unit: &str) -> f64 {
    let r = if unit.eq_ignore_ascii_case("miles") { 3958.7613 } else { 6371.0088 };
    let t1 = lat1.to_radians();
    let t2 = lat2.to_radians();
    let dt = (lat2 - lat1).to_radians();
    let dn = (lon2 - lon1).to_radians();
    let h = (dt / 2.0).sin().powi(2) + t1.cos() * t2.cos() * (dn / 2.0).sin().powi(2);
    2.0 * r * h.sqrt().min(1.0).asin()
}

fn sp_pair_distance(cs: &str, unit: &str, x1: f64, y1: f64, x2: f64, y2: f64) -> f64 {
    if cs == "latlong" {
        haversine_distance(y1, x1, y2, x2, unit)
    } else {
        ((x2 - x1).powi(2) + (y2 - y1).powi(2)).sqrt()
    }
}

impl Interpreter {
    fn sp_require_set(&self) -> Result<&Dataset, String> {
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "data not spset"))?;
        if !sp_is_set(ds) {
            return Err(rc_err(459, "data not spset"));
        }
        Ok(ds)
    }

    fn sp_store_r_info(&mut self, ds: &Dataset) {
        let id = sp_id_var(ds);
        let idsrc = sp_id_source(ds);
        let cx = sp_cx_var(ds).unwrap_or_default();
        let cy = sp_cy_var(ds).unwrap_or_default();
        let (cs, du) = sp_coordsys(ds);
        let shp = sp_shpfile(ds);
        let path = shp.as_ref().map(|s| self.cwd.join(s).display().to_string()).unwrap_or_default();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("sp_ver".to_string(), Cell::String("1".to_string()));
        self.r_results.insert("sp_id".to_string(), Cell::String(id));
        self.r_results.insert("sp_id_var".to_string(), Cell::String(idsrc));
        self.r_results.insert("sp_shp_dta_path".to_string(), Cell::String(path));
        self.r_results.insert("sp_shp_dta".to_string(), Cell::String(shp.unwrap_or_default()));
        self.r_results.insert("sp_cx".to_string(), Cell::String(cx));
        self.r_results.insert("sp_cy".to_string(), Cell::String(cy));
        self.r_results.insert("sp_coord_sys".to_string(), Cell::String(cs.clone()));
        self.r_results.insert("sp_coord_sys_dunit".to_string(), Cell::String(du));
    }

    fn sp_print_setting(&self, ds: &Dataset, quiet: bool) {
        if quiet { return; }
        let fn_show = self.globals.get("S_FN").cloned().unwrap_or_else(|| ".".to_string());
        let base = Path::new(&fn_show).file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| fn_show.clone());
        if !self.globals.contains_key("S_FN") && self.dataset.is_some() {
            // Stata displays the name of the dataset; use a conventional fallback.
        }
        println!("      Sp dataset: {}", base);
        println!("Linked shapefile: {}", sp_shpfile(ds).unwrap_or_else(|| "none".to_string()));
        println!("            Data: {}", if self.panel_var.is_some() { "Panel" } else { "Cross sectional" });
        let id = sp_id_var(ds);
        let idsrc = sp_id_source(ds);
        if !idsrc.is_empty() && idsrc != id {
            println!(" Spatial-unit ID: {id} (equal to {idsrc})");
        } else {
            println!(" Spatial-unit ID: {id}");
        }
        if let Some(ref tv) = self.time_var {
            println!("         Time ID: {tv} (see xtset)");
        }
        let cx = sp_cx_var(ds);
        let cy = sp_cy_var(ds);
        match (cx, cy) {
            (Some(cx), Some(cy)) => {
                let (cs, du) = sp_coordsys(ds);
                if cs == "latlong" {
                    println!("     Coordinates: {cy}, {cx} (latitude-and-longitude, {du})");
                } else {
                    println!("     Coordinates: {cy}, {cx} (planar)");
                }
            }
            _ => println!("     Coordinates: none"),
        }
    }

    #[inline(never)]
    pub(super) fn exec_spset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        let main_trim = main.trim();
        let opts_list = split_option_tokens(opts);
        let clear_opt = opts_list.iter().any(|o| o.eq_ignore_ascii_case("clear"));
        if clear_opt {
            if !main_trim.is_empty() {
                return Err(rc_err(198, format!("{} invalid", main_trim)));
            }
            for opt in &opts_list {
                if !opt.trim().is_empty() && !opt.eq_ignore_ascii_case("clear") {
                    return Err(rc_err(198, format!("option {opt} not allowed")));
                }
            }
            if let Some(ds) = self.dataset.as_mut() {
                ds.characteristics.retain(|c| {
                    !(matches!(c.target(), CharacteristicTarget::Dataset) && c.name().starts_with("sp__"))
                });
            }
            return Ok(());
        }
        let is_modify = opts_list.iter().any(|o| o.eq_ignore_ascii_case("modify"));
        if main_trim.is_empty() && opts.trim().is_empty() {
            let ds = self.dataset.as_ref().cloned().ok_or_else(|| rc_err(459, "data not spset"))?;
            if !sp_is_set(&ds) { return Err(rc_err(459, "data not spset")); }
            self.sp_store_r_info(&ds);
            self.sp_print_setting(&ds, quiet);
            return Ok(());
        }
        if is_modify {
            let (ds_snapshot, _) = {
                let ds = self.sp_require_set()?;
                (ds.clone(), ())
            };
            let mut ds = ds_snapshot;
            let mut nocoord = false;
            let mut noshp = false;
            let mut replace_id = false;
            let mut new_coord: Option<(String, String)> = None;
            let mut new_cs: Option<String> = None;
            let mut new_shp: Option<String> = None;
            for opt in &opts_list {
                let low = opt.to_ascii_lowercase();
                if low.is_empty() {
                    continue;
                }
                if low == "modify" || low == "noshpfile" || low == "noshp" || low == "nocoord" || low == "replace" {
                    if low == "noshpfile" || low == "noshp" { noshp = true; }
                    if low == "nocoord" { nocoord = true; }
                    if low == "replace" { replace_id = true; }
                    continue;
                }
                if let Some(inner) = parse_paren_option(opt, &["coordsys"]) {
                    new_cs = Some(inner.trim().to_string());
                    continue;
                }
                if let Some(inner) = parse_paren_option(opt, &["coord", "coordinates"]) {
                    let parts = split_names(inner.trim());
                    if parts.len() == 2 {
                        new_coord = Some((parts[0].clone(), parts[1].clone()));
                    } else {
                        return Err(rc_err(198, "coord() requires two variables"));
                    }
                    continue;
                }
                if let Some(inner) = parse_paren_option(opt, &["shpfile", "shp"]) {
                    new_shp = Some(inner.trim().to_string());
                    continue;
                }
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
            if !main_trim.is_empty() {
                let new_id_var = main_trim.to_string();
                let idcol = ds.column_index(&new_id_var)?;
                if !ds.variables[idcol].name.eq_ignore_ascii_case("_ID") {
                    if replace_id {
                        if sp_shpfile(&ds).is_some() && !noshp {
                            return Err(rc_err(198, "cannot replace ID when linked to a shapefile; use noshpfile"));
                        }
                        self.sp_validate_id_col(&ds, idcol)?;
                        self.sp_set_id_from_col(&mut ds, &new_id_var)?;
                    } else {
                        return Err(rc_err(459, "data already spset; specify replace to change ID"));
                    }
                }
            }
            if noshp {
                sp_set_char(&mut ds, "sp__shp_dta", "")?;
            }
            if nocoord {
                sp_set_char(&mut ds, "sp__CX", "")?;
                sp_set_char(&mut ds, "sp__CY", "")?;
            }
            if let Some((xvar, yvar)) = new_coord {
                if sp_shpfile(&ds).is_some() && !noshp {
                    return Err(rc_err(198, "coord() not allowed when linked to a shapefile; use noshpfile"));
                }
                let xcol = ds.column_index(&xvar)?;
                let ycol = ds.column_index(&yvar)?;
                let xs: Vec<Cell> = ds.rows.iter().map(|r| r[xcol].clone()).collect();
                let ys: Vec<Cell> = ds.rows.iter().map(|r| r[ycol].clone()).collect();
                self.set_or_add_var(&mut ds, "_CX", VariableType::Double, xs)?;
                self.set_or_add_var(&mut ds, "_CY", VariableType::Double, ys)?;
                sp_set_char(&mut ds, "sp__CX", "_CX")?;
                sp_set_char(&mut ds, "sp__CY", "_CY")?;
            }
            if let Some(cs) = new_cs {
                let (system, unit) = self.parse_coordsys(&cs)?;
                sp_set_char(&mut ds, "sp__coord_sys", &system)?;
                sp_set_char(&mut ds, "sp__coord_sys_dunit", &unit)?;
            }
            if let Some(shp) = new_shp {
                let mut file = shp.clone();
                if !file.ends_with(".dta") { file.push_str(".dta"); }
                let path = self.resolve_path(&file)?;
                if !path.is_file() {
                    return Err(rc_err(601, format!("file {file} not found")));
                }
                sp_set_char(&mut ds, "sp__shp_dta", &file)?;
                // Compute area centroids from shapefile if not set.
                if sp_cx_var(&ds).is_none() || sp_cy_var(&ds).is_none() {
                    let geom = shapefile_geoms(&path)?;
                    let idvar = sp_id_var(&ds);
                    let idcol = ds.column_index(&idvar)?;
                    let mut cxs = Vec::with_capacity(ds.rows.len());
                    let mut cys = Vec::with_capacity(ds.rows.len());
                    for row in &ds.rows {
                        let id = row[idcol].as_number().map(|v| v.round() as i64).unwrap_or(0);
                        if let Some(rings) = geom.get(&id) {
                            let (cx, cy) = polygon_centroid(&ShpPolygon {
                                parts: rings.clone(),
                                bbox: (0.0, 0.0, 0.0, 0.0),
                            });
                            cxs.push(if cx.is_finite() { Cell::Number(cx) } else { Cell::Missing });
                            cys.push(if cy.is_finite() { Cell::Number(cy) } else { Cell::Missing });
                        } else {
                            cxs.push(Cell::Missing); cys.push(Cell::Missing);
                        }
                    }
                    self.set_or_add_var(&mut ds, "_CX", VariableType::Double, cxs)?;
                    self.set_or_add_var(&mut ds, "_CY", VariableType::Double, cys)?;
                    sp_set_char(&mut ds, "sp__CX", "_CX")?;
                    sp_set_char(&mut ds, "sp__CY", "_CY")?;
                }
            }
            self.dataset = Some(ds);
            let dsref = self.dataset.as_ref().unwrap().clone();
            self.sp_store_r_info(&dsref);
            self.sp_print_setting(&dsref, quiet);
            return Ok(());
        }
        // Setting data for the first time: spset idvar [, coord(...) coordsys(...)]
        if main_trim.split_whitespace().count() > 1 {
            return Err(rc_err(198, "spset expects one ID variable"));
        }
        if main_trim.is_empty() {
            return Err(rc_err(198, "spset requires an ID variable"));
        }
        let idvar = main_trim.to_string();
        let mut ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "no data in memory"))?.clone();
        if sp_is_set(&ds) {
            return Err(rc_err(459, "data already spset"));
        }
        let idcol = ds.column_index(&idvar)?;
        if !matches!(ds.variables[idcol].storage_type, VariableType::Byte | VariableType::Int | VariableType::Long | VariableType::Float | VariableType::Double) {
            return Err(rc_err(459, "ID variable must be numeric"));
        }
        let mut new_coord: Option<(String, String)> = None;
        let mut new_cs: Option<String> = None;
        for opt in &opts_list {
            if let Some(inner) = parse_paren_option(opt, &["coord", "coordinates"]) {
                let parts = split_names(inner.trim());
                if parts.len() == 2 { new_coord = Some((parts[0].clone(), parts[1].clone())); }
                else { return Err(rc_err(198, "coord() requires two variables")); }
            } else if let Some(inner) = parse_paren_option(opt, &["coordsys"]) {
                new_cs = Some(inner.trim().to_string());
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        // Unique positive integer ID (within panel if panel data)
        self.sp_validate_id_col(&ds, idcol)?;
        self.sp_set_id_from_col(&mut ds, &idvar)?;
        if let Some((xvar, yvar)) = new_coord {
            let xcol = ds.column_index(&xvar)?;
            let ycol = ds.column_index(&yvar)?;
            let xs: Vec<Cell> = ds.rows.iter().map(|r| r[xcol].clone()).collect();
            let ys: Vec<Cell> = ds.rows.iter().map(|r| r[ycol].clone()).collect();
            self.set_or_add_var(&mut ds, "_CX", VariableType::Double, xs)?;
            self.set_or_add_var(&mut ds, "_CY", VariableType::Double, ys)?;
            sp_set_char(&mut ds, "sp__CX", "_CX")?;
            sp_set_char(&mut ds, "sp__CY", "_CY")?;
        }
        let (system, unit) = if let Some(cs) = new_cs {
            self.parse_coordsys(&cs)?
        } else {
            ("planar".to_string(), String::new())
        };
        sp_set_char(&mut ds, "sp__ver", "1")?;
        sp_set_char(&mut ds, "sp__ID", "_ID")?;
        sp_set_char(&mut ds, "sp__coord_sys", &system)?;
        if !unit.is_empty() { sp_set_char(&mut ds, "sp__coord_sys_dunit", &unit)?; }
        // auto link shapefile if <stem>_shp.dta exists
        if sp_shpfile(&ds).is_none() {
            if let Some(fn_path) = self.globals.get("S_FN").cloned() {
                let p = PathBuf::from(&fn_path);
                if let Some(stem) = p.file_stem().and_then(|s| s.to_str()) {
                    let shp_name = format!("{stem}_shp.dta");
                    if self.cwd.join(&shp_name).is_file() {
                        sp_set_char(&mut ds, "sp__shp_dta", &shp_name)?;
                    }
                }
            }
        }
        self.dataset = Some(ds);
        let dsref = self.dataset.as_ref().unwrap().clone();
        self.sp_store_r_info(&dsref);
        self.sp_print_setting(&dsref, quiet);
        Ok(())
    }

    fn sp_validate_id_col(&self, ds: &Dataset, idcol: usize) -> Result<(), String> {
        let time_col = self.time_var.as_ref().and_then(|t| ds.column_index(t).ok());
        let mut seen: HashSet<(i64, Option<u64>)> = HashSet::new();
        for row in &ds.rows {
            let v = row[idcol]
                .as_number()
                .ok_or_else(|| rc_err(459, "ID variable contains missing values"))?;
            if !v.is_finite() {
                return Err(rc_err(459, "ID variable contains missing values"));
            }
            if v <= 0.0 || v.fract() != 0.0 {
                return Err(rc_err(459, "ID variable must contain positive integers"));
            }
            let key = (v as i64, time_col.and_then(|tc| row[tc].as_number().map(|x| x.to_bits())));
            if !seen.insert(key) {
                return Err(rc_err(459, "ID does not uniquely identify observations"));
            }
        }
        Ok(())
    }

    fn parse_coordsys(&self, raw: &str) -> Result<(String, String), String> {
        let inner = raw.trim().trim_end_matches(')');
        let parts: Vec<String> = inner.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect();
        if parts.is_empty() { return Err(rc_err(198, "coordsys() requires planar or latlong")); }
        let sys = parts[0].to_ascii_lowercase();
        if sys != "planar" && sys != "latlong" {
            return Err(rc_err(198, format!("unknown coordinate system {sys}")));
        }
        let mut unit = String::new();
        if sys == "latlong" {
            unit = if parts.len() > 1 {
                let u = parts[1].to_ascii_lowercase();
                if u == "mi" || u.starts_with("mile") {
                    "miles".to_string()
                } else if u == "km" || u.starts_with("kilo") {
                    "kilometers".to_string()
                } else {
                    return Err(rc_err(198, format!("unknown distance unit {}", parts[1])));
                }
            } else {
                "miles".to_string()
            };
        }
        Ok((sys, unit))
    }

    fn sp_set_id_from_col(&self, ds: &mut Dataset, idvar: &str) -> Result<(), String> {
        let idcol = ds.column_index(idvar)?;
        let vals: Vec<Cell> = ds.rows.iter().map(|r| r[idcol].clone()).collect();
        if ds.variable_index("_ID").is_some() {
            let col = ds.variable_index("_ID").unwrap();
            ds.variables[col].storage_type = VariableType::Double;
            for (i, row) in ds.rows.iter_mut().enumerate() {
                row[col] = vals[i].clone();
            }
        } else {
            ds.add_variable("_ID".to_string(), VariableType::Double, vals)?;
        }
        sp_set_char(ds, "sp__ID", "_ID")?;
        sp_set_char(ds, "sp__ID_var", idvar)?;
        Ok(())
    }

    fn set_or_add_var(&self, ds: &mut Dataset, name: &str, ty: VariableType, vals: Vec<Cell>) -> Result<(), String> {
        if let Some(col) = ds.variable_index(name) {
            ds.variables[col].storage_type = ty;
            for (i, row) in ds.rows.iter_mut().enumerate() {
                row[col] = vals[i].clone();
            }
        } else {
            ds.add_variable(name.to_string(), ty, vals)?;
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spmatrix
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spmatrix(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, arg) = split_word(rest.trim());
        let sub = sub.to_ascii_lowercase();
        match sub.as_str() {
            "create" => self.spmatrix_create(arg, quiet),
            "dir" | "list" => {
                if !arg.trim().is_empty() {
                    return Err(rc_err(198, format!("invalid syntax: {}", arg.trim())));
                }
                self.spmatrix_dir(quiet)
            }
            "clear" => {
                if !arg.trim().is_empty() {
                    return Err(rc_err(198, format!("invalid syntax: {}", arg.trim())));
                }
                self.spatial.mats.clear();
                self.spatial.order.clear();
                Ok(())
            }
            "drop" => {
                let (main, opts) = split_comma(arg);
                if !opts.trim().is_empty() {
                    return Err(rc_err(198, format!("option {} not allowed", opts.trim())));
                }
                let parts = split_names(main.trim());
                if parts.len() != 1 {
                    return Err(rc_err(198, "spmatrix drop requires a single matrix name"));
                }
                let name = parts[0].clone();
                if self.spatial.mats.remove(&name).is_none() {
                    return Err(rc_err(111, format!("weighting matrix {name} not found")));
                }
                self.spatial.order.retain(|n| n != &name);
                Ok(())
            }
            "copy" => {
                let (main, opts) = split_comma(arg);
                let mut replace = false;
                for opt in split_option_tokens(opts) {
                    if opt.trim().is_empty() {
                        continue;
                    }
                    if opt.eq_ignore_ascii_case("replace") {
                        replace = true;
                    } else {
                        return Err(rc_err(198, format!("option {opt} not allowed")));
                    }
                }
                let parts = split_names(main.trim());
                if parts.len() != 2 { return Err(rc_err(198, "spmatrix copy requires two names")); }
                let src = self.spatial.mats.get(&parts[0]).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {} not found", parts[0])))?;
                let exists = self.spatial.mats.contains_key(&parts[1]);
                if exists && !replace { return Err(rc_err(110, format!("weighting matrix {} already exists", parts[1]))); }
                let mut m = src;
                m.name = parts[1].clone();
                self.spatial.mats.insert(parts[1].clone(), m);
                if !exists {
                    self.spatial.order.push(parts[1].clone());
                }
                Ok(())
            }
            "normalize" => self.spmatrix_normalize(arg, quiet),
            "summarize" => self.spmatrix_summarize(arg, quiet),
            "note" => self.spmatrix_note(arg, quiet),
            "export" => self.spmatrix_export(arg, quiet),
            "import" => self.spmatrix_import(arg, quiet),
            "save" => self.spmatrix_save(arg, quiet),
            "use" => self.spmatrix_use(arg, quiet),
            "fromdata" => self.spmatrix_fromdata(arg, quiet),
            "userdefined" => self.spmatrix_userdefined(arg, quiet),
            "matafromsp" => self.spmatrix_matafromsp(arg, quiet),
            "spfrommata" => self.spmatrix_spfrommata(arg, quiet),
            "" => Err(rc_err(198, "spmatrix requires a subcommand")),
            _ => Err(rc_err(199, format!("spmatrix subcommand {sub} not recognized"))),
        }
    }
}

fn sp_unique_ids_for_sample(ds: &Dataset, mask: &[bool]) -> Result<(Vec<f64>, Vec<usize>), String> {
    let idcol = ds.column_index(&sp_id_var(ds))?;
    let mut ids = Vec::new();
    let mut rows = Vec::new();
    let mut seen: HashSet<u64> = HashSet::new();
    for (r, row) in ds.rows.iter().enumerate() {
        if !mask[r] {
            continue;
        }
        let v = row[idcol]
            .as_number()
            .ok_or_else(|| rc_err(459, "spatial-unit ID contains missing values"))?;
        if !v.is_finite() {
            return Err(rc_err(459, "spatial-unit ID contains missing values"));
        }
        if !seen.insert(v.to_bits()) {
            return Err(rc_err(459, "spatial-unit ID does not uniquely identify observations"));
        }
        ids.push(v);
        rows.push(r);
    }
    Ok((ids, rows))
}

fn sp_parse_using_file(main: &str) -> Result<(String, String), String> {
    let trimmed = main.trim();
    let mut in_quotes = false;
    let bytes = trimmed.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        if bytes[i] == b'"' {
            in_quotes = !in_quotes;
            i += 1;
            continue;
        }
        if !in_quotes && bytes[i].is_ascii_whitespace() {
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            let kw_start = i;
            while i < bytes.len() && !bytes[i].is_ascii_whitespace() {
                i += 1;
            }
            if trimmed[kw_start..i].eq_ignore_ascii_case("using") {
                let name = trimmed[..start].trim().to_string();
                let file = strip_quotes(trimmed[i..].trim()).to_string();
                if !name.is_empty() && !file.is_empty() {
                    return Ok((name, file));
                }
                break;
            }
            continue;
        }
        i += 1;
    }
    Err(rc_err(198, "expected: name using filename"))
}

fn sp_parse_norm_value(raw: &str) -> Result<String, String> {
    let low = raw.trim().to_ascii_lowercase();
    match low.as_str() {
        "spectral" | "spectralradius" | "spectral_radius" => Ok("spectral".to_string()),
        "minmax" | "min_max" => Ok("minmax".to_string()),
        "row" | "rownormalize" => Ok("row".to_string()),
        "none" => Ok("none".to_string()),
        _ => Err(rc_err(198, format!("unknown normalization {low}"))),
    }
}

impl Interpreter {
    fn spmatrix_create(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (head, opts) = split_comma(arg);
        let (main_no_qual, opts_str, quals) = sp_parse_qualifiers_after(head.trim())?;
        let opts_all = format!("{}{}", opts_str.unwrap_or_default(), if opts.trim().is_empty() { String::new() } else { format!(",{}", opts) });
        let parts = split_names(main_no_qual.trim());
        if parts.len() != 2 { return Err(rc_err(198, "spmatrix create requires type and matrix name")); }
        let kindarg = parts[0].to_ascii_lowercase();
        let name = parts[1].clone();
        let mut replace = false;
        let mut norm = "spectral".to_string();
        let mut rook = false;
        let mut first_flag = false;
        let mut second_weight: Option<f64> = None;
        let mut vtruncate: Option<f64> = None;
        for opt in split_option_tokens(&opts_all) {
            let low = opt.to_ascii_lowercase();
            if low.is_empty() { continue; }
            if low == "replace" { replace = true; continue; }
            if low == "rook" { rook = true; continue; }
            if low == "first" { first_flag = true; continue; }
            if low == "second" { second_weight = Some(1.0); continue; }
            if let Some(inner) = parse_paren_option(&opt, &["second", "s"]) {
                second_weight = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid second() value"))?);
                continue;
            }
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                norm = sp_parse_norm_value(inner.trim())?;
                continue;
            }
            if let Some(inner) = parse_paren_option(&opt, &["vtruncate", "vtrunc"]) {
                vtruncate = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid vtruncate() value"))?);
                continue;
            }
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
        if self.spatial.mats.contains_key(&name) && !replace {
            return Err(rc_err(110, format!("weighting matrix {name} already exists")));
        }
        let ds = self.sp_require_set()?.clone();
        let mask = self.selected_mask(&ds, &quals)?;
        let (ids, sample_rows) = sp_unique_ids_for_sample(&ds, &mask)?;
        let n = ids.len();
        if n == 0 { return Err(rc_err(200, "no observations")); }
        let mut mat = sp_zero(n);
        let kind = if kindarg.starts_with("cont") {
            let shp_name = sp_shpfile(&ds).ok_or_else(|| rc_err(459, "data not linked to a shapefile"))?;
            let shp_path = self.resolve_path(&shp_name)?;
            let geoms = shapefile_geoms(&shp_path)?;
            let first = if second_weight.is_some() { first_flag } else { true };
            mat = build_contiguity(&ids, &geoms, rook, first, second_weight);
            "contiguity".to_string()
        } else if kindarg.starts_with("idist") {
            let cx = sp_cx_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
            let cy = sp_cy_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
            let xcol = ds.column_index(&cx)?;
            let ycol = ds.column_index(&cy)?;
            let (cs, du) = sp_coordsys(&ds);
            let coords: Vec<(f64, f64)> = sample_rows
                .iter()
                .map(|&r| {
                    (
                        ds.rows[r][xcol].as_number().unwrap_or(f64::NAN),
                        ds.rows[r][ycol].as_number().unwrap_or(f64::NAN),
                    )
                })
                .collect();
            for i in 0..n {
                let (x1, y1) = coords[i];
                for j in 0..n {
                    if i == j { continue; }
                    let (x2, y2) = coords[j];
                    let d = sp_pair_distance(&cs, &du, x1, y1, x2, y2);
                    if !d.is_finite() || d == 0.0 { mat[i][j] = 0.0; continue; }
                    let val = 1.0 / d;
                    if let Some(vt) = vtruncate {
                        if val <= vt { mat[i][j] = 0.0; continue; }
                    }
                    mat[i][j] = val;
                }
            }
            "idistance".to_string()
        } else {
            return Err(rc_err(199, format!("unknown spmatrix create type {kindarg}")));
        };
        sp_normalize_matrix(&mut mat, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind, norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace {
            self.spatial.order.retain(|n| n != &name);
        }
        self.spatial.order.push(name.clone());
        if !quiet {
            println!("  (weighting matrix {name} created)");
        }
        Ok(())
    }

    fn spmatrix_dir(&mut self, quiet: bool) -> Result<(), String> {
        let mut names: Vec<String> = self.spatial.mats.keys().cloned().collect();
        names.sort();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("names".to_string(), Cell::String(names.join(" ")));
        if !quiet {
            if names.is_empty() {
                println!("no spatial weighting matrices in memory");
            } else {
                println!("    Weighting matrix name                    N x N         Type            Normalization");
                println!();
                for name in &names {
                    let m = self.spatial.mats.get(name).unwrap();
                    let n = m.mat.len();
                    println!("{:>28}      {:>6} x {:<6}   {:>10}      {:>12}", name, n, n, m.kind, m.norm);
                }
            }
        }
        Ok(())
    }
}

fn sp_validate_matrix_ids(ids: &[f64]) -> Result<(), String> {
    let mut seen: HashSet<i64> = HashSet::with_capacity(ids.len());
    for &id in ids {
        if !id.is_finite() || id <= 0.0 || id.fract() != 0.0 {
            return Err(rc_err(459, "weighting matrix IDs must be positive integers"));
        }
        if !seen.insert(id as i64) {
            return Err(rc_err(459, "weighting matrix IDs must be unique"));
        }
    }
    Ok(())
}

impl Interpreter {
    fn spmatrix_summarize(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        if !opts.trim().is_empty() {
            return Err(rc_err(198, format!("option {} not allowed", opts.trim())));
        }
        let names = split_names(main.trim());
        if names.len() != 1 {
            return Err(rc_err(198, "spmatrix summarize requires a single matrix name"));
        }
        let name = names[0].clone();
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        let n = m.mat.len();
        let mut min = f64::INFINITY;
        let mut min0 = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        let mut sum = 0.0;
        for row in &m.mat {
            for &v in row {
                if !v.is_finite() { continue; }
                min = min.min(v);
                max = max.max(v);
                sum += v;
                if v > 0.0 { min0 = min0.min(v); }
            }
        }
        let mean = if n > 0 { sum / ((n * n) as f64) } else { f64::NAN };
        if min0 == f64::INFINITY { min0 = f64::NAN; }
        let is_contiguity = m.kind == "contiguity";
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("n".to_string(), Cell::Number(n as f64));
        self.r_results.insert("min".to_string(), Cell::Number(min));
        self.r_results.insert("min0".to_string(), Cell::Number(min0));
        self.r_results.insert("mean".to_string(), Cell::Number(mean));
        self.r_results.insert("max".to_string(), Cell::Number(max));
        self.r_results.insert("type".to_string(), Cell::String(m.kind.clone()));
        self.r_results.insert("normalization".to_string(), Cell::String(m.norm.clone()));
        let mut neigh = Vec::new();
        if is_contiguity && n > 0 {
            for row in &m.mat {
                let k = row.iter().filter(|&&v| v.abs() > 1e-14).count() as f64;
                neigh.push(k);
            }
            let nmin = neigh.iter().cloned().fold(f64::INFINITY, f64::min);
            let nmax = neigh.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let nmean = neigh.iter().sum::<f64>() / (neigh.len() as f64);
            self.r_results.insert("n_min".to_string(), Cell::Number(nmin));
            self.r_results.insert("n_mean".to_string(), Cell::Number(nmean));
            self.r_results.insert("n_max".to_string(), Cell::Number(nmax));
        }
        if !quiet {
            println!("Weighting matrix {name}");
            println!();
            println!("          Type        {:>20}", m.kind);
            println!("Normalization        {:>20}", m.norm);
            println!("Dimension            {:>20}", format!("{} x {}", n, n));
            println!("Elements");
            println!("   minimum           {:>20}", sp_fmt_num(min));
            println!("   minimum > 0       {:>20}", sp_fmt_num(min0));
            println!("   mean              {:>20}", sp_fmt_num(mean));
            println!("   max               {:>20}", sp_fmt_num(max));
            if is_contiguity && !neigh.is_empty() {
                let nmin = neigh.iter().cloned().fold(f64::INFINITY, f64::min);
                let nmax = neigh.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                let nmean = neigh.iter().sum::<f64>() / (neigh.len() as f64);
                println!("Neighbors");
                println!("   minimum           {:>20}", sp_fmt_num(nmin));
                println!("   mean              {:>20}", sp_fmt_num(nmean));
                println!("   maximum           {:>20}", sp_fmt_num(nmax));
            }
        }
        Ok(())
    }

    fn spmatrix_normalize(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (head, opts) = split_comma(arg);
        let parts = split_names(head.trim());
        if parts.len() != 1 { return Err(rc_err(198, "spmatrix normalize requires a single matrix name")); }
        let name = parts[0].clone();
        let mut norm = "spectral".to_string();
        for opt in split_option_tokens(opts) {
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                norm = sp_parse_norm_value(inner.trim())?;
            } else if !opt.trim().is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let m = self.spatial.mats.get_mut(&name).ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        sp_normalize_matrix(&mut m.mat, &norm);
        m.norm = norm;
        let _ = quiet;
        Ok(())
    }

    fn spmatrix_note(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let trimmed = arg.trim();
        let (name_part, text_part) = if let Some(pos) = trimmed.find(':') {
            (trimmed[..pos].trim(), Some(trimmed[pos + 1..].trim()))
        } else {
            (trimmed, None)
        };
        let (name_main, name_opts) = split_comma(name_part);
        if !name_opts.trim().is_empty() {
            return Err(rc_err(198, format!("option {} not allowed", name_opts.trim())));
        }
        let parts = split_names(name_main.trim());
        if parts.len() != 1 {
            return Err(rc_err(198, "spmatrix note requires a single matrix name"));
        }
        let name = parts[0].clone();
        let m = self.spatial.mats.get_mut(&name).ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        if let Some(t) = text_part {
            m.note = t.to_string();
        } else if !quiet {
            println!("{}", m.note);
        }
        Ok(())
    }

    fn spmatrix_export(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (name, mut file) = sp_parse_using_file(main)?;
        let mut replace = false;
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; }
            else { return Err(rc_err(198, format!("option {opt} not allowed"))); }
        }
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        if Path::new(&file).extension().is_none() { file.push_str(".txt"); }
        let path = self.resolve_path(&file)?;
        if path.exists() && !replace { return Err(rc_err(602, format!("file {file} already exists"))); }
        let n = m.mat.len();
        let mut out = String::new();
        out.push_str(&format!("{n}\n"));
        for i in 0..n {
            out.push_str(&sp_int_id(m.ids[i]));
            for j in 0..n {
                out.push(' ');
                out.push_str(&format!("{:.15}", m.mat[i][j]));
            }
            out.push('\n');
        }
        fs::write(&path, out).map_err(|e| format!("{}: {e}", path.display()))?;
        if !quiet { println!("  (matrix {name} saved in file {file})"); }
        Ok(())
    }

    fn spmatrix_import(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (name, mut file) = sp_parse_using_file(main)?;
        let mut replace = false;
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; }
            else { return Err(rc_err(198, format!("option {opt} not allowed"))); }
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        if Path::new(&file).extension().is_none() { file.push_str(".txt"); }
        let path = self.resolve_path(&file)?;
        let content = fs::read_to_string(&path).map_err(|_| rc_err(601, format!("file {file} not found")))?;
        let mut lines = content.lines().filter(|l| !l.trim().is_empty());
        let n: usize = lines.next().ok_or_else(|| rc_err(198, "invalid spmatrix export file"))?.trim().parse().map_err(|_| rc_err(198, "invalid matrix size"))?;
        let mut ids = Vec::with_capacity(n);
        let mut mat = vec![vec![0.0; n]; n];
        for row in mat.iter_mut().take(n) {
            let line = lines.next().ok_or_else(|| rc_err(198, "invalid spmatrix export file"))?;
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() != n + 1 { return Err(rc_err(198, "invalid spmatrix export file row")); }
            ids.push(toks[0].parse::<f64>().map_err(|_| rc_err(198, "invalid ID in matrix file"))?);
            for (j, cell) in row.iter_mut().enumerate().take(n) {
                let v = toks[j + 1].parse::<f64>().map_err(|_| rc_err(198, "invalid matrix value"))?;
                if !v.is_finite() {
                    return Err(rc_err(198, "matrix values must be finite"));
                }
                *cell = v;
            }
        }
        sp_validate_matrix_ids(&ids)?;
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind: "custom".to_string(), norm: "none".to_string(), note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name.clone());
        if !quiet { println!("  (weighting matrix {name} imported)"); }
        Ok(())
    }

    fn spmatrix_save(&self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (name, mut file) = sp_parse_using_file(main)?;
        let mut replace = false;
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; }
            else { return Err(rc_err(198, format!("option {opt} not allowed"))); }
        }
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        if Path::new(&file).extension().is_none() { file.push_str(".stswm"); }
        let path = self.resolve_path(&file)?;
        if path.exists() && !replace { return Err(rc_err(602, format!("file {file} already exists"))); }
        let n = m.mat.len();
        let mut out = String::new();
        out.push_str("DODOSPMAT1\n");
        out.push_str(&format!("{}\n{}\n{}\n{}\n{}\n", m.name, m.kind, m.norm, m.note.replace('\n', " "), n));
        for i in 0..n {
            out.push_str(&format!("{:.17}", m.ids[i]));
            for j in 0..n { out.push(' '); out.push_str(&format!("{:.17}", m.mat[i][j])); }
            out.push('\n');
        }
        fs::write(&path, out).map_err(|e| format!("{}: {e}", path.display()))?;
        if !quiet { println!("  (matrix {name} saved in file {file})"); }
        Ok(())
    }

    fn spmatrix_use(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (name, mut file) = sp_parse_using_file(main)?;
        let mut replace = false;
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; }
            else { return Err(rc_err(198, format!("option {opt} not allowed"))); }
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        if Path::new(&file).extension().is_none() { file.push_str(".stswm"); }
        let path = self.resolve_path(&file)?;
        let content = fs::read_to_string(&path).map_err(|_| rc_err(601, format!("file {file} not found")))?;
        let mut lines = content.lines();
        if lines.next().unwrap_or("") != "DODOSPMAT1" { return Err(rc_err(198, "not a spatial weighting matrix file")); }
        let _oldname = lines.next().unwrap_or("");
        let kind = lines.next().unwrap_or("custom").to_string();
        let norm = lines.next().unwrap_or("none").to_string();
        let note = lines.next().unwrap_or("").to_string();
        let n: usize = lines.next().unwrap_or("0").trim().parse().unwrap_or(0);
        let mut ids = Vec::with_capacity(n);
        let mut mat = vec![vec![0.0; n]; n];
        for row in mat.iter_mut().take(n) {
            let line = lines.next().ok_or_else(|| rc_err(198, "invalid matrix file"))?;
            let toks: Vec<&str> = line.split_whitespace().collect();
            if toks.len() != n + 1 { return Err(rc_err(198, "invalid matrix file")); }
            ids.push(toks[0].parse::<f64>().map_err(|_| rc_err(198, "invalid ID"))?);
            for (j, cell) in row.iter_mut().enumerate().take(n) {
                let v = toks[j + 1].parse::<f64>().map_err(|_| rc_err(198, "invalid value"))?;
                if !v.is_finite() {
                    return Err(rc_err(198, "matrix values must be finite"));
                }
                *cell = v;
            }
        }
        sp_validate_matrix_ids(&ids)?;
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind, norm, note: note.clone() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        if !quiet && !note.is_empty() { println!("  ({note})"); }
        Ok(())
    }

    fn spmatrix_fromdata(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (lhs, rhs) = match main.split_once('=') {
            Some((a, b)) => (a.trim().to_string(), b.trim().to_string()),
            None => return Err(rc_err(198, "spmatrix fromdata requires name = varlist")),
        };
        let name = lhs;
        let mut replace = false;
        let mut idist = false;
        let mut norm = "spectral".to_string();
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; continue; }
            if opt.eq_ignore_ascii_case("idistance") { idist = true; continue; }
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                norm = sp_parse_norm_value(inner.trim())?;
                continue;
            }
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let ds = self.sp_require_set()?.clone();
        let cols = parser::expand_varlist_columns(&ds, &rhs)?;
        let n = ds.row_count();
        if cols.len() != n { return Err(rc_err(198, "varlist must contain one variable per observation")); }
        let mask = vec![true; n];
        let (ids, _) = sp_unique_ids_for_sample(&ds, &mask)?;
        let mut mat = vec![vec![0.0; n]; n];
        for (i, row) in mat.iter_mut().enumerate().take(n) {
            for (j, cell) in row.iter_mut().enumerate().take(n) {
                let v = ds.rows[i][cols[j]].as_number().unwrap_or(f64::NAN);
                *cell = if idist { if v == 0.0 || !v.is_finite() { 0.0 } else { 1.0 / v } } else if v.is_finite() { v } else { 0.0 };
            }
        }
        sp_normalize_matrix(&mut mat, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind: "custom".to_string(), norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        let _ = quiet;
        Ok(())
    }

    fn spmatrix_userdefined(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (lhs, mut rhs) = match main.split_once('=') {
            Some((a, b)) => (a.trim().to_string(), b.trim().to_string()),
            None => return Err(rc_err(198, "spmatrix userdefined requires name = fcn(varlist)")),
        };
        let name = lhs;
        let (body, opts2, quals) = sp_parse_qualifiers_after(&rhs)?;
        rhs = body.trim().to_string();
        let optsv: Vec<String> = split_option_tokens(opts).into_iter().chain(split_option_tokens(&opts2.unwrap_or_default())).collect();
        let mut replace = false;
        let mut norm = "spectral".to_string();
        for opt in &optsv {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; continue; }
            if let Some(inner) = parse_paren_option(opt, &["normalize", "norm"]) {
                norm = sp_parse_norm_value(inner.trim())?;
                continue;
            }
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
        let open = rhs.find('(').ok_or_else(|| rc_err(198, "spmatrix userdefined requires fcn(varlist)"))?;
        let close = rhs.rfind(')').ok_or_else(|| rc_err(198, "spmatrix userdefined requires fcn(varlist)"))?;
        if close <= open {
            return Err(rc_err(198, "spmatrix userdefined requires fcn(varlist)"));
        }
        if !rhs[close + 1..].trim().is_empty() {
            return Err(rc_err(198, format!("unexpected tokens after {}()", rhs[..open].trim())));
        }
        let fcn = rhs[..open].trim().to_string();
        let varlist = rhs[open + 1..close].trim().to_string();
        if fcn.contains('(') || fcn.contains(')') || varlist.contains('(') || varlist.contains(')') {
            return Err(rc_err(198, "spmatrix userdefined requires fcn(varlist)"));
        }
        if !(fcn.starts_with('S') || fcn.starts_with('A')) {
            return Err(rc_err(198, "userdefined function must start with S or A"));
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let ds = self.sp_require_set()?.clone();
        let mask = self.selected_mask(&ds, &quals)?;
        let (ids, selected_rows) = sp_unique_ids_for_sample(&ds, &mask)?;
        let n = ids.len();
        let cols = parser::expand_varlist_columns(&ds, &varlist)?;
        let mut mat = sp_zero(n);
        let symmetric = fcn.starts_with('S');
        for i in 0..n {
            let vi: Vec<f64> = cols.iter().map(|&c| ds.rows[selected_rows[i]][c].as_number().unwrap_or(f64::NAN)).collect();
            let maxj = if symmetric { i + 1 } else { n };
            for j in 0..maxj {
                if i == j { continue; }
                let vj: Vec<f64> = cols.iter().map(|&c| ds.rows[selected_rows[j]][c].as_number().unwrap_or(f64::NAN)).collect();
                let val = self.call_mata_scalar_fn(&fcn, &[vi.clone(), vj.clone()])?;
                if !val.is_finite() {
                    return Err(rc_err(3499, format!("{fcn}() returned a missing or non-finite value")));
                }
                mat[i][j] = val;
                if symmetric { mat[j][i] = val; }
            }
        }
        sp_normalize_matrix(&mut mat, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids, mat, kind: "custom".to_string(), norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        let _ = quiet;
        Ok(())
    }

    fn call_mata_scalar_fn(&mut self, fcn: &str, args: &[Vec<f64>]) -> Result<f64, String> {
        let vals: Vec<crate::mata::Value> = args.iter().map(|a| crate::mata::Value::Real(crate::mata::Mat::row(a.clone()))).collect();
        let out = self.call_mata_function(fcn, vals, true)?;
        match out {
            crate::mata::Value::Real(m) if !m.d.is_empty() => Ok(m.d[0]),
            _ => Err(rc_err(3499, format!("{fcn}() did not return a scalar"))),
        }
    }

    fn spmatrix_matafromsp(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        if !opts.trim().is_empty() {
            return Err(rc_err(198, format!("option {} not allowed", opts.trim())));
        }
        let eqpos = main.find('=').ok_or_else(|| rc_err(198, "spmatrix matafromsp requires = spmatname"))?;
        let lhs: Vec<String> = main[..eqpos].split_whitespace().map(|s| s.to_string()).collect();
        let rhs: Vec<String> = main[eqpos + 1..].split_whitespace().map(|s| s.to_string()).collect();
        if lhs.len() != 2 || rhs.len() != 1 {
            return Err(rc_err(198, "spmatrix matafromsp requires: matamatrix matavec = spmatname"));
        }
        let name = rhs[0].clone();
        let m = self.spatial.mats.get(&name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {name} not found")))?;
        let n = m.mat.len();
        let md = crate::mata::Mat { r: n, c: n, d: m.mat.iter().flatten().cloned().collect() };
        let idm = crate::mata::Mat::col(m.ids.clone());
        let Some(mata) = self.mata.as_mut() else { return Err(rc_err(3499, "Mata is not available")); };
        mata.set_global(&lhs[0], crate::mata::Value::Real(md));
        mata.set_global(&lhs[1], crate::mata::Value::Real(idm));
        let _ = quiet;
        Ok(())
    }

    fn spmatrix_spfrommata(&mut self, arg: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(arg);
        let (lhs, rhs) = match main.split_once('=') {
            Some((a, b)) => (a.trim().to_string(), b.trim().to_string()),
            None => return Err(rc_err(198, "spmatrix spfrommata requires name = matamatrix matavec")),
        };
        let name = lhs;
        let parts = split_names(rhs.trim());
        if parts.len() != 2 { return Err(rc_err(198, "spmatrix spfrommata requires matrix and vector")); }
        let mut replace = false;
        let mut norm = "spectral".to_string();
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("replace") { replace = true; continue; }
            if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
                norm = sp_parse_norm_value(inner.trim())?;
                continue;
            }
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
        if self.spatial.mats.contains_key(&name) && !replace { return Err(rc_err(110, format!("weighting matrix {name} already exists"))); }
        let Some(mata) = self.mata.as_ref() else { return Err(rc_err(3499, "Mata is not available")); };
        let mv = mata.get_global(&parts[0]).ok_or_else(|| rc_err(3499, format!("{} not found", parts[0])))?;
        let iv = mata.get_global(&parts[1]).ok_or_else(|| rc_err(3499, format!("{} not found", parts[1])))?;
        let mat = match mv { crate::mata::Value::Real(m) => m, _ => return Err(rc_err(3499, "matrix must be real")), };
        let idsmat = match iv { crate::mata::Value::Real(m) => m, _ => return Err(rc_err(3499, "ID vector must be real")), };
        if mat.r != mat.c { return Err(rc_err(3499, "matrix must be square")); }
        let n = mat.r;
        if idsmat.d.len() != n { return Err(rc_err(3499, "ID vector must have one element per row")); }
        sp_validate_matrix_ids(&idsmat.d)?;
        let mut matrix = vec![vec![0.0; n]; n];
        for (i, row) in matrix.iter_mut().enumerate().take(n) {
            row.copy_from_slice(mat.row_vec(i));
            if row.iter().any(|v| !v.is_finite()) {
                return Err(rc_err(198, "matrix values must be finite"));
            }
        }
        sp_normalize_matrix(&mut matrix, &norm);
        let sm = SpatialMatrix { name: name.clone(), ids: idsmat.d.clone(), mat: matrix, kind: "custom".to_string(), norm, note: String::new() };
        self.spatial.mats.insert(name.clone(), sm);
        if replace { self.spatial.order.retain(|x| x != &name); }
        self.spatial.order.push(name);
        let _ = quiet;
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spgenerate
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spgenerate(&mut self, rest: &str) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest);
        if !opts_part.trim().is_empty() {
            return Err(rc_err(198, format!("option {} not allowed", opts_part.trim())));
        }
        let (type_name, name, expression, qualifiers) = parse_assignment(main_part)?;
        if name.is_empty() || !name.chars().next().map(|c| c.is_alphabetic() || c == '_').unwrap_or(false) || !name.chars().all(|c| c.is_alphanumeric() || c == '_') {
            return Err(rc_err(198, format!("{name} invalid name")));
        }
        let ty = if let Some(t) = type_name.as_deref() {
            parser::storage_type_from_name(Some(t))?
        } else { VariableType::Double };
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "no data in memory"))?.clone();
        let _ = self.sp_require_set()?;
        let expr = expression.trim();
        let (w_name, v_name) = expr.split_once('*').or_else(|| expr.split_once('#')).ok_or_else(|| rc_err(198, "spgenerate expects spmatname*varname"))?;
        let w_name = w_name.trim();
        let v_name = v_name.trim();
        let sm = self.spatial.mats.get(w_name).cloned().ok_or_else(|| rc_err(111, format!("weighting matrix {w_name} not found")))?;
        let vcol = ds.column_index(v_name)?;
        let idcol = ds.column_index(&sp_id_var(&ds))?;
        let mask = self.selected_mask(&ds, &qualifiers)?;
        let nmat = sm.mat.len();
        let mut id_to_idx: HashMap<u64, usize> = HashMap::with_capacity(nmat);
        for (idx, &id) in sm.ids.iter().enumerate() {
            id_to_idx.insert(id.to_bits(), idx);
        }
        // Group selected rows by time variable when xtset panel data are active.
        // Rows with missing time variable stay missing instead of sharing one pseudo-period.
        let time_col = self.time_var.as_ref().and_then(|t| ds.column_index(t).ok());
        let mut groups: HashMap<Option<u64>, Vec<usize>> = HashMap::new();
        for (r, &keep) in mask.iter().enumerate() {
            if !keep { continue; }
            let tkey = if let Some(tc) = time_col {
                match ds.rows[r][tc].as_number().filter(|v| v.is_finite()) {
                    Some(v) => Some(v.to_bits()),
                    None => continue,
                }
            } else {
                None
            };
            groups.entry(tkey).or_default().push(r);
        }
        let mut out_vals = vec![Cell::Missing; ds.row_count()];
        for rows in groups.values() {
            let mut xvec = vec![f64::NAN; nmat];
            let mut seen_ids: HashSet<u64> = HashSet::with_capacity(rows.len());
            for &r in rows {
                let id_opt = ds.rows[r][idcol].as_number().filter(|v| v.is_finite());
                let Some(idv) = id_opt else { continue; };
                if !seen_ids.insert(idv.to_bits()) {
                    return Err(rc_err(459, "spatial-unit ID does not uniquely identify observations"));
                }
                if let Some(&j) = id_to_idx.get(&idv.to_bits()) {
                    if let Some(v) = ds.rows[r][vcol].as_number() {
                        if v.is_finite() {
                            xvec[j] = v;
                        }
                    }
                }
            }
            for &r in rows {
                let id_opt = ds.rows[r][idcol].as_number().filter(|v| v.is_finite());
                let Some(idv) = id_opt else { continue; };
                let Some(&i) = id_to_idx.get(&idv.to_bits()) else { continue; };
                let mut acc = 0.0_f64;
                let mut missing = false;
                for (j, &xv) in xvec.iter().enumerate().take(nmat) {
                    let w = sm.mat[i][j];
                    if w != 0.0 {
                        if !xv.is_finite() {
                            missing = true;
                            break;
                        }
                        acc += w * xv;
                    }
                }
                out_vals[r] = if missing { Cell::Missing } else { Cell::Number(acc) };
            }
        }
        let mut ds2 = ds;
        ds2.add_variable(name, ty, out_vals)?;
        self.dataset = Some(ds2);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spdistance
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spdistance(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        if !opts.trim().is_empty() {
            return Err(rc_err(198, format!("option {} not allowed", opts.trim())));
        }
        let parts: Vec<String> = main.split_whitespace().map(|s| s.to_string()).collect();
        if parts.len() != 2 {
            return Err(rc_err(198, "spdistance requires two ID values"));
        }
        let id1: f64 = parts[0].parse().map_err(|_| rc_err(198, "invalid ID"))?;
        let id2: f64 = parts[1].parse().map_err(|_| rc_err(198, "invalid ID"))?;
        let ds = self.sp_require_set()?.clone();
        let idcol = ds.column_index(&sp_id_var(&ds))?;
        let cx = sp_cx_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
        let cy = sp_cy_var(&ds).ok_or_else(|| rc_err(459, "coordinates not set"))?;
        let xcol = ds.column_index(&cx)?;
        let ycol = ds.column_index(&cy)?;
        let find = |id: f64| -> Result<(f64, f64), String> {
            for row in &ds.rows {
                if let Some(v) = row[idcol].as_number() {
                    if v.to_bits() == id.to_bits() {
                        let x = row[xcol].as_number().ok_or_else(|| rc_err(459, "missing coordinates"))?;
                        let y = row[ycol].as_number().ok_or_else(|| rc_err(459, "missing coordinates"))?;
                        return Ok((x, y));
                    }
                }
            }
            Err(rc_err(459, format!("ID {id} not found")))
        };
        let (x1, y1) = find(id1)?;
        let (x2, y2) = find(id2)?;
        let (cs, du) = sp_coordsys(&ds);
        let dist = sp_pair_distance(&cs, &du, x1, y1, x2, y2);
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("distance".to_string(), Cell::Number(dist));
        self.r_results.insert("coordsys".to_string(), Cell::String(cs.clone()));
        self.r_results.insert("dunits".to_string(), Cell::String(du.clone()));
        if !quiet {
            if cs == "latlong" {
                println!("(data currently use latitude-and-longitude coordinates, {du})");
                println!("      _ID         (x, y) (latitude-and-longitude)");
            } else {
                println!("(data currently use planar coordinates)");
                println!("      _ID         (x, y) (planar)");
            }
            println!();
            println!("{:>7}        ({}, {})", sp_int_id(id1), sp_fmt_num(x1), sp_fmt_num(y1));
            println!("{:>7}        ({}, {})", sp_int_id(id2), sp_fmt_num(x2), sp_fmt_num(y2));
            println!();
            println!("  distance         {} {}", sp_fmt_num(dist), if cs == "latlong" { du.as_str() } else { "planar units" });
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spbalance
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spbalance(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        if !main.trim().is_empty() {
            return Err(rc_err(198, format!("{} invalid", main.trim())));
        }
        let mut do_balance = false;
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("balance") { do_balance = true; }
            else { return Err(rc_err(198, format!("option {opt} not allowed"))); }
        }
        let pv = self.panel_var.clone().ok_or_else(|| rc_err(459, "data not xtset"))?;
        let tv = self.time_var.clone().ok_or_else(|| rc_err(459, "data not xtset"))?;
        let mut ds = self.dataset.as_ref().ok_or_else(|| rc_err(459, "data not xtset"))?.clone();
        let pcol = ds.column_index(&pv)?;
        let tcol = ds.column_index(&tv)?;
        let mut panels: HashMap<u64, HashSet<u64>> = HashMap::new();
        let mut all_times: Vec<f64> = Vec::new();
        let mut seen_t: HashSet<u64> = HashSet::new();
        for row in &ds.rows {
            let p = row[pcol].as_number().ok_or_else(|| rc_err(459, "panel variable contains missing"))?;
            let t = row[tcol].as_number().ok_or_else(|| rc_err(459, "time variable contains missing"))?;
            panels.entry(p.to_bits()).or_default().insert(t.to_bits());
            if seen_t.insert(t.to_bits()) { all_times.push(t); }
        }
        let balanced = panels.values().all(|s| s.len() == all_times.len() && s.len() == panels.values().next().map(|x| x.len()).unwrap_or(0))
            && panels.values().all(|s| all_times.iter().all(|t| s.contains(&t.to_bits())));
        if !balanced && !do_balance {
            self.r_results.clear();
            self.r_matrices.clear();
            self.r_results.insert("balanced".to_string(), Cell::Number(0.0));
            if !quiet {
                println!("  (data not strongly balanced)");
                println!("    Type spbalance, balance to make the data strongly balanced by dropping");
                println!("    observations.");
            }
            return Ok(());
        }
        if !do_balance {
            self.r_results.clear();
            self.r_matrices.clear();
            self.r_results.insert("balanced".to_string(), Cell::Number(1.0));
            if !quiet { println!("  (data strongly balanced)"); }
            return Ok(());
        }
        // Keep times present in every panel.
        let mut common: Option<HashSet<u64>> = None;
        for s in panels.values() {
            common = Some(match common {
                None => s.clone(),
                Some(c) => c.intersection(s).cloned().collect(),
            });
        }
        let common = common.unwrap_or_default();
        if common.is_empty() {
            return Err(rc_err(2000, "no observations"));
        }
        let mut dropped_times: Vec<f64> = Vec::new();
        for t in &all_times {
            if !common.contains(&t.to_bits()) { dropped_times.push(*t); }
        }
        dropped_times.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let before = ds.row_count();
        ds.rows.retain(|row| row[tcol].as_number().map(|t| common.contains(&t.to_bits())).unwrap_or(false));
        let ndrop = before - ds.row_count();
        self.dataset = Some(ds);
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("balanced".to_string(), Cell::Number(1.0));
        self.r_results.insert("Ndropped".to_string(), Cell::Number(ndrop as f64));
        if !dropped_times.is_empty() {
            let tm = StataMatrix::new(1, dropped_times.len(), dropped_times.clone());
            self.r_matrices.insert("T".to_string(), tm);
        }
        if !quiet {
            println!("  balancing data ...");
            let list: Vec<String> = dropped_times.iter().map(|t| format!("{tv} == {}", sp_fmt_num(*t))).collect();
            println!("    {} observations dropped.  Dropped were {}.  Data are now", ndrop, if list.len() == 1 { list[0].replace(&format!("{tv} == "), "") } else { list.join(", ") });
            println!("    strongly balanced.");
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // spcompress
    // -----------------------------------------------------------------------

    #[inline(never)]
    pub(super) fn exec_spcompress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts) = split_comma(rest);
        if !main.trim().is_empty() {
            return Err(rc_err(198, format!("{} invalid", main.trim())));
        }
        let mut force = false;
        for opt in split_option_tokens(opts) {
            if opt.trim().is_empty() { continue; }
            if opt.eq_ignore_ascii_case("force") { force = true; }
            else { return Err(rc_err(198, format!("option {opt} not allowed"))); }
        }
        let ds = self.sp_require_set()?.clone();
        let shp_name = sp_shpfile(&ds).ok_or_else(|| rc_err(459, "data not linked to a shapefile"))?;
        let shp_path = self.resolve_path(&shp_name)?;
        let shp = Dataset::from_dta(&shp_path)?;
        let fn_path = self.globals.get("S_FN").cloned().ok_or_else(|| rc_err(459, "data not saved"))?;
        let data_path = self.resolve_path(&fn_path)?;
        let stem = data_path.file_stem().and_then(|s| s.to_str()).unwrap_or("data").to_string();
        let new_shp_name = format!("{stem}_shp.dta");
        let new_shp_path = match data_path.parent() {
            Some(dir) if !dir.as_os_str().is_empty() => dir.join(&new_shp_name),
            _ => self.resolve_path(&new_shp_name)?,
        };
        if new_shp_path.exists() && !force {
            return Err(rc_err(602, format!("file {new_shp_name} already exists")));
        }
        let ids: HashSet<u64> = sp_ids_for_dataset(&ds, None)?.iter().map(|v| v.to_bits()).collect();
        let shp_idcol = shp.column_index("_ID")?;
        let orig_ids: HashSet<u64> = shp.rows.iter().filter_map(|r| r[shp_idcol].as_number().map(|v| v.to_bits())).collect();
        let mut new_shp = shp.clone();
        new_shp.rows.retain(|r| r[shp_idcol].as_number().map(|v| ids.contains(&v.to_bits())).unwrap_or(false));
        new_shp.to_dta(&new_shp_path)?;
        let mut ds2 = ds;
        sp_set_char(&mut ds2, "sp__shp_dta", &new_shp_name)?;
        self.dataset = Some(ds2);
        if let Some(ds_now) = self.dataset.as_ref() {
            ds_now.to_dta(&data_path)?;
        }
        let ndrop = orig_ids.len().saturating_sub(ids.len());
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("num_drop_ids".to_string(), Cell::Number(ndrop as f64));
        self.r_results.insert("num_ids".to_string(), Cell::Number(ids.len() as f64));
        if !quiet {
            println!("  ({new_shp_name} created with {} spatial units, {} fewer than previously)", ids.len(), ndrop);
            println!("  ({new_shp_name} saved)");
            println!("  ({}.dta saved)", stem);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Spatial regression machinery
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
#[allow(dead_code)]
struct SWMatrix {
    ids: Vec<f64>,
    rows: Vec<Vec<(usize, f64)>>,
    trwpw: f64,
    col_norm2: Vec<f64>,
}

impl SWMatrix {
    fn from_sm(sm: &SpatialMatrix) -> Self {
        let n = sm.mat.len();
        let mut rows = Vec::with_capacity(n);
        let mut trwpw = 0.0;
        let mut col_norm2 = vec![0.0; n];
        for (i, row) in sm.mat.iter().enumerate() {
            let _ = i;
            let mut r = Vec::new();
            for (j, &v) in row.iter().enumerate() {
                if v != 0.0 && v.is_finite() {
                    r.push((j, v));
                    trwpw += v * v;
                    if j < col_norm2.len() { col_norm2[j] += v * v; }
                }
            }
            rows.push(r);
        }
        SWMatrix { ids: sm.ids.clone(), rows, trwpw, col_norm2 }
    }
}

#[derive(Debug, Clone)]
#[allow(dead_code)]
struct SpWOp {
    sw: SWMatrix,
    row_pos: Vec<usize>,
    row_group: Vec<usize>,
    group_rows: Vec<Vec<Option<usize>>>,
    ngroups: usize,
    /// Sparse rows of the sample-restricted submatrix W_S indexed by sample row 0..n.
    sub_rows: Vec<Vec<(usize, f64)>>,
    /// Diagonal of W_S' W_S (column squared norms within the active sample).
    sub_col_norm2: Vec<f64>,
    /// Trace of W_S' W_S within the active sample.
    sub_trwpw: f64,
}

impl SpWOp {
    fn build(sm: &SpatialMatrix, row_ids: &[f64], row_groups: &[usize], force: bool) -> Result<Self, String> {
        let sw = SWMatrix::from_sm(sm);
        let m = sw.ids.len();
        let n = row_ids.len();
        let mut id_pos: HashMap<u64, usize> = HashMap::new();
        for (j, id) in sw.ids.iter().enumerate() {
            id_pos.entry(id.to_bits()).or_insert(j);
        }
        let mut row_pos = Vec::with_capacity(n);
        for id in row_ids {
            if !id.is_finite() {
                return Err(rc_err(459, "missing spatial-unit ID"));
            }
            match id_pos.get(&id.to_bits()) {
                Some(&p) => row_pos.push(p),
                None => return Err(rc_err(459, format!("spatial unit {} not found in weighting matrix", sp_int_id(*id)))),
            }
        }
        let ngroups = row_groups.iter().copied().max().map(|x| x + 1).unwrap_or(0);
        let mut group_rows = vec![vec![None; m]; ngroups];
        for (r, &g) in row_groups.iter().enumerate() {
            if g >= ngroups { continue; }
            let p = row_pos[r];
            if group_rows[g][p].is_some() {
                return Err(rc_err(459, "spatial-unit ID does not uniquely identify observations within time"));
            }
            group_rows[g][p] = Some(r);
        }
        if !force {
            let all_complete = group_rows.iter().all(|g| g.iter().all(|x| x.is_some()));
            if !all_complete {
                return Err(rc_err(459, "estimation sample is a proper subset of the sample used to create the weighting matrix; specify force to override"));
            }
        }
        // Build sample-restricted sparse operator W_S.
        let mut sub_rows: Vec<Vec<(usize, f64)>> = Vec::with_capacity(n);
        let mut sub_col_norm2 = vec![0.0_f64; n];
        let mut sub_trwpw = 0.0_f64;
        for r in 0..n {
            let g = row_groups[r];
            let p = row_pos[r];
            let mut row = Vec::new();
            if let Some(sw_row) = sw.rows.get(p) {
                if let Some(gr) = group_rows.get(g) {
                    for &(j, w) in sw_row {
                        if let Some(Some(c)) = gr.get(j) {
                            row.push((*c, w));
                            sub_col_norm2[*c] += w * w;
                            sub_trwpw += w * w;
                        }
                    }
                }
            }
            sub_rows.push(row);
        }
        Ok(SpWOp {
            sw,
            row_pos,
            row_group: row_groups.to_vec(),
            group_rows,
            ngroups,
            sub_rows,
            sub_col_norm2,
            sub_trwpw,
        })
    }

    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let n = self.sub_rows.len();
        let mut out = vec![0.0; n];
        for (r, row) in self.sub_rows.iter().enumerate() {
            let mut s = 0.0;
            for &(c, w) in row {
                let v = x[c];
                if v.is_finite() {
                    s += w * v;
                }
            }
            out[r] = s;
        }
        out
    }

    fn apply_transpose(&self, x: &[f64]) -> Vec<f64> {
        let n = self.sub_rows.len();
        let mut out = vec![0.0; n];
        for (r, row) in self.sub_rows.iter().enumerate() {
            let val = x[r];
            if !val.is_finite() || val == 0.0 {
                continue;
            }
            for &(c, w) in row {
                out[c] += w * val;
            }
        }
        out
    }

    fn apply_a1s(&self, x: &[f64]) -> Vec<f64> {
        let a = self.apply(x);
        let t = self.apply_transpose(x);
        (0..a.len()).map(|i| a[i] + t[i]).collect()
    }

    /// Heteroskedastic moment operator: A2 = W_S' W_S - diag(W_S' W_S).
    fn apply_a2(&self, x: &[f64]) -> Vec<f64> {
        let w = self.apply(x);
        let mut t = self.apply_transpose(&w);
        for (r, val) in t.iter_mut().enumerate() {
            *val -= self.sub_col_norm2[r] * x[r];
        }
        t
    }

    fn apply_a2s(&self, x: &[f64]) -> Vec<f64> {
        self.apply_a2(x).into_iter().map(|v| 2.0 * v).collect()
    }

    /// Exact spectral radius of the sample-restricted submatrix W_S.
    fn sub_spectral_radius(&self) -> f64 {
        let n = self.sub_rows.len();
        if n == 0 {
            return 0.0;
        }
        if n <= 200 {
            let mut dense = vec![vec![0.0_f64; n]; n];
            for (i, row) in self.sub_rows.iter().enumerate() {
                for &(j, w) in row {
                    dense[i][j] += w;
                }
            }
            return sp_spectral_radius(&dense);
        }
        if let Some(sym) = sp_try_diagonally_symmetrize(&self.sub_rows) {
            return sp_sym_eigenvalues(&sym)
                .into_iter()
                .map(|v| v.abs())
                .fold(0.0_f64, f64::max);
        }
        // Fallback: shifted power iteration if nonnegative, else Arnoldi.
        let nonneg = self.sub_rows.iter().all(|row| row.iter().all(|&(_, v)| v >= -1e-15));
        if nonneg {
            let alpha = self
                .sub_rows
                .iter()
                .map(|row| row.iter().map(|(_, v)| v.abs()).sum::<f64>())
                .fold(0.0_f64, f64::max);
            if alpha <= 0.0 {
                return 0.0;
            }
            let mut v: Vec<f64> = (0..n)
                .map(|i| 1.0 + 0.01 * (((i.wrapping_mul(2654435761)) % 97) as f64) / 97.0)
                .collect();
            let vn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            for x in &mut v {
                *x /= vn;
            }
            let mut lam = 0.0_f64;
            for iter_i in 0..2000 {
                let mut y = self.apply(&v);
                for i in 0..n {
                    y[i] += alpha * v[i];
                }
                let norm = y.iter().map(|x| x * x).sum::<f64>().sqrt();
                if norm == 0.0 || !norm.is_finite() {
                    return 0.0;
                }
                let new_lam = sp_dot(&v, &y) / sp_dot(&v, &v);
                if (new_lam - lam).abs() <= 1e-13 * (1.0 + new_lam.abs()) && iter_i > 10 {
                    lam = new_lam;
                    break;
                }
                lam = new_lam;
                for i in 0..n {
                    v[i] = y[i] / norm;
                }
            }
            return (lam - alpha).max(0.0);
        }
        let m = n.min(60);
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next_u = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            ((state as f64) / (u64::MAX as f64)) - 0.5
        };
        let mut v0: Vec<f64> = (0..n).map(|_| next_u()).collect();
        let v0n = v0.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut v0 {
            *x /= v0n;
        }
        let mut basis: Vec<Vec<f64>> = vec![v0];
        let mut hm = vec![vec![0.0_f64; m]; m];
        let mut actual = m;
        for j in 0..m {
            let mut w = self.apply(&basis[j]);
            for i in 0..=j {
                let h = sp_dot(&basis[i], &w);
                hm[i][j] = h;
                for k in 0..n {
                    w[k] -= h * basis[i][k];
                }
            }
            let h_next = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if j + 1 < m {
                if h_next <= 1e-13 {
                    actual = j + 1;
                    break;
                }
                hm[j + 1][j] = h_next;
                for x in &mut w {
                    *x /= h_next;
                }
                basis.push(w);
            }
        }
        let h_sub: Vec<Vec<f64>> = hm.into_iter().take(actual).map(|r| r.into_iter().take(actual).collect()).collect();
        sp_general_eigenvalues(&h_sub)
            .into_iter()
            .map(|(re, im)| re.hypot(im))
            .fold(0.0_f64, f64::max)
    }
}

/// Exact log-determinant evaluator for `ln|det(I_n - alpha * W_S)|`.
enum SpLogDet<'a> {
    Eigs { eigs: Vec<(f64, f64)>, bounds: (f64, f64) },
    DenseLu { wop: &'a SpWOp, bounds: (f64, f64) },
}

impl<'a> SpLogDet<'a> {
    fn from_wop(wop: &'a SpWOp) -> Self {
        let n = wop.sub_rows.len();
        if n <= 2500 {
            if let Some(sym) = sp_try_diagonally_symmetrize(&wop.sub_rows) {
                let evs = sp_sym_eigenvalues(&sym);
                let eigs: Vec<(f64, f64)> = evs.into_iter().map(|e| (e, 0.0)).collect();
                let bounds = sp_bounds_from_eigs(&eigs);
                return SpLogDet::Eigs { eigs, bounds };
            }
        }
        if n <= 600 {
            let mut dense = vec![vec![0.0_f64; n]; n];
            for (i, row) in wop.sub_rows.iter().enumerate() {
                for &(j, w) in row {
                    dense[i][j] += w;
                }
            }
            let eigs = sp_general_eigenvalues(&dense);
            let bounds = sp_bounds_from_eigs(&eigs);
            return SpLogDet::Eigs { eigs, bounds };
        }
        let rho = wop.sub_spectral_radius().max(1e-12);
        SpLogDet::DenseLu { wop, bounds: (-0.999 / rho, 0.999 / rho) }
    }

    fn bounds(&self) -> (f64, f64) {
        match self {
            SpLogDet::Eigs { bounds, .. } => *bounds,
            SpLogDet::DenseLu { bounds, .. } => *bounds,
        }
    }

    fn logdet(&self, alpha: f64) -> Option<f64> {
        if alpha == 0.0 {
            return Some(0.0);
        }
        match self {
            SpLogDet::Eigs { eigs, .. } => {
                let mut s = 0.0_f64;
                for &(re, im) in eigs {
                    let dr = 1.0 - alpha * re;
                    let di = alpha * im;
                    let mag2 = dr * dr + di * di;
                    if !mag2.is_finite() || mag2 <= 1e-30 {
                        return None;
                    }
                    s += 0.5 * mag2.ln();
                }
                Some(s)
            }
            SpLogDet::DenseLu { wop, .. } => sp_lu_logdet_i_minus_a_w(&wop.sub_rows, alpha),
        }
    }
}

fn sp_bounds_from_eigs(eigs: &[(f64, f64)]) -> (f64, f64) {
    let rho_max = eigs
        .iter()
        .map(|&(re, im)| re.hypot(im))
        .fold(0.0_f64, f64::max)
        .max(1e-12);
    (-0.999 / rho_max, 0.999 / rho_max)
}

#[derive(Debug, Clone, Default)]
struct SpEstOpts {
    method: String,
    dvarlag: Vec<String>,
    errorlag: Vec<String>,
    ivarlag: Vec<(String, Vec<String>)>,
    noconstant: bool,
    force: bool,
    hetero: bool,
    impower: usize,
    robust: bool,
    sarpanel: bool,
    level: Option<f64>,
}

fn sp_parse_est_opts(opts: &str) -> Result<SpEstOpts, String> {
    let mut o = SpEstOpts { impower: 2, ..Default::default() };
    for tok in split_option_tokens(opts) {
        let low = tok.trim().to_ascii_lowercase();
        if low.is_empty() { continue; }
        if low == "gs2sls" { o.method = "gs2sls".to_string(); continue; }
        if low == "ml" { o.method = "ml".to_string(); continue; }
        if low == "fe" { o.method = "fe".to_string(); continue; }
        if low == "re" { o.method = "re".to_string(); continue; }
        if low == "noconstant" || low == "nocons" { o.noconstant = true; continue; }
        if low == "force" { o.force = true; continue; }
        if low == "heteroskedastic" || low == "het" { o.hetero = true; continue; }
        if low == "sarpanel" { o.sarpanel = true; continue; }
        if low == "robust" || low == "r" { o.robust = true; continue; }
        if let Some(inner) = parse_paren_option(&tok, &["dvarlag", "dv"]) {
            if inner.contains(':') {
                return Err(rc_err(198, "dvarlag() does not allow ':'"));
            }
            let parts = split_names(inner.trim());
            if parts.len() != 1 {
                return Err(rc_err(198, "dvarlag() requires a single matrix name"));
            }
            let nm = parts[0].clone();
            if o.dvarlag.iter().any(|x| x == &nm) {
                return Err(rc_err(198, format!("duplicate dvarlag({nm}) not allowed")));
            }
            o.dvarlag.push(nm);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["errorlag", "el"]) {
            if inner.contains(':') {
                return Err(rc_err(198, "errorlag() does not allow ':'"));
            }
            let parts = split_names(inner.trim());
            if parts.len() != 1 {
                return Err(rc_err(198, "errorlag() requires a single matrix name"));
            }
            let nm = parts[0].clone();
            if o.errorlag.iter().any(|x| x == &nm) {
                return Err(rc_err(198, format!("duplicate errorlag({nm}) not allowed")));
            }
            o.errorlag.push(nm);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["ivarlag", "il"]) {
            let (mat, vars) = inner.split_once(':').ok_or_else(|| rc_err(198, "ivarlag() requires matname: varlist"))?;
            let mat = mat.trim().to_string();
            if mat.is_empty() { return Err(rc_err(198, "ivarlag() requires a matrix name")); }
            let vs: Vec<String> = split_names(vars.trim());
            if vs.is_empty() { return Err(rc_err(198, "ivarlag() requires variables")); }
            o.ivarlag.push((mat, vs));
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["impower"]) {
            o.impower = inner.trim().parse::<usize>().map_err(|_| rc_err(198, "invalid impower()"))?.max(1);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
            let lv = inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid level()"))?;
            if !(10.0..=99.99).contains(&lv) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            o.level = Some(lv);
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
            let v = inner.trim().to_ascii_lowercase();
            if v == "robust" || v == "r" { o.robust = true; }
            else if v == "oim" || v == "observed" { o.robust = false; }
            else { return Err(rc_err(198, format!("vce({}) not allowed", inner.trim()))); }
            continue;
        }
        if matches!(low.as_str(), "noci" | "nopvalues" | "noomitted" | "vsquish" | "noemptycells" | "baselevels"
            | "allbaselevels" | "nofvlabel" | "nolstretch" | "nocnsreport" | "coeflegend" | "log" | "nolog"
            | "trace" | "gradient" | "showstep" | "hessian" | "showtolerance" | "nonrtolerance" | "difficult")
        {
            continue;
        }
        return Err(rc_err(198, format!("option {tok} not allowed")));
    }
    Ok(o)
}

#[derive(Debug, Clone)]
struct SpDesignCol {
    row_name: String,
    coef_name: String,
    group: Option<String>,
    vals: Vec<f64>,
    is_exog: bool,
}

fn sp_valid_num(v: Option<f64>) -> f64 {
    match v {
        Some(x) if x.is_finite() => x,
        _ => f64::NAN,
    }
}

fn sp_is_factor_token(tok: &str) -> bool {
    let t = tok.trim();
    if t.contains('#') || t.starts_with("i.") || t.starts_with("ib.") || t.starts_with("c.") || t.starts_with("o.") {
        return true;
    }
    t.starts_with("ib") && t.contains('.')
}

fn sp_expand_varlist_tokens(ds: &Dataset, raw_tokens: &[String]) -> Result<Vec<String>, String> {
    let mut out = Vec::with_capacity(raw_tokens.len());
    for raw in raw_tokens {
        let t = raw.trim();
        if t.is_empty() {
            continue;
        }
        if sp_is_factor_token(t) {
            out.push(t.to_string());
            continue;
        }
        if t == "_all" || t.contains('*') || t.contains('?') || t.contains('-') {
            let cols = parser::expand_varlist_columns(ds, t)?;
            if cols.is_empty() {
                return Err(rc_err(111, format!("variable {t} not found")));
            }
            for idx in cols {
                out.push(ds.variables[idx].name.clone());
            }
        } else {
            let idx = ds.column_index(t)?;
            out.push(ds.variables[idx].name.clone());
        }
    }
    Ok(out)
}

fn sp_expand_factor_part(ds: &Dataset, part: &str, mask: &[bool]) -> Result<Vec<(String, Vec<f64>)>, String> {
    let p = part.trim();
    if p.is_empty() { return Err(rc_err(198, "empty factor variable")); }
    let mut is_factor = false;
    let mut base: Option<f64> = None;
    let mut var = p.to_string();
    if let Some(rest) = p.strip_prefix("i.") {
        is_factor = true;
        var = rest.to_string();
    } else if let Some(rest) = p.strip_prefix("ib.") {
        is_factor = true;
        var = rest.to_string();
    } else if p.starts_with("ib") {
        if let Some(dot) = p.find('.') {
            let mid = &p[2..dot];
            if let Ok(b) = mid.parse::<f64>() { base = Some(b); }
            is_factor = true;
            var = p[dot + 1..].to_string();
        }
    } else if let Some(rest) = p.strip_prefix("c.") {
        var = rest.to_string();
    }
    if let Some(rest) = var.strip_prefix("o.") { var = rest.to_string(); }
    let col = ds.column_index(&var)?;
    let canon = ds.variables[col].name.clone();
    let vals: Vec<f64> = ds.rows.iter().map(|r| sp_valid_num(r[col].as_number())).collect();
    if !is_factor {
        return Ok(vec![(canon, vals)]);
    }
    let mut levels: Vec<f64> = Vec::new();
    for (r, &keep) in mask.iter().enumerate() {
        if !keep { continue; }
        let v = vals[r];
        if v.is_finite() && !levels.iter().any(|x| (*x - v).abs() == 0.0) {
            levels.push(v);
        }
    }
    if levels.is_empty() { return Err(rc_err(200, "no observations in factor variable")); }
    levels.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let base_val = base.unwrap_or(levels[0]);
    let mut out = Vec::new();
    for lv in levels {
        if (lv - base_val).abs() == 0.0 { continue; }
        let mut colv = Vec::with_capacity(vals.len());
        for &v in &vals {
            colv.push(if !v.is_finite() { f64::NAN } else if (v - lv).abs() == 0.0 { 1.0 } else { 0.0 });
        }
        out.push((format!("{}.{}", sp_fmt_num(lv), canon), colv));
    }
    Ok(out)
}

fn sp_expand_one_token(ds: &Dataset, tok: &str, mask: &[bool]) -> Result<Vec<(String, Vec<f64>)>, String> {
    let parts: Vec<&str> = tok.split('#').collect();
    if parts.len() == 1 {
        return sp_expand_factor_part(ds, parts[0], mask);
    }
    let mut acc: Vec<(String, Vec<f64>)> = vec![(String::new(), vec![1.0; ds.row_count()])];
    for part in parts {
        let opts = sp_expand_factor_part(ds, part, mask)?;
        let mut next = Vec::new();
        for (an, av) in &acc {
            for (bn, bv) in &opts {
                let mut vals = Vec::with_capacity(av.len());
                for i in 0..av.len() { vals.push(av[i] * bv[i]); }
                let nm = if an.is_empty() { bn.clone() } else { format!("{an}#{bn}") };
                next.push((nm, vals));
            }
        }
        acc = next;
    }
    Ok(acc)
}

fn sp_design_columns(ds: &Dataset, tokens: &[String], mask: &[bool], group: Option<&str>, is_exog: bool) -> Result<Vec<SpDesignCol>, String> {
    let mut expanded_tokens: Vec<String> = Vec::new();
    for tok in tokens {
        if tok.contains("##") {
            let chunks: Vec<String> = tok.split("##").map(|s| s.to_string()).collect();
            let m = chunks.len();
            for bits in 1usize..(1usize << m) {
                let mut chosen = Vec::new();
                for (j, ch) in chunks.iter().enumerate().take(m) {
                    if bits & (1 << j) != 0 { chosen.push(ch.clone()); }
                }
                expanded_tokens.push(chosen.join("#"));
            }
        } else {
            expanded_tokens.push(tok.clone());
        }
    }
    let mut out = Vec::new();
    for tok in expanded_tokens {
        let cols = sp_expand_one_token(ds, &tok, mask)?;
        for (row_name, vals) in cols {
            let coef_name = match group {
                Some(g) => format!("{g}:{row_name}"),
                None => row_name.clone(),
            };
            out.push(SpDesignCol {
                row_name,
                coef_name,
                group: group.map(|s| s.to_string()),
                vals,
                is_exog,
            });
        }
    }
    Ok(out)
}

fn sp_add_constant_col(mut cols: Vec<SpDesignCol>, nrows: usize) -> Vec<SpDesignCol> {
    cols.push(SpDesignCol {
        row_name: "_cons".to_string(),
        coef_name: "_cons".to_string(),
        group: None,
        vals: vec![1.0; nrows],
        is_exog: true,
    });
    cols
}

fn sp_orthonormal(cols: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = cols.first().map(|c| c.len()).unwrap_or(0);
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for col in cols {
        if col.len() != n { continue; }
        let mut v = col.clone();
        let orig_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !orig_norm.is_finite() || orig_norm <= 1e-12 { continue; }
        for q in &basis {
            let d: f64 = q.iter().zip(v.iter()).map(|(a, b)| a * b).sum();
            for i in 0..n { v[i] -= d * q[i]; }
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm.is_finite() && norm > 1e-9 * orig_norm.max(1.0) {
            for x in &mut v { *x /= norm; }
            basis.push(v);
        }
    }
    basis
}

struct SpTslsOut {
    beta: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    resid: Vec<f64>,
}

fn sp_active_col_indices(cols: &[Vec<f64>]) -> Vec<usize> {
    let n = cols.first().map(|c| c.len()).unwrap_or(0);
    let mut basis: Vec<Vec<f64>> = Vec::new();
    let mut active: Vec<usize> = Vec::new();
    for (idx, col) in cols.iter().enumerate() {
        if col.len() != n {
            continue;
        }
        let mut v = col.clone();
        let orig_norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if !orig_norm.is_finite() || orig_norm <= 1e-12 {
            continue;
        }
        for q in &basis {
            let d: f64 = q.iter().zip(v.iter()).map(|(a, b)| a * b).sum();
            for i in 0..n {
                v[i] -= d * q[i];
            }
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm.is_finite() && norm > 1e-10 * orig_norm.max(1.0) {
            for x in &mut v {
                *x /= norm;
            }
            basis.push(v);
            active.push(idx);
        }
    }
    active
}

fn sp_tsls(y: &[f64], x_cols: &[Vec<f64>], z_cols: &[Vec<f64>], robust: bool) -> Result<SpTslsOut, String> {
    let n = y.len();
    let k = x_cols.len();
    if k == 0 { return Err(rc_err(200, "no regressors")); }
    if z_cols.is_empty() { return Err(rc_err(200, "no instruments")); }
    let active = sp_active_col_indices(x_cols);
    let ka = active.len();
    if ka == 0 { return Err(rc_err(200, "no non-collinear regressors")); }
    let q = sp_orthonormal(z_cols);
    if q.len() < ka {
        return Err(rc_err(200, format!("insufficient instruments: {} independent instruments for {ka} regressors", q.len())));
    }
    let x_act: Vec<&Vec<f64>> = active.iter().map(|&i| &x_cols[i]).collect();
    let mut xhat_cols: Vec<Vec<f64>> = Vec::with_capacity(ka);
    for xc in &x_act {
        let mut v = vec![0.0; n];
        for qv in &q {
            let d: f64 = qv.iter().zip(xc.iter()).map(|(a, b)| a * b).sum();
            for i in 0..n { v[i] += d * qv[i]; }
        }
        xhat_cols.push(v);
    }
    let mut xtx = vec![vec![0.0; ka]; ka];
    let mut xty = vec![0.0; ka];
    for i in 0..n {
        for a in 0..ka {
            let xa = xhat_cols[a][i];
            if xa == 0.0 { continue; }
            xty[a] += xa * y[i];
            for b in 0..ka { xtx[a][b] += xa * xhat_cols[b][i]; }
        }
    }
    let inv = sp_inv(&xtx)?;
    let mut beta_a = vec![0.0; ka];
    for a in 0..ka {
        for b in 0..ka { beta_a[a] += inv[a][b] * xty[b]; }
    }
    let mut resid = vec![0.0; n];
    for i in 0..n {
        let mut pred = 0.0;
        for a in 0..ka { pred += x_act[a][i] * beta_a[a]; }
        resid[i] = y[i] - pred;
    }
    let vcov_a = if robust {
        let mut meat = vec![vec![0.0; ka]; ka];
        for i in 0..n {
            let e2 = resid[i] * resid[i];
            if e2 == 0.0 { continue; }
            for a in 0..ka {
                for b in 0..ka { meat[a][b] += e2 * xhat_cols[a][i] * xhat_cols[b][i]; }
            }
        }
        sp_mul(&sp_mul(&inv, &meat), &inv)
    } else {
        let s2: f64 = resid.iter().map(|e| e * e).sum::<f64>() / (n as f64);
        let mut v = vec![vec![0.0; ka]; ka];
        for a in 0..ka {
            for b in 0..ka { v[a][b] = s2 * inv[a][b]; }
        }
        v
    };
    let mut beta = vec![0.0; k];
    let mut vcov = vec![vec![0.0; k]; k];
    for (ai, &oi) in active.iter().enumerate() {
        beta[oi] = beta_a[ai];
        for (aj, &oj) in active.iter().enumerate() {
            vcov[oi][oj] = vcov_a[ai][aj];
        }
    }
    Ok(SpTslsOut { beta, vcov, resid })
}

fn sp_moments_two(u: &[f64], wop: &SpWOp, rho: f64) -> (f64, f64) {
    let n = u.len() as f64;
    let wu = wop.apply(u);
    let eps: Vec<f64> = (0..u.len()).map(|i| u[i] - rho * wu[i]).collect();
    let weps = wop.apply(&eps);
    let m1 = sp_dot(&eps, &weps) / n;
    let a2eps = wop.apply_a2(&eps);
    let m2 = sp_dot(&eps, &a2eps) / n;
    (m1, m2)
}

fn sp_opt_rho_two(u: &[f64], wop: &SpWOp, weight: Option<[f64; 3]>) -> (f64, usize) {
    let [p00, p01, p11] = weight.unwrap_or([1.0, 0.0, 1.0]);
    let rho_max = wop.sub_spectral_radius().max(1e-12);
    let r_lo = -0.999 / rho_max;
    let r_hi = 0.999 / rho_max;
    let obj = |rho: f64| -> f64 {
        let (m1, m2) = sp_moments_two(u, wop, rho);
        p00 * m1 * m1 + 2.0 * p01 * m1 * m2 + p11 * m2 * m2
    };
    let ngrid = 98usize;
    let step = (r_hi - r_lo) / (ngrid as f64);
    let mut best = 0.0_f64;
    let mut best_obj = f64::INFINITY;
    for gi in 0..=ngrid {
        let r = r_lo + (gi as f64) * step;
        let o = obj(r);
        if o < best_obj {
            best_obj = o;
            best = r;
        }
    }
    let mut lo = (best - step).max(r_lo);
    let mut hi = (best + step).min(r_hi);
    let phi = (5.0_f64.sqrt() - 1.0) / 2.0;
    let mut iters = 0usize;
    for _ in 0..60 {
        iters += 1;
        let c = hi - phi * (hi - lo);
        let d = lo + phi * (hi - lo);
        let fc = obj(c);
        let fd = obj(d);
        if fc < fd { hi = d; } else { lo = c; }
        if (hi - lo) <= 1e-11 * (1.0 + best.abs()) {
            break;
        }
    }
    (0.5 * (lo + hi), iters)
}

fn sp_rho_se_two(u: &[f64], wop: &SpWOp, rho: f64, weight: [f64; 3]) -> f64 {
    let n = u.len() as f64;
    let h = 1e-5;
    let (a1, a2) = sp_moments_two(u, wop, rho + h);
    let (b1, b2) = sp_moments_two(u, wop, rho - h);
    let d1 = (a1 - b1) / (2.0 * h);
    let d2 = (a2 - b2) / (2.0 * h);
    let [p00, p01, p11] = weight;
    let q = p00 * d1 * d1 + 2.0 * p01 * d1 * d2 + p11 * d2 * d2;
    if q > 1e-18 { (1.0 / (q * n)).sqrt() } else { f64::NAN }
}

/// Compute the trace terms for the GMM weighting matrix `Psi` on the
/// sample-restricted operator `wop.sub_rows`.
///
/// When `hetero == false`, returns unweighted `(tr(A1s^2), tr(A1s*A2s), tr(A2s^2))`
/// to be scaled by `sigma4 / (2 * n)`.
/// When `hetero == true`, returns the residual-weighted quadratic traces
/// `(sum A1s_ij^2 e_i^2 e_j^2, sum A1s_ij A2s_ij e_i^2 e_j^2, sum A2s_ij^2 e_i^2 e_j^2)`
/// to be scaled by `1 / (2 * n)`.
fn sp_weighted_traces(wop: &SpWOp, hetero: bool, eps: &[f64]) -> (f64, f64, f64) {
    let n = wop.sub_rows.len();
    let mut cols: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for (i, row) in wop.sub_rows.iter().enumerate() {
        for &(j, w) in row {
            if j < n {
                cols[j].push((i, w));
            }
        }
    }
    let cost: usize = cols.iter().map(|c| c.len() * c.len()).sum();
    if cost <= 8_000_000 && n <= 5000 {
        let mut bmat = vec![vec![0.0_f64; n]; n];
        for (i, row) in wop.sub_rows.iter().enumerate() {
            for &(j, w) in row {
                if j < n {
                    bmat[i][j] += w;
                    bmat[j][i] += w;
                }
            }
        }
        let mut a2 = vec![vec![0.0_f64; n]; n];
        for col in &cols {
            for &(i, wi) in col {
                for &(j, wj) in col {
                    a2[i][j] += wi * wj;
                }
            }
        }
        for (i, row) in a2.iter_mut().enumerate().take(n) {
            row[i] -= wop.sub_col_norm2[i];
        }
        if hetero {
            let e2: Vec<f64> = eps.iter().map(|&e| e * e).collect();
            let mut s11 = 0.0;
            let mut s12 = 0.0;
            let mut s22 = 0.0;
            for i in 0..n {
                let ei = e2[i];
                for j in 0..n {
                    let eij = ei * e2[j];
                    let bij = bmat[i][j];
                    if bij != 0.0 {
                        s11 += bij * bij * eij;
                    }
                    let aij = a2[i][j];
                    if aij != 0.0 {
                        s22 += 4.0 * aij * aij * eij;
                    }
                }
            }
            for (i, row) in wop.sub_rows.iter().enumerate() {
                let ei = e2[i];
                for &(j, w) in row {
                    if j < n {
                        s12 += 4.0 * w * a2[i][j] * ei * e2[j];
                    }
                }
            }
            (s11, s12, s22)
        } else {
            let mut tr11 = 0.0;
            for row in &bmat {
                for &v in row { tr11 += v * v; }
            }
            let mut tr12 = 0.0;
            for (i, row) in wop.sub_rows.iter().enumerate() {
                for &(j, w) in row {
                    if j < n { tr12 += 4.0 * w * a2[i][j]; }
                }
            }
            let mut tr22 = 0.0;
            for row in &a2 {
                for &v in row { tr22 += 4.0 * v * v; }
            }
            (tr11, tr12, tr22)
        }
    } else {
        // Hutchinson fallback for very dense/large matrices.
        let mut state: u64 = 0x1234_5678_9abc_def1;
        let mut rng = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; state };
        let nvec = 12usize;
        let mut s11 = 0.0;
        let mut s12 = 0.0;
        let mut s22 = 0.0;
        let scale: Vec<f64> = if hetero {
            eps.iter().map(|&e| e.abs()).collect()
        } else {
            vec![1.0; n]
        };
        for _ in 0..nvec {
            let v: Vec<f64> = (0..n).map(|_| if rng() & 1 == 0 { 1.0 } else { -1.0 }).collect();
            let sv: Vec<f64> = (0..n).map(|i| scale[i] * v[i]).collect();
            let a1sv = wop.apply_a1s(&sv);
            let a2sv = wop.apply_a2s(&sv);
            let w1: Vec<f64> = (0..n).map(|i| scale[i] * a1sv[i]).collect();
            let w2: Vec<f64> = (0..n).map(|i| scale[i] * a2sv[i]).collect();
            s11 += sp_dot(&w1, &w1);
            s12 += sp_dot(&w1, &w2);
            s22 += sp_dot(&w2, &w2);
        }
        (s11 / nvec as f64, s12 / nvec as f64, s22 / nvec as f64)
    }
}

struct SpGmmResult {
    beta: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    rho: f64,
    rho_se: f64,
    iterations: usize,
}

fn sp_fit_gs2sls(
    y: &[f64],
    x_cols: &[Vec<f64>],
    wy_cols: &[Vec<f64>],
    z_base: &[Vec<f64>],
    z_lag: &[Vec<f64>],
    err_w: Option<&SpWOp>,
    hetero: bool,
) -> Result<SpGmmResult, String> {
    let n = y.len();
    let mut xall: Vec<Vec<f64>> = Vec::new();
    xall.extend(x_cols.iter().cloned());
    xall.extend(wy_cols.iter().cloned());
    let mut z_all: Vec<Vec<f64>> = Vec::new();
    z_all.extend(z_base.iter().cloned());
    z_all.extend(z_lag.iter().cloned());
    let first = sp_tsls(y, &xall, &z_all, hetero)?;
    let mut rho = 0.0;
    let mut rho_se = 0.0;
    let mut iterations = 1usize;
    let mut beta = first.beta.clone();
    let mut vcov = first.vcov.clone();
    if let Some(wop) = err_w {
        let (rho0, it0) = sp_opt_rho_two(&first.resid, wop, None);
        let wy = wop.apply(y);
        let mut y_t = vec![0.0; n];
        for i in 0..n { y_t[i] = y[i] - rho0 * wy[i]; }
        let mut x2: Vec<Vec<f64>> = Vec::with_capacity(xall.len());
        for col in xall.iter() {
            let wc = wop.apply(col);
            x2.push((0..n).map(|i| col[i] - rho0 * wc[i]).collect());
        }
        let mut z2: Vec<Vec<f64>> = z_all.clone();
        for zc in &z_all {
            z2.push(wop.apply(zc));
        }
        let second = sp_tsls(&y_t, &x2, &z2, hetero)?;
        beta = second.beta.clone();
        vcov = second.vcov.clone();
        let mut raw_u = vec![0.0; n];
        for i in 0..n {
            let mut pred = 0.0;
            for (j, col) in xall.iter().enumerate() { pred += col[i] * beta[j]; }
            raw_u[i] = y[i] - pred;
        }
        let kk = x2.len();
        let nf = n as f64;
        let (tr11, tr12, tr22) = sp_weighted_traces(wop, hetero, &second.resid);
        let psi_scale = if hetero {
            1.0 / (2.0 * nf)
        } else {
            let sigma2: f64 = second.resid.iter().map(|e| e * e).sum::<f64>() / nf;
            sigma2 * sigma2 / (2.0 * nf)
        };
        let a1v = wop.apply_a1s(&second.resid);
        let a2v = wop.apply_a2s(&second.resid);
        let mut alpha1 = vec![0.0; kk];
        let mut alpha2 = vec![0.0; kk];
        for j in 0..kk {
            alpha1[j] = -sp_dot(&x2[j], &a1v) / nf;
            alpha2[j] = -sp_dot(&x2[j], &a2v) / nf;
        }
        // Vdd = n * second.vcov
        let vdd = |a: &[f64], b: &[f64]| -> f64 {
            let mut s = 0.0;
            for (i, &ai) in a.iter().enumerate().take(kk) {
                for (j, &bj) in b.iter().enumerate().take(kk) {
                    s += ai * second.vcov[i][j] * bj;
                }
            }
            s * nf
        };
        let a1va1 = vdd(&alpha1, &alpha1);
        let a1va2 = vdd(&alpha1, &alpha2);
        let a2va2 = vdd(&alpha2, &alpha2);
        let p00 = psi_scale * tr11 + a1va1;
        let p01 = psi_scale * tr12 + a1va2;
        let p11 = psi_scale * tr22 + a2va2;
        let det = p00 * p11 - p01 * p01;
        if det.abs() > 1e-18 {
            let w00 = p11 / det;
            let w01 = -p01 / det;
            let w11 = p00 / det;
            let weight = [w00, w01, w11];
            let (r, it1) = sp_opt_rho_two(&raw_u, wop, Some(weight));
            rho = r;
            iterations = it0 + it1;
            rho_se = sp_rho_se_two(&raw_u, wop, rho, weight);
        } else {
            let (r, it1) = sp_opt_rho_two(&raw_u, wop, None);
            rho = r;
            iterations = it0 + it1;
            rho_se = f64::NAN;
        }
    }
    Ok(SpGmmResult { beta, vcov, rho, rho_se, iterations })
}

#[allow(dead_code)]
struct SpMlResult {
    beta: Vec<f64>,
    vcov: Vec<Vec<f64>>,
    lambda: f64,
    rho: f64,
    sigma2: f64,
    loglik: f64,
    iterations: usize,
    beta_x: Vec<f64>,
    beta_wy: f64,
    sigma2_se: f64,
}

fn sp_fit_ml(
    y: &[f64],
    x_cols: &[Vec<f64>],
    wy_col: Option<&Vec<f64>>,
    dv_op: Option<&SpWOp>,
    err_op: Option<&SpWOp>,
) -> Result<SpMlResult, String> {
    let n = y.len();
    let nf = n as f64;
    let kx = x_cols.len();
    if kx == 0 { return Err(rc_err(200, "no regressors")); }
    let active_x = sp_active_col_indices(x_cols);
    let ka = active_x.len();
    if ka == 0 { return Err(rc_err(200, "no non-collinear regressors")); }
    let x_mat: Vec<Vec<f64>> = active_x.iter().map(|&i| x_cols[i].clone()).collect();
    let wy = wy_col.cloned().unwrap_or_else(|| vec![0.0; n]);
    let has_dv = wy_col.is_some() && dv_op.is_some();
    let has_err = err_op.is_some();
    let dv_ld = if has_dv { Some(SpLogDet::from_wop(dv_op.unwrap())) } else { None };
    let err_ld = if has_err { Some(SpLogDet::from_wop(err_op.unwrap())) } else { None };
    let (dv_lo, dv_hi) = dv_ld.as_ref().map(|ld| ld.bounds()).unwrap_or((-0.999, 0.999));
    let (err_lo, err_hi) = err_ld.as_ref().map(|ld| ld.bounds()).unwrap_or((-0.999, 0.999));
    let we_y = if has_err { err_op.unwrap().apply(y) } else { vec![0.0; n] };
    let we_wy = if has_err && has_dv { err_op.unwrap().apply(&wy) } else { vec![0.0; n] };
    let we_x: Vec<Vec<f64>> = if has_err {
        x_mat.iter().map(|c| err_op.unwrap().apply(c)).collect()
    } else {
        vec![Vec::new(); ka]
    };

    let eval_profile = |lambda: f64, rho: f64| -> Option<(f64, Vec<f64>, f64)> {
        let ld = (if let Some(ref d) = dv_ld { d.logdet(lambda)? } else { 0.0 })
            + (if let Some(ref e) = err_ld { e.logdet(rho)? } else { 0.0 });
        let mut xt: Vec<Vec<f64>> = Vec::with_capacity(ka);
        for j in 0..ka {
            let mut c = Vec::with_capacity(n);
            for i in 0..n {
                c.push(if has_err { x_mat[j][i] - rho * we_x[j][i] } else { x_mat[j][i] });
            }
            xt.push(c);
        }
        let mut yt = vec![0.0; n];
        for i in 0..n {
            let mut v = y[i];
            if has_dv { v -= lambda * wy[i]; }
            if has_err {
                v -= rho * we_y[i];
                if has_dv { v += lambda * rho * we_wy[i]; }
            }
            yt[i] = v;
        }
        let mut xtx = vec![vec![0.0; ka]; ka];
        let mut xty = vec![0.0; ka];
        for i in 0..n {
            for a in 0..ka {
                let xa = xt[a][i];
                if xa == 0.0 { continue; }
                xty[a] += xa * yt[i];
                for b in 0..ka { xtx[a][b] += xa * xt[b][i]; }
            }
        }
        let inv = sp_inv(&xtx).ok()?;
        let mut beta = vec![0.0; ka];
        for a in 0..ka {
            for b in 0..ka { beta[a] += inv[a][b] * xty[b]; }
        }
        let mut rss = 0.0;
        for i in 0..n {
            let mut pred = 0.0;
            for j in 0..ka { pred += xt[j][i] * beta[j]; }
            let e = yt[i] - pred;
            rss += e * e;
        }
        if !rss.is_finite() || rss <= 0.0 { return None; }
        let sigma2 = rss / nf;
        let ll = -0.5 * nf * ((2.0 * std::f64::consts::PI).ln() + 1.0 + sigma2.ln()) + ld;
        Some((ll, beta, sigma2))
    };

    let mut lambda = 0.0_f64;
    let mut rho = 0.0_f64;
    let mut best_ll = f64::NEG_INFINITY;
    let ngrid = 18usize;
    let dv_grid: Vec<f64> = if has_dv {
        let margin = 0.02 * (dv_hi - dv_lo);
        let g_lo = dv_lo + margin;
        let g_hi = dv_hi - margin;
        let s = (g_hi - g_lo) / (ngrid as f64);
        (0..=ngrid).map(|k| g_lo + (k as f64) * s).collect()
    } else {
        vec![0.0]
    };
    let err_grid: Vec<f64> = if has_err {
        let margin = 0.02 * (err_hi - err_lo);
        let g_lo = err_lo + margin;
        let g_hi = err_hi - margin;
        let s = (g_hi - g_lo) / (ngrid as f64);
        (0..=ngrid).map(|k| g_lo + (k as f64) * s).collect()
    } else {
        vec![0.0]
    };
    for &ld in &dv_grid {
        for &rd in &err_grid {
            if let Some((ll, _, _)) = eval_profile(ld, rd) {
                if ll > best_ll {
                    best_ll = ll;
                    lambda = ld;
                    rho = rd;
                }
            }
        }
    }
    if !best_ll.is_finite() {
        return Err(rc_err(200, "could not evaluate likelihood"));
    }

    let mut iters = 0usize;
    let mut step_dv = if has_dv { (dv_hi - dv_lo) / (2.0 * ngrid as f64) } else { 0.0 };
    let mut step_err = if has_err { (err_hi - err_lo) / (2.0 * ngrid as f64) } else { 0.0 };
    let dirs: &[(f64, f64)] = &[
        (-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0),
        (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0), (1.0, 1.0),
    ];
    // Brief coarse compass phase before damped Newton polish.
    while ((has_dv && step_dv >= 0.01) || (has_err && step_err >= 0.01)) && iters < 20 {
        iters += 1;
        let mut improved = false;
        for &(dl, dr) in dirs {
            if (!has_dv && dl != 0.0) || (!has_err && dr != 0.0) {
                continue;
            }
            let cl = lambda + dl * step_dv;
            let cr = rho + dr * step_err;
            if has_dv && (cl <= dv_lo || cl >= dv_hi) { continue; }
            if has_err && (cr <= err_lo || cr >= err_hi) { continue; }
            if let Some((ll, _, _)) = eval_profile(cl, cr) {
                if ll > best_ll + 1e-13 * (1.0 + best_ll.abs()) {
                    best_ll = ll;
                    lambda = cl;
                    rho = cr;
                    improved = true;
                }
            }
        }
        if !improved {
            step_dv *= 0.5;
            step_err *= 0.5;
        }
    }
    // Damped Newton-Raphson polish on the concentrated log likelihood.
    if has_dv && has_err {
        for _ in 0..60 {
            iters += 1;
            let hl = (1e-4 * (1.0 + lambda.abs()))
                .min(0.25 * (lambda - dv_lo).max(1e-10))
                .min(0.25 * (dv_hi - lambda).max(1e-10));
            let hr = (1e-4 * (1.0 + rho.abs()))
                .min(0.25 * (rho - err_lo).max(1e-10))
                .min(0.25 * (err_hi - rho).max(1e-10));
            let Some((f0, _, _)) = eval_profile(lambda, rho) else { break; };
            let (Some((fpl, _, _)), Some((fml, _, _))) = (eval_profile(lambda + hl, rho), eval_profile(lambda - hl, rho)) else { break; };
            let (Some((fpr, _, _)), Some((fmr, _, _))) = (eval_profile(lambda, rho + hr), eval_profile(lambda, rho - hr)) else { break; };
            let (Some((fpp, _, _)), Some((fpm, _, _)), Some((fmp, _, _)), Some((fmm, _, _))) = (
                eval_profile(lambda + hl, rho + hr),
                eval_profile(lambda + hl, rho - hr),
                eval_profile(lambda - hl, rho + hr),
                eval_profile(lambda - hl, rho - hr),
            ) else { break; };
            let g0 = (fpl - fml) / (2.0 * hl);
            let g1 = (fpr - fmr) / (2.0 * hr);
            if g0.hypot(g1) < 1e-8 {
                break;
            }
            let h00 = (fpl - 2.0 * f0 + fml) / (hl * hl);
            let h11 = (fpr - 2.0 * f0 + fmr) / (hr * hr);
            let h01 = (fpp - fpm - fmp + fmm) / (4.0 * hl * hr);
            let (mut d0, mut d1) = (0.0_f64, 0.0_f64);
            let mut solved = false;
            for &mu in &[0.0_f64, 1e-6, 1e-4, 1e-2, 1.0, 100.0] {
                let a00 = -h00 + mu;
                let a11 = -h11 + mu;
                let a01 = -h01;
                let det = a00 * a11 - a01 * a01;
                if a00 > 1e-12 && det > 1e-18 {
                    let s0 = (a11 * g0 - a01 * g1) / det;
                    let s1 = (-a01 * g0 + a00 * g1) / det;
                    if s0.is_finite() && s1.is_finite() && (s0 * g0 + s1 * g1) > 0.0 {
                        d0 = s0;
                        d1 = s1;
                        solved = true;
                        break;
                    }
                }
            }
            if !solved {
                let gn = g0.hypot(g1).max(1.0);
                d0 = 1e-2 * g0 / gn;
                d1 = 1e-2 * g1 / gn;
            }
            let mut scale = 1.0_f64;
            let mut accepted = false;
            for _ in 0..30 {
                let cl = lambda + scale * d0;
                let cr = rho + scale * d1;
                if cl > dv_lo && cl < dv_hi && cr > err_lo && cr < err_hi {
                    if let Some((ll, _, _)) = eval_profile(cl, cr) {
                        if ll > best_ll + 1e-14 * (1.0 + best_ll.abs()) {
                            best_ll = ll;
                            lambda = cl;
                            rho = cr;
                            accepted = true;
                            break;
                        }
                    }
                }
                scale *= 0.5;
            }
            if !accepted || (scale * d0).hypot(scale * d1) < 1e-10 {
                break;
            }
        }
    } else if has_dv || has_err {
        let mut p = if has_dv { lambda } else { rho };
        let (p_lo, p_hi) = if has_dv { (dv_lo, dv_hi) } else { (err_lo, err_hi) };
        let eval_1d = |x: f64| if has_dv { eval_profile(x, 0.0) } else { eval_profile(0.0, x) };
        for _ in 0..60 {
            iters += 1;
            let h = (1e-4 * (1.0 + p.abs()))
                .min(0.25 * (p - p_lo).max(1e-10))
                .min(0.25 * (p_hi - p).max(1e-10));
            let (Some((f0, _, _)), Some((fp, _, _)), Some((fm, _, _))) =
                (eval_1d(p), eval_1d(p + h), eval_1d(p - h))
            else {
                break;
            };
            let g = (fp - fm) / (2.0 * h);
            if g.abs() < 1e-8 {
                break;
            }
            let hess = (fp - 2.0 * f0 + fm) / (h * h);
            let d = if hess < -1e-12 { -g / hess } else { g.signum() * 1e-3 };
            let mut scale = 1.0_f64;
            let mut accepted = false;
            for _ in 0..30 {
                let cand = p + scale * d;
                if cand > p_lo && cand < p_hi {
                    if let Some((ll, _, _)) = eval_1d(cand) {
                        if ll > best_ll + 1e-14 * (1.0 + best_ll.abs()) {
                            best_ll = ll;
                            p = cand;
                            accepted = true;
                            break;
                        }
                    }
                }
                scale *= 0.5;
            }
            if !accepted || (scale * d).abs() < 1e-10 {
                break;
            }
        }
        if has_dv { lambda = p; } else { rho = p; }
    }
    let (ll, beta_xa, sigma2) = eval_profile(lambda, rho)
        .ok_or_else(|| rc_err(200, "could not evaluate likelihood at optimum"))?;

    let mut beta_x = vec![0.0_f64; kx];
    for (ai, &oi) in active_x.iter().enumerate() {
        beta_x[oi] = beta_xa[ai];
    }
    let beta_wy = if has_dv { lambda } else { 0.0 };

    // Full parameter vector on active columns: [beta_x_active, (lambda), (rho), sigma2].
    let npa = ka + usize::from(has_dv) + usize::from(has_err) + 1;
    let np_full = kx + usize::from(has_dv) + usize::from(has_err) + 1;
    let log_sigma2 = sigma2.ln();
    let full_ll = |theta: &[f64]| -> f64 {
        let mut idx = 0usize;
        let bx = &theta[..ka];
        idx += ka;
        let lm = if has_dv { let x = theta[idx]; idx += 1; x } else { 0.0 };
        let rh = if has_err { let x = theta[idx]; idx += 1; x } else { 0.0 };
        let ls2 = theta[idx];
        let s2 = ls2.exp();
        if !s2.is_finite() || s2 <= 0.0 { return f64::NEG_INFINITY; }
        let ld = (if let Some(ref d) = dv_ld {
            match d.logdet(lm) { Some(v) => v, None => return f64::NEG_INFINITY }
        } else { 0.0 }) + (if let Some(ref e) = err_ld {
            match e.logdet(rh) { Some(v) => v, None => return f64::NEG_INFINITY }
        } else { 0.0 });
        let we_base = if has_err {
            let mut v = vec![0.0; n];
            for i in 0..n {
                let mut val = we_y[i];
                if has_dv { val -= lm * we_wy[i]; }
                for j in 0..ka { val -= bx[j] * we_x[j][i]; }
                v[i] = val;
            }
            Some(v)
        } else { None };
        let mut rss = 0.0;
        for i in 0..n {
            let mut v = y[i] - lm * wy[i];
            for j in 0..ka { v -= bx[j] * x_mat[j][i]; }
            if let Some(ref wb) = we_base { v -= rh * wb[i]; }
            rss += v * v;
        }
        -0.5 * nf * ((2.0 * std::f64::consts::PI).ln() + ls2) - 0.5 * rss / s2 + ld
    };
    let mut theta0 = beta_xa.clone();
    if has_dv { theta0.push(lambda); }
    if has_err { theta0.push(rho); }
    theta0.push(log_sigma2);
    let hstep = 1e-4_f64;
    let mut hess = vec![vec![0.0; npa]; npa];
    let f0 = full_ll(&theta0);
    for a in 0..npa {
        let h = hstep * (1.0 + theta0[a].abs());
        let mut tp = theta0.clone(); tp[a] += h;
        let mut tm = theta0.clone(); tm[a] -= h;
        hess[a][a] = (full_ll(&tp) - 2.0 * f0 + full_ll(&tm)) / (h * h);
        for b in (a + 1)..npa {
            let hb = hstep * (1.0 + theta0[b].abs());
            let mut tpp = theta0.clone(); tpp[a] += h; tpp[b] += hb;
            let mut tpm = theta0.clone(); tpm[a] += h; tpm[b] -= hb;
            let mut tmp = theta0.clone(); tmp[a] -= h; tmp[b] += hb;
            let mut tmm = theta0.clone(); tmm[a] -= h; tmm[b] -= hb;
            let v = (full_ll(&tpp) - full_ll(&tpm) - full_ll(&tmp) + full_ll(&tmm)) / (4.0 * h * hb);
            hess[a][b] = v;
            hess[b][a] = v;
        }
    }
    let mut imat = vec![vec![0.0; npa]; npa];
    for a in 0..npa {
        for b in 0..npa { imat[a][b] = -hess[a][b]; }
    }
    let vtheta = sp_inv(&imat).unwrap_or_else(|_| vec![vec![0.0; npa]; npa]);
    // Delta method: d(sigma2)/d(ln sigma2) = sigma2.
    let last_a = npa - 1;
    let mut vparam = vtheta;
    for row in vparam.iter_mut().take(npa) {
        row[last_a] *= sigma2;
    }
    for val in vparam[last_a].iter_mut().take(npa) {
        *val *= sigma2;
    }
    let sigma2_se = if vparam[last_a][last_a].is_finite() && vparam[last_a][last_a] > 0.0 {
        vparam[last_a][last_a].sqrt()
    } else {
        f64::NAN
    };

    // Map active indices back to full indices [0..np_full].
    let mut full_idx: Vec<usize> = active_x.clone();
    let mut cur_f = kx;
    if has_dv { full_idx.push(cur_f); cur_f += 1; }
    if has_err { full_idx.push(cur_f); cur_f += 1; }
    full_idx.push(cur_f); // sigma2

    let mut beta_all = beta_x.clone();
    if has_dv { beta_all.push(beta_wy); }
    if has_err { beta_all.push(rho); }
    beta_all.push(sigma2);

    let mut vcov = vec![vec![0.0_f64; np_full]; np_full];
    for (ai, &oi) in full_idx.iter().enumerate() {
        for (aj, &oj) in full_idx.iter().enumerate() {
            vcov[oi][oj] = vparam[ai][aj];
        }
    }

    Ok(SpMlResult {
        beta: beta_all,
        vcov,
        lambda,
        rho,
        sigma2,
        loglik: ll,
        iterations: iters,
        beta_x,
        beta_wy,
        sigma2_se,
    })
}

struct SpCrossDesign {
    sample_rows: Vec<usize>,
    y: Vec<f64>,
    x_cols: Vec<SpDesignCol>,
    wy_cols: Vec<SpDesignCol>,
    z_base: Vec<Vec<f64>>,
    z_lag: Vec<Vec<f64>>,
    err_op: Option<SpWOp>,
    dv_ops: Vec<SpWOp>,
}

impl Interpreter {
    #[allow(clippy::too_many_arguments)]
    fn sp_build_cross_design(
        &self,
        ds: &Dataset,
        selected: &[bool],
        depvar: &str,
        exog_tokens: &[String],
        endog_tokens: &[String],
        iv_tokens: &[String],
        opts: &SpEstOpts,
    ) -> Result<SpCrossDesign, String> {
        let rowcount = ds.row_count();
        let mut main_cols = sp_design_columns(ds, exog_tokens, selected, None, true)?;
        let endog_cols = sp_design_columns(ds, endog_tokens, selected, None, false)?;
        main_cols.extend(endog_cols);
        if !opts.noconstant {
            main_cols = sp_add_constant_col(main_cols, rowcount);
        }
        let mut iv_tokens_exp = iv_tokens.to_vec();
        let iv_cols = sp_design_columns(ds, &iv_tokens_exp, selected, None, true)?;
        let _ = &mut iv_tokens_exp;
        // Reject endogenous covariates in ivarlag() (Stata [SP] spivregress).
        if !endog_tokens.is_empty() && !opts.ivarlag.is_empty() {
            let extract_var_cols = |tok: &str| -> Vec<usize> {
                let mut cols = Vec::new();
                for part in tok.split("##").flat_map(|s| s.split('#')) {
                    let mut v = part.trim();
                    if let Some(r) = v.strip_prefix("i.").or_else(|| v.strip_prefix("ib.")).or_else(|| v.strip_prefix("c.")) {
                        v = r;
                    } else if v.starts_with("ib") {
                        if let Some(dot) = v.find('.') {
                            v = &v[dot + 1..];
                        }
                    }
                    if let Some(r) = v.strip_prefix("o.") {
                        v = r;
                    }
                    if let Ok(c) = ds.column_index(v) {
                        cols.push(c);
                    }
                }
                cols
            };
            let mut endog_var_cols: HashSet<usize> = HashSet::new();
            for et in endog_tokens {
                for c in extract_var_cols(et) {
                    endog_var_cols.insert(c);
                }
            }
            for (_, vars) in &opts.ivarlag {
                for v in vars {
                    if extract_var_cols(v).iter().any(|c| endog_var_cols.contains(c)) {
                        return Err(rc_err(198, format!("endogenous variable {v} not allowed in ivarlag()")));
                    }
                }
            }
        }
        let mut ivlag_full: Vec<SpDesignCol> = Vec::new();
        let mut seen_ivlag: HashSet<String> = HashSet::new();
        for (mat, vars) in &opts.ivarlag {
            let cols = sp_design_columns(ds, vars, selected, Some(mat), true)?;
            for col in cols {
                if seen_ivlag.insert(col.coef_name.clone()) {
                    ivlag_full.push(col);
                }
            }
        }
        let mut mask = selected.to_vec();
        let ycol = ds.column_index(depvar)?;
        for (r, m) in mask.iter_mut().enumerate().take(rowcount) {
            if !*m { continue; }
            if !ds.rows[r][ycol].as_number().map(|v| v.is_finite()).unwrap_or(false) {
                *m = false;
            }
        }
        let all_raw_cols = main_cols.iter().chain(ivlag_full.iter()).chain(iv_cols.iter());
        for col in all_raw_cols {
            for (r, m) in mask.iter_mut().enumerate().take(rowcount) {
                if *m && !col.vals[r].is_finite() { *m = false; }
            }
        }
        let idcol = ds.column_index(&sp_id_var(ds))?;
        for (r, m) in mask.iter_mut().enumerate().take(rowcount) {
            if *m && !ds.rows[r][idcol].as_number().map(|v| v.is_finite()).unwrap_or(false) {
                *m = false;
            }
        }
        let sample_rows: Vec<usize> = (0..rowcount).filter(|&r| mask[r]).collect();
        if sample_rows.is_empty() { return Err(rc_err(200, "no observations")); }
        let row_ids: Vec<f64> = sample_rows.iter().map(|&r| ds.rows[r][idcol].as_number().unwrap_or(f64::NAN)).collect();
        {
            let mut seen_ids: HashSet<u64> = HashSet::with_capacity(row_ids.len());
            for &id in &row_ids {
                if !id.is_finite() {
                    return Err(rc_err(459, "missing spatial-unit ID"));
                }
                if !seen_ids.insert(id.to_bits()) {
                    return Err(rc_err(459, "spatial-unit ID does not uniquely identify observations"));
                }
            }
        }
        let row_groups = vec![0usize; sample_rows.len()];
        let mut matrix_order: Vec<String> = Vec::new();
        for m in opts.dvarlag.iter().chain(opts.errorlag.iter()).chain(opts.ivarlag.iter().map(|(m, _)| m)) {
            if !matrix_order.iter().any(|x| x == m) { matrix_order.push(m.clone()); }
        }
        let mut ops: HashMap<String, SpWOp> = HashMap::new();
        for m in &matrix_order {
            let sm = self.spatial.mats.get(m).ok_or_else(|| rc_err(111, format!("weighting matrix {m} not found")))?;
            let op = SpWOp::build(sm, &row_ids, &row_groups, opts.force)?;
            ops.insert(m.clone(), op);
        }
        let y: Vec<f64> = sample_rows.iter().map(|&r| ds.rows[r][ycol].as_number().unwrap_or(f64::NAN)).collect();
        let slice_col = |c: &SpDesignCol| -> SpDesignCol {
            let mut cc = c.clone();
            cc.vals = sample_rows.iter().map(|&r| c.vals[r]).collect();
            cc
        };
        let mut main_sample: Vec<SpDesignCol> = main_cols.iter().map(&slice_col).collect();
        let mut ivlag_sample: Vec<SpDesignCol> = Vec::new();
        for col in ivlag_full {
            let sliced = slice_col(&col);
            let op = ops.get(col.group.as_deref().unwrap_or("")).ok_or_else(|| rc_err(111, "weighting matrix not found"))?;
            let lag = op.apply(&sliced.vals);
            ivlag_sample.push(SpDesignCol { vals: lag, ..sliced });
        }
        main_sample.extend(ivlag_sample);
        let mut wy_cols = Vec::new();
        let mut dv_ops = Vec::new();
        for m in &opts.dvarlag {
            let op = ops.get(m).unwrap().clone();
            let lag = op.apply(&y);
            wy_cols.push(SpDesignCol {
                row_name: depvar.to_string(),
                coef_name: format!("{m}:{depvar}"),
                group: Some(m.clone()),
                vals: lag,
                is_exog: false,
            });
            dv_ops.push(op);
        }
        // Base instruments: all exogenous regressors (including constant and ivarlag() terms) + excluded IV.
        let mut z_base_design: Vec<SpDesignCol> = Vec::new();
        for c in &main_sample {
            if c.is_exog { z_base_design.push(c.clone()); }
        }
        for c in &iv_cols { z_base_design.push(slice_col(c)); }
        let mut z_base: Vec<Vec<f64>> = Vec::new();
        for c in &z_base_design {
            let is_const = c.row_name == "_cons" || c.vals.iter().all(|v| (*v - 1.0).abs() < 1e-12);
            if !is_const { z_base.push(c.vals.clone()); }
        }
        // Also include the constant as an instrument if present.
        if let Some(c) = z_base_design.iter().find(|c| c.row_name == "_cons") {
            z_base.insert(0, c.vals.clone());
        }
        let mut z_lag: Vec<Vec<f64>> = Vec::new();
        for m in &opts.dvarlag {
            let op = ops.get(m).unwrap();
            let mut cur: Vec<Vec<f64>> = z_base.clone();
            for _ in 0..opts.impower {
                let mut next = Vec::with_capacity(cur.len());
                for col in &cur { next.push(op.apply(col)); }
                for col in &next { z_lag.push(col.clone()); }
                cur = next;
            }
        }
        let err_op = if let Some(m) = opts.errorlag.first() {
            let sm = self.spatial.mats.get(m).ok_or_else(|| rc_err(111, format!("weighting matrix {m} not found")))?;
            Some(SpWOp::build(sm, &row_ids, &row_groups, opts.force)?)
        } else { None };
        Ok(SpCrossDesign { sample_rows, y, x_cols: main_sample, wy_cols, z_base, z_lag, err_op, dv_ops })
    }

}

fn sp_corr_r2(y: &[f64], yhat: &[f64]) -> f64 {
    let n = y.len() as f64;
    if n <= 1.0 { return f64::NAN; }
    let ym = y.iter().sum::<f64>() / n;
    let hm = yhat.iter().sum::<f64>() / n;
    let mut cov = 0.0;
    let mut vy = 0.0;
    let mut vh = 0.0;
    for i in 0..y.len() {
        let a = y[i] - ym;
        let b = yhat[i] - hm;
        cov += a * b;
        vy += a * a;
        vh += b * b;
    }
    if vy <= 0.0 || vh <= 0.0 { f64::NAN } else { (cov * cov) / (vy * vh) }
}

fn sp_solve_reduced_form(xb: &[f64], ops: &[SpWOp], lambdas: &[f64]) -> Vec<f64> {
    let n = xb.len();
    let mut yhat = xb.to_vec();
    if ops.is_empty() { return yhat; }
    let xb_norm = xb.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let mut converged = false;
    for _ in 0..400 {
        let mut next = xb.to_vec();
        for (k, op) in ops.iter().enumerate() {
            let lam = lambdas.get(k).copied().unwrap_or(0.0);
            if lam == 0.0 { continue; }
            let w = op.apply(&yhat);
            for i in 0..n { next[i] += lam * w[i]; }
        }
        let diff = next.iter().zip(yhat.iter()).map(|(a, b)| (a - b).abs()).fold(0.0_f64, f64::max);
        yhat = next;
        if diff < 1e-12 {
            converged = true;
            break;
        }
        if !diff.is_finite() || diff > 1e12 * xb_norm.max(1.0) {
            break;
        }
    }
    if converged {
        return yhat;
    }
    sp_lu_solve_i_minus_comb(ops, lambdas, xb).unwrap_or_else(|| vec![f64::NAN; n])
}

#[allow(dead_code)]
struct SpEmit {
    title: String,
    estimator_line: String,
    display_rows: Vec<(Option<String>, String, usize)>,
    main_indices: Vec<usize>,
    spatial_indices: Vec<usize>,
    y: Vec<f64>,
    r2_p: f64,
    opts: SpEstOpts,
    cmdline: String,
    estimator: String,
    loglik: Option<f64>,
    iterations: usize,
    n_obs: usize,
}

fn sp_parse_replay_opts(opts: &str) -> Result<Option<f64>, String> {
    let mut level: Option<f64> = None;
    for tok in split_option_tokens(opts) {
        let low = tok.trim().to_ascii_lowercase();
        if low.is_empty() {
            continue;
        }
        if let Some(inner) = parse_paren_option(&tok, &["level", "l"]) {
            let lv = inner.trim().parse::<f64>().map_err(|_| rc_err(198, "invalid level()"))?;
            if !(10.0..=99.99).contains(&lv) {
                return Err(rc_err(198, "level() must be between 10 and 99.99"));
            }
            level = Some(lv);
            continue;
        }
        if matches!(
            low.as_str(),
            "noci"
                | "nopvalues"
                | "noomitted"
                | "vsquish"
                | "noemptycells"
                | "baselevels"
                | "allbaselevels"
                | "nofvlabel"
                | "nolstretch"
                | "nocnsreport"
                | "coeflegend"
        ) {
            continue;
        }
        return Err(rc_err(198, format!("option {tok} not allowed")));
    }
    Ok(level)
}

fn sp_build_r_table(model: &SpatialModel, level: f64) -> StataMatrix {
    let k = model.coefs.len();
    let crit = if (level - 95.0).abs() < 1e-9 {
        1.959963984540054
    } else {
        let alpha = 1.0 - level / 100.0;
        crate::regression::normal_inv_cdf(1.0 - alpha / 2.0)
    };
    let mut rt = StataMatrix::filled(9, k, f64::NAN);
    rt.row_names = ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    rt.col_names = model.coef_names.clone();
    for j in 0..k {
        let b = model.coefs[j];
        let se = model.ses[j];
        let z = if se.is_finite() && se > 0.0 { b / se } else { f64::NAN };
        let pv = if z.is_finite() {
            2.0 * (1.0 - crate::regression::normal_cdf(z.abs()))
        } else {
            f64::NAN
        };
        rt.data[j] = b;
        rt.data[k + j] = se;
        rt.data[2 * k + j] = z;
        rt.data[3 * k + j] = pv;
        rt.data[4 * k + j] = b - crit * se;
        rt.data[5 * k + j] = b + crit * se;
        rt.data[6 * k + j] = f64::NAN;
        rt.data[7 * k + j] = crit;
        rt.data[8 * k + j] = 0.0;
    }
    rt
}

impl Interpreter {
    fn sp_emit_model(&mut self, model: SpatialModel, info: SpEmit) -> Result<(), String> {
        let k = model.coefs.len();
        let level = info.opts.level.unwrap_or(95.0);
        // Wald tests.
        let wald = |idxs: &[usize], vcov: &[Vec<f64>], coefs: &[f64]| -> Option<(f64, f64)> {
            let m = idxs.len();
            if m == 0 { return Some((0.0, 1.0)); }
            let mut v = vec![vec![0.0; m]; m];
            let mut b = vec![0.0; m];
            for (a, &ia) in idxs.iter().enumerate() {
                b[a] = coefs[ia];
                for (bb, &ib) in idxs.iter().enumerate() { v[a][bb] = vcov[ia][ib]; }
            }
            let inv = sp_inv(&v).ok()?;
            let mut q = 0.0;
            for a in 0..m {
                for bb in 0..m { q += b[a] * inv[a][bb] * b[bb]; }
            }
            let p = crate::regression::chi2_sf(q, m as f64);
            Some((q, p))
        };
        let (chi2, p) = wald(&info.main_indices, &model.vcov, &model.coefs).unwrap_or((f64::NAN, f64::NAN));
        let df_m = info.main_indices.len();
        let (chi2_c, p_c) = wald(&info.spatial_indices, &model.vcov, &model.coefs).unwrap_or((f64::NAN, f64::NAN));
        let df_c = info.spatial_indices.len();
        let rank = (0..k)
            .filter(|&i| model.vcov[i][i].is_finite() && model.vcov[i][i] > 0.0)
            .count();

        // r() results: table and model metadata.
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("table".to_string(), sp_build_r_table(&model, level));

        // e() results.
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_results.insert("cmd".to_string(), Cell::String(model.kind.clone()));
        self.e_results.insert("cmdline".to_string(), Cell::String(info.cmdline.clone()));
        self.e_results.insert("depvar".to_string(), Cell::String(model.depvar.clone()));
        let indeps = model.impact_vars.join(" ");
        self.e_results.insert("indeps".to_string(), Cell::String(indeps.clone()));
        self.e_results.insert("indepvars".to_string(), Cell::String(indeps));
        self.e_results.insert("idvar".to_string(), Cell::String(model.idvar.clone()));
        self.e_results.insert("estimator".to_string(), Cell::String(info.estimator.clone()));
        self.e_results.insert("title".to_string(), Cell::String(info.title.clone()));
        self.e_results.insert("constant".to_string(), Cell::String(if info.opts.noconstant { "noconstant".to_string() } else { "hasconstant".to_string() }));
        self.e_results.insert("dlmat".to_string(), Cell::String(model.dvarlags.join(" ")));
        self.e_results.insert("elmat".to_string(), Cell::String(model.errorlags.join(" ")));
        self.e_results.insert("het".to_string(), Cell::String(if info.opts.hetero { "heteroskedastic".to_string() } else { "homoskedastic".to_string() }));
        self.e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        self.e_results.insert("estat_cmd".to_string(), Cell::String("spregress_estat".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("spregress_p".to_string()));
        self.e_results.insert("marginsok".to_string(), Cell::String("rform direct indirect xb".to_string()));
        self.e_results.insert("marginsnotok".to_string(), Cell::String("limited full naive residuals ucresiduals".to_string()));
        self.e_results.insert("asbalanced".to_string(), Cell::String(String::new()));
        self.e_results.insert("asobserved".to_string(), Cell::String(String::new()));
        if info.estimator == "ml" || info.estimator == "fe" || info.estimator == "re" {
            self.e_results.insert("vce".to_string(), Cell::String(if info.opts.robust { "robust".to_string() } else { "oim".to_string() }));
            if info.opts.robust {
                self.e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            self.e_results.insert("ml_method".to_string(), Cell::String("d0".to_string()));
            self.e_results.insert("technique".to_string(), Cell::String("bfgs".to_string()));
        }
        self.e_results.insert("N".to_string(), Cell::Number(info.n_obs as f64));
        self.e_results.insert("k".to_string(), Cell::Number(k as f64));
        self.e_results.insert("df_m".to_string(), Cell::Number(df_m as f64));
        self.e_results.insert("df_c".to_string(), Cell::Number(df_c as f64));
        self.e_results.insert("iterations".to_string(), Cell::Number(info.iterations as f64));
        if info.estimator == "gs2sls" || info.estimator == "spivregress" {
            self.e_results.insert("iterations_2sls".to_string(), Cell::Number(1.0));
            self.e_results.insert("converged_2sls".to_string(), Cell::Number(1.0));
        }
        self.e_results.insert("rank".to_string(), Cell::Number(rank as f64));
        self.e_results.insert("r2_p".to_string(), Cell::Number(info.r2_p));
        self.e_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.e_results.insert("chi2_c".to_string(), Cell::Number(chi2_c));
        self.e_results.insert("p".to_string(), Cell::Number(p));
        self.e_results.insert("p_c".to_string(), Cell::Number(p_c));
        self.e_results.insert("converged".to_string(), Cell::Number(1.0));
        if let Some(ll) = info.loglik {
            self.e_results.insert("ll".to_string(), Cell::Number(ll));
        }
        if model.panel {
            self.e_results.insert("model".to_string(), Cell::String(if model.panel_model.is_empty() { info.estimator.clone() } else { model.panel_model.clone() }));
            let ng = model.sample_groups.iter().copied().max().map(|x| x + 1).unwrap_or(0);
            self.e_results.insert("N_g".to_string(), Cell::Number(model.n as f64));
            self.e_results.insert("g".to_string(), Cell::Number(0.0));
            let _ = ng;
        }
        let mut bmat = StataMatrix::new(1, k, model.coefs.clone());
        bmat.row_names = vec!["y1".to_string()];
        bmat.col_names = model.coef_names.clone();
        bmat.col_eqs = model.coef_names.iter().map(|nm| {
            if let Some((eq, _)) = nm.split_once(':') { eq.to_string() } else { "_".to_string() }
        }).collect();
        self.e_matrices.insert("b".to_string(), bmat);
        let mut vmat = StataMatrix::new(k, k, model.vcov.iter().flatten().cloned().collect());
        vmat.row_names = model.coef_names.clone();
        vmat.col_names = model.coef_names.clone();
        self.e_matrices.insert("V".to_string(), vmat);
        let mut b_map = std::collections::HashMap::new();
        let mut se_map = std::collections::HashMap::new();
        let mut active_names: HashSet<String> = HashSet::new();
        for i in 0..k {
            let nm = &model.coef_names[i];
            let se_val = if i < model.vcov.len()
                && i < model.vcov[i].len()
                && model.vcov[i][i].is_finite()
                && model.vcov[i][i] >= 0.0
            {
                model.vcov[i][i].sqrt()
            } else {
                model.ses[i]
            };
            let is_active = se_val.is_finite() && se_val > 0.0;
            if active_names.contains(nm) && !is_active {
                continue;
            }
            if is_active {
                active_names.insert(nm.clone());
            }
            b_map.insert(nm.clone(), model.coefs[i]);
            se_map.insert(nm.clone(), se_val);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        // Sample marks.
        if let Some(ds) = self.dataset.as_ref() {
            let mut mask = vec![false; ds.row_count()];
            for &r in &model.sample_rows {
                if r < mask.len() { mask[r] = true; }
            }
            self.e_sample = Some(mask);
        }
        // Clear prior non-spatial estimation state so postestimation cannot read stale results.
        self.last_regression = None;
        self.last_bayes = None;
        self.last_lasso = None;
        self.last_arima = None;
        self.last_capm = None;
        self.last_arch = None;
        self.last_irt = None;
        self.last_fmm = None;
        self.last_sem = None;
        self.last_gsem = None;
        self.last_choice_model = None;
        self.last_dsge = None;
        self.last_erm = None;
        self.last_me = None;
        self.mi_est_cache = None;
        self.last_meta_reg = None;
        self.last_meta_me = None;
        self.last_meta_mv = None;
        self.spatial.last_model = Some(model.clone());

        if !quiet_global(&info.opts) {
            // output is printed below unconditionally through info.options; quiet is handled by caller suppress? 
        }
        Ok(())
    }
}

fn quiet_global(_opts: &SpEstOpts) -> bool { false }

impl Interpreter {
    #[inline(never)]
    pub(super) fn exec_spregress_cmd(&mut self, rest: &str, quiet: bool, iv_mode: bool) -> Result<(), String> {
        let (head, opts_part) = split_comma(rest);
        let head_trim = head.trim();
        let expected_cmd = if iv_mode { "spivregress" } else { "spregress" };
        if head_trim.is_empty() {
            let cmd_matches = matches!(
                self.e_results.get("cmd"),
                Some(Cell::String(s)) if s == expected_cmd
            );
            if cmd_matches {
                if let Some(mut m) = self.spatial.last_model.clone() {
                    if m.kind == expected_cmd {
                        if let Some(lv) = sp_parse_replay_opts(opts_part)? {
                            m.level = lv;
                        }
                        self.r_results.clear();
                        self.r_matrices.clear();
                        self.r_matrices.insert("table".to_string(), sp_build_r_table(&m, m.level));
                        self.sp_print_model(&m, quiet);
                        return Ok(());
                    }
                }
            }
            return Err(rc_err(301, "last estimates not found"));
        }
        let (main_str, quals) = sp_qualifiers(head_trim)?;
        let mut opts = sp_parse_est_opts(opts_part)?;
        let ds = self.sp_require_set()?.clone();
        let selected = self.selected_mask(&ds, &quals)?;

        let mut exog_tokens: Vec<String>;
        let mut endog_tokens: Vec<String> = Vec::new();
        let mut iv_tokens: Vec<String> = Vec::new();
        let depvar: String;
        if iv_mode {
            // split depvar and the single top-level parenthesized (endog = instruments)
            let open = main_str.find('(').ok_or_else(|| rc_err(198, "spivregress requires (endog = instruments)"))?;
            let close = main_str.rfind(')').ok_or_else(|| rc_err(198, "spivregress requires (endog = instruments)"))?;
            if close <= open {
                return Err(rc_err(198, "spivregress requires (endog = instruments)"));
            }
            let before = main_str[..open].trim();
            let inside = main_str[open + 1..close].trim();
            let after = main_str[close + 1..].trim();
            if before.contains('(')
                || before.contains(')')
                || inside.contains('(')
                || inside.contains(')')
                || after.contains('(')
                || after.contains(')')
            {
                return Err(rc_err(198, "invalid parenthesized specification in spivregress"));
            }
            let before_toks = split_names(before);
            if before_toks.is_empty() { return Err(rc_err(198, "spivregress requires a dependent variable")); }
            depvar = before_toks[0].clone();
            exog_tokens = before_toks[1..].to_vec();
            if !after.is_empty() {
                exog_tokens.extend(split_names(after));
            }
            let (endog_s, iv_s) = inside.split_once('=').ok_or_else(|| rc_err(198, "spivregress requires (endog = instruments)"))?;
            endog_tokens = split_names(endog_s.trim());
            iv_tokens = split_names(iv_s.trim());
            if endog_tokens.is_empty() || iv_tokens.is_empty() {
                return Err(rc_err(198, "spivregress requires endogenous variables and excluded instruments"));
            }
            opts.method = "gs2sls".to_string();
        } else {
            let toks = split_names(main_str.trim());
            if toks.is_empty() { return Err(rc_err(198, "spregress requires a dependent variable")); }
            depvar = toks[0].clone();
            exog_tokens = toks[1..].to_vec();
            if opts.method.is_empty() {
                return Err(rc_err(198, "spregress requires gs2sls or ml"));
            }
        }
        if opts.method != "gs2sls" && opts.method != "ml" {
            return Err(rc_err(198, "estimator must be gs2sls or ml"));
        }
        if opts.method == "ml" {
            if opts.robust {
                return Err(rc_err(198, "vce(robust) is not supported with spregress, ml"));
            }
            if opts.hetero {
                return Err(rc_err(198, "heteroskedastic is not allowed with ml"));
            }
            if opts.dvarlag.len() > 1 || opts.errorlag.len() > 1 {
                return Err(rc_err(198, "spregress, ml allows at most one dvarlag() and one errorlag()"));
            }
        }

        let dep_col = ds.column_index(&depvar)?;
        let depvar = ds.variables[dep_col].name.clone();
        exog_tokens = sp_expand_varlist_tokens(&ds, &exog_tokens)?;
        endog_tokens = sp_expand_varlist_tokens(&ds, &endog_tokens)?;
        iv_tokens = sp_expand_varlist_tokens(&ds, &iv_tokens)?;
        for (_, vars) in &mut opts.ivarlag {
            *vars = sp_expand_varlist_tokens(&ds, vars)?;
        }

        let design = self.sp_build_cross_design(&ds, &selected, &depvar, &exog_tokens, &endog_tokens, &iv_tokens, &opts)?;
        let n = design.y.len();
        let x_vals: Vec<Vec<f64>> = design.x_cols.iter().map(|c| c.vals.clone()).collect();
        let wy_vals: Vec<Vec<f64>> = design.wy_cols.iter().map(|c| c.vals.clone()).collect();
        let kx = x_vals.len();
        let nwy = wy_vals.len();
        let err_mat = opts.errorlag.first().cloned();
        let has_err = design.err_op.is_some();

        if !quiet {
            println!("  ({} observations)", n);
            println!("  ({} observations (places) used)", n);
            if !design.dv_ops.is_empty() {
                println!("  (weighting {} defines {} places)", if design.dv_ops.len() > 1 { "matrices" } else { "matrix" }, n);
            }
        }

        let (full_coefs, full_vcov, sel_estimator, loglik, iterations, sigma_pair, err_rho, _err_se) = if opts.method == "gs2sls" {
            if opts.errorlag.len() > 1 {
                return Err(rc_err(198, "higher-order errorlag() is not supported yet"));
            }
            if !quiet && has_err {
                println!("  Estimating rho using 2SLS residuals:");
                println!("  Estimating rho using GS2SLS residuals:");
            }
            let fit = sp_fit_gs2sls(&design.y, &x_vals, &wy_vals, &design.z_base, &design.z_lag, design.err_op.as_ref(), opts.hetero || opts.robust)?;
            let base_k = kx + nwy;
            let total_k = base_k + if has_err { 1 } else { 0 };
            let mut coefs = fit.beta.clone();
            let mut vcov = vec![vec![0.0; total_k]; total_k];
            for (dst_row, src_row) in vcov.iter_mut().zip(fit.vcov.iter()).take(base_k) {
                dst_row[..base_k].copy_from_slice(&src_row[..base_k]);
            }
            if has_err {
                coefs.push(fit.rho);
                vcov[base_k][base_k] = if fit.rho_se.is_finite() && fit.rho_se > 0.0 {
                    fit.rho_se * fit.rho_se
                } else {
                    0.0
                };
            }
            (coefs, vcov, "gs2sls".to_string(), None, fit.iterations, None, fit.rho, fit.rho_se)
        } else {
            let fit = sp_fit_ml(&design.y, &x_vals, wy_vals.first(), design.dv_ops.first(), design.err_op.as_ref())?;
            (fit.beta.clone(), fit.vcov.clone(), "ml".to_string(), Some(fit.loglik), fit.iterations, Some((fit.sigma2, fit.sigma2_se)), fit.rho, 0.0)
        };

        // Coefficient names following the fitted vector order.
        let mut coef_names: Vec<String> = design.x_cols.iter().map(|c| c.coef_name.clone()).collect();
        for c in &design.wy_cols { coef_names.push(c.coef_name.clone()); }
        if has_err {
            let mat = err_mat.clone().unwrap_or_default();
            coef_names.push(format!("{mat}:e.{depvar}"));
        }
        if sigma_pair.is_some() {
            coef_names.push(format!("var(e.{depvar})"));
        }
        let kfull = coef_names.len();
        let mut coefs = full_coefs;
        coefs.resize(kfull, f64::NAN);
        let mut vcov = full_vcov;
        vcov.resize(kfull, vec![0.0; kfull]);
        for row in &mut vcov { row.resize(kfull, 0.0); }
        let ses: Vec<f64> = (0..kfull)
            .map(|i| {
                let d = vcov[i][i];
                if d.is_finite() && d > 0.0 { d.sqrt() } else { f64::NAN }
            })
            .collect();

        // Display order grouped as in Stata.
        let mut display_rows: Vec<(Option<String>, String, usize)> = Vec::new();
        let main_base_count = design.x_cols.iter().filter(|c| c.group.is_none()).count();
        for (idx, c) in design.x_cols.iter().enumerate() {
            if c.group.is_none() { display_rows.push((None, c.row_name.clone(), idx)); }
        }
        let mut matrix_order: Vec<String> = Vec::new();
        for m in opts.dvarlag.iter().chain(opts.errorlag.iter()).chain(opts.ivarlag.iter().map(|(m, _)| m)) {
            if !matrix_order.iter().any(|x| x == m) { matrix_order.push(m.clone()); }
        }
        for mat in &matrix_order {
            for (idx, c) in design.x_cols.iter().enumerate() {
                if c.group.as_deref() == Some(mat.as_str()) {
                    display_rows.push((Some(mat.clone()), c.row_name.clone(), idx));
                }
            }
            for (j, c) in design.wy_cols.iter().enumerate() {
                if c.group.as_deref() == Some(mat.as_str()) {
                    display_rows.push((Some(mat.clone()), c.row_name.clone(), kx + j));
                }
            }
            if has_err && err_mat.as_deref() == Some(mat.as_str()) {
                display_rows.push((Some(mat.clone()), format!("e.{depvar}"), kx + nwy));
            }
        }
        if sigma_pair.is_some() {
            let idx = coef_names.len() - 1;
            display_rows.push((None, format!("var(e.{depvar})"), idx));
        }
        let is_active = |i: usize| i < vcov.len() && vcov[i][i].is_finite() && vcov[i][i] > 0.0;
        let mut main_indices: Vec<usize> = design
            .x_cols
            .iter()
            .enumerate()
            .filter(|(i, c)| c.row_name != "_cons" && is_active(*i))
            .map(|(i, _)| i)
            .collect();
        for j in 0..nwy {
            if is_active(kx + j) {
                main_indices.push(kx + j);
            }
        }
        let spatial_indices: Vec<usize> = {
            let mut v: Vec<usize> = design
                .x_cols
                .iter()
                .enumerate()
                .filter_map(|(i, c)| if c.group.is_some() && is_active(i) { Some(i) } else { None })
                .collect();
            for j in 0..nwy {
                if is_active(kx + j) {
                    v.push(kx + j);
                }
            }
            if has_err && is_active(kx + nwy) {
                v.push(kx + nwy);
            }
            v
        };

        // Reduced-form predictions and pseudo R2.
        let beta_x = coefs[..kx].to_vec();
        let lambdas: Vec<f64> = (0..nwy).map(|j| coefs[kx + j]).collect();
        let xb: Vec<f64> = (0..n).map(|i| {
            let mut s = 0.0;
            for (j, col) in x_vals.iter().enumerate() { s += col[i] * beta_x[j]; }
            s
        }).collect();
        let yhat = sp_solve_reduced_form(&xb, &design.dv_ops, &lambdas);
        let r2_p = sp_corr_r2(&design.y, &yhat);
        let wy_obs: Vec<f64> = (0..n).map(|i| {
            let mut s = 0.0;
            for (j, col) in wy_vals.iter().enumerate() { s += col[i] * lambdas[j]; }
            s
        }).collect();
        let row_ids: Vec<f64> = design.sample_rows.iter().map(|&r| ds.rows[r][ds.column_index(&sp_id_var(&ds)).unwrap_or(0)].as_number().unwrap_or(f64::NAN)).collect();
        let (first_w_ids, first_w) = if let Some(m) = opts.dvarlag.first() {
            if let Some(sm) = self.spatial.mats.get(m) {
                (sm.ids.clone(), sm.mat.clone())
            } else { (Vec::new(), Vec::new()) }
        } else { (Vec::new(), Vec::new()) };
        let ivlag_cols: Vec<(String, String, usize)> = design.x_cols.iter().enumerate().filter_map(|(i, c)| {
            c.group.as_ref().map(|g| (g.clone(), c.row_name.clone(), i))
        }).collect();
        let wald_local = |idxs: &[usize]| -> (f64, f64) {
            let m = idxs.len();
            if m == 0 { return (0.0, 1.0); }
            let mut v = vec![vec![0.0; m]; m];
            let mut b = vec![0.0; m];
            for (a, &ia) in idxs.iter().enumerate() {
                b[a] = coefs[ia];
                for (bb, &ib) in idxs.iter().enumerate() { v[a][bb] = vcov[ia][ib]; }
            }
            if let Ok(inv) = sp_inv(&v) {
                let mut q = 0.0;
                for a in 0..m { for bb in 0..m { q += b[a] * inv[a][bb] * b[bb]; } }
                (q, crate::regression::chi2_sf(q, m as f64))
            } else { (f64::NAN, f64::NAN) }
        };
        let (chi2_l, p_l) = wald_local(&main_indices);
        let (chi2_c_l, p_c_l) = wald_local(&spatial_indices);
        let df_m_l = main_indices.len();
        let df_c_l = spatial_indices.len();
        let title = "Spatial autoregressive model";
        let estimator_line = if opts.method == "ml" { "Maximum likelihood estimates".to_string() } else { "GS2SLS estimates".to_string() };
        let level_val = opts.level.unwrap_or(95.0);
        let model = SpatialModel {
            kind: if iv_mode { "spivregress".to_string() } else { "spregress".to_string() },
            estimator: sel_estimator.clone(),
            depvar: depvar.clone(),
            indep: exog_tokens.iter().chain(endog_tokens.iter()).cloned().collect(),
            coef_names: coef_names.clone(),
            coefs: coefs.clone(),
            ses,
            vcov: vcov.clone(),
            params: Vec::new(),
            lambda: lambdas.first().copied().unwrap_or(0.0),
            rho: err_rho,
            sigma2: sigma_pair.map(|x| x.0).unwrap_or(0.0),
            n,
            sample_ids: row_ids.clone(),
            w_ids: first_w_ids,
            w: first_w,
            dvarlag: opts.dvarlag.first().cloned(),
            errorlag: err_mat.clone(),
            ivarlags: opts.ivarlag.iter().flat_map(|(m, vs)| vs.iter().map(move |v| (m.clone(), v.clone()))).collect(),
            impact_vars: design.x_cols.iter().filter(|c| c.group.is_none() && c.row_name != "_cons").map(|c| c.row_name.clone()).collect(),
            r2_p: Some(r2_p),
            chi2: Some(chi2_l),
            df_m: df_m_l,
            dvarlags: opts.dvarlag.clone(),
            errorlags: opts.errorlag.clone(),
            main_names: design.x_cols.iter().filter(|c| c.group.is_none()).map(|c| c.row_name.clone()).collect(),
            main_coefs: beta_x.clone(),
            ivlag_cols,
            sample_rows: design.sample_rows.clone(),
            sample_groups: vec![0; n],
            xb_values: xb.clone(),
            wy_values: wy_obs.clone(),
            panel: false,
            ml: opts.method == "ml",
            panel_model: String::new(),
            title: title.to_string(),
            estimator_line: estimator_line.clone(),
            display_rows: display_rows.clone(),
            chi2_val: chi2_l,
            p_val: p_l,
            chi2_c: chi2_c_l,
            p_c: p_c_l,
            df_c: df_c_l,
            loglik,
            level: level_val,
            idvar: sp_id_var(&ds),
        };
        if !quiet {
            let main_base = main_base_count;
            let _ = main_base;
            self.sp_print_model(&model, false);
        }
        let emit = SpEmit {
            title: title.to_string(),
            estimator_line,
            display_rows,
            main_indices,
            spatial_indices,
            y: design.y.clone(),
            r2_p,
            opts,
            cmdline: format!("{} {}", if iv_mode { "spivregress" } else { "spregress" }, rest.trim()),
            estimator: sel_estimator,
            loglik,
            iterations,
            n_obs: n,
        };
        // Store model without reprinting.
        self.sp_emit_model_quiet(model, emit)?;
        Ok(())
    }

    fn sp_emit_model_quiet(&mut self, model: SpatialModel, info: SpEmit) -> Result<(), String> {
        self.sp_emit_model(model, info)
    }

    fn sp_print_model(&self, model: &SpatialModel, quiet: bool) {
        if quiet { return; }
        let title = if model.title.is_empty() { "Spatial autoregressive model" } else { &model.title };
        let est_line = if model.estimator_line.is_empty() {
            if model.ml { "Maximum likelihood estimates" } else { "GS2SLS estimates" }
        } else {
            &model.estimator_line
        };
        let level = if model.level > 0.0 { model.level } else { 95.0 };
        self.sp_print_fit_table(
            model,
            &model.display_rows,
            title,
            est_line,
            model.ml,
            model.loglik,
            level,
            model.chi2_val,
            model.p_val,
            model.chi2_c,
            model.p_c,
            model.df_m,
            model.df_c,
            model.r2_p.unwrap_or(f64::NAN),
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn sp_print_fit_table(
        &self,
        model: &SpatialModel,
        display_rows: &[(Option<String>, String, usize)],
        title: &str,
        estimator_line: &str,
        is_ml: bool,
        loglik: Option<f64>,
        level: f64,
        chi2: f64,
        p: f64,
        chi2_c: f64,
        p_c: f64,
        df_m: usize,
        df_c: usize,
        r2_p: f64,
    ) {
        let n = model.n;
        let alpha = 1.0 - level / 100.0;
        let crit = if (level - 95.0).abs() < 1e-9 {
            1.959963984540054
        } else {
            crate::regression::normal_inv_cdf(1.0 - alpha / 2.0)
        };
        let ci_hdr = format!("[{}% conf. interval]", super::coef_table::fmt_level(level));
        let label_w = display_rows
            .iter()
            .map(|(grp, rowname, _)| rowname.len() + if grp.is_some() { 4 } else { 0 })
            .chain(std::iter::once(model.depvar.len()))
            .max()
            .unwrap_or(12)
            .max(12);
        let total_w = label_w + 1 + 65;
        let sep_line = format!("{}+{}", "-".repeat(label_w + 1), "-".repeat(64));
        println!("{:<62} Number of obs = {}", title, super::coef_table::fmt_int_commas(n));
        println!("{:<62} Wald chi2({}) = {:.2}", estimator_line, df_m, chi2);
        println!("{:<62} Prob > chi2   = {:.4}", "", p);
        if let Some(ll) = loglik {
            if is_ml {
                println!("{:<62} Log likelihood = {:.4}", "", ll);
            }
        }
        println!("{:<62} Pseudo R2     = {:.4}", "", r2_p);
        println!("{}", "-".repeat(total_w));
        println!("{:>width$} | {:>11} {:>10} {:>7} {:>8} {:>12} {:>12}", model.depvar, "Coefficient", "Std. err.", "z", "P>|z|", ci_hdr, "", width = label_w);
        println!("{sep_line}");
        let mut last_group: Option<String> = None;
        for (grp, rowname, idx) in display_rows {
            let mut g_disp = grp.clone();
            let is_var = g_disp.is_none() && rowname.starts_with("var(");
            if is_var {
                g_disp = None;
                if last_group.is_some() {
                    println!("{sep_line}");
                }
            }
            if g_disp != last_group {
                if let Some(g) = &g_disp {
                    println!("{g}");
                }
                last_group = g_disp;
            }
            let b = model.coefs[*idx];
            let se = model.ses[*idx];
            let indent = if grp.is_some() { "    " } else { "" };
            let rn = format!("{indent}{rowname}");
            if !is_var && b == 0.0 && (!se.is_finite() || se <= 0.0) {
                println!("{:>width$} | {:>11}  (omitted)", rn, "0", width = label_w);
                continue;
            }
            let z = if !is_var && se.is_finite() && se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() { 2.0 * (1.0 - crate::regression::normal_cdf(z.abs())) } else { f64::NAN };
            let b_s = if b.is_finite() { super::coef_table::fmt_g(b, 10) } else { ".".to_string() };
            let se_s = if se.is_finite() { super::coef_table::fmt_g(se, 10) } else { ".".to_string() };
            let z_s = if z.is_finite() {
                format!("{z:>7.2}")
            } else if is_var {
                format!("{:>7}", "")
            } else {
                format!("{:>7}", ".")
            };
            let pv_s = if pv.is_finite() {
                format!("{pv:>8.3}")
            } else if is_var {
                format!("{:>8}", "")
            } else {
                format!("{:>8}", ".")
            };
            let (lo_s, hi_s) = if b.is_finite() && se.is_finite() && se > 0.0 {
                (
                    super::coef_table::fmt_g(b - crit * se, 10),
                    super::coef_table::fmt_g(b + crit * se, 10),
                )
            } else {
                (".".to_string(), ".".to_string())
            };
            println!(
                "{:>width$} | {:>11} {:>10} {} {} {:>12} {:>12}",
                rn,
                b_s,
                se_s,
                z_s,
                pv_s,
                lo_s,
                hi_s,
                width = label_w,
            );
        }
        println!("{}", "-".repeat(total_w));
        if df_c > 0 {
            println!("Wald test of spatial terms:        chi2({}) = {:.2}      Prob > chi2 = {:.4}", df_c, chi2_c, p_c);
        }
    }
}

impl Interpreter {
    #[inline(never)]
    pub(super) fn exec_spatial_cmd(&mut self, command: &str, rest: &str, quiet: bool) -> Result<(), String> {
        match command {
            "spset" => self.exec_spset(rest, quiet),
            "spmatrix" => self.exec_spmatrix(rest, quiet),
            "spgenerate" => self.exec_spgenerate(rest),
            "spdistance" => self.exec_spdistance(rest, quiet),
            "spbalance" => self.exec_spbalance(rest, quiet),
            "spcompress" => self.exec_spcompress(rest, quiet),
            "spshape2dta" => self.exec_spshape2dta(rest, quiet),
            "spregress" => self.exec_spregress_cmd(rest, quiet, false),
            "spivregress" => self.exec_spregress_cmd(rest, quiet, true),
            _ => Err(rc_err(199, format!("{command} is not implemented yet"))),
        }
    }
    #[inline(never)]
    pub(super) fn exec_spatial_estat(&mut self, _rest: &str, _quiet: bool) -> Result<bool, String> {
        Ok(false)
    }
    #[inline(never)]
    pub(super) fn exec_spatial_predict(&mut self, _rest: &str) -> Result<bool, String> {
        Ok(false)
    }
}
