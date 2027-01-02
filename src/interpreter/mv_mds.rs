#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]
//! Multidimensional scaling: mds, mdslong, mdsmat and postestimation.
//!
//! Reference:
//! - <https://www.stata.com/manuals/mvmds.pdf>
//! - <https://www.stata.com/manuals/mvmdslong.pdf>
//! - <https://www.stata.com/manuals/mvmdsmat.pdf>
//! - <https://www.stata.com/manuals/mvmdspostestimation.pdf>

use super::*;
use super::mv_cmds::parse_matrix_arg;
use crate::mv::*;
use crate::output::{print, println};

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct MdsFit {
    pub cmd: String,
    pub method: String,
    pub measure: String,
    pub dtype: String,
    pub s2d: String,
    pub loss: String,
    pub transform: String,
    pub normalize: String,
    pub init: String,
    pub n: usize,
    pub dim: usize,
    pub obs_names: Vec<String>,
    pub obs_indices: Vec<usize>,
    pub dist: Mat,
    pub disparities: Option<Mat>,
    pub weights: Mat,
    pub eigvals: Vec<f64>,
    pub config: Mat, // n x dim
    pub eigvecs: Mat,
    pub mardia1: f64,
    pub mardia2: f64,
    pub addcons: f64,
    pub alpha: f64,
    pub critval: f64,
    pub positive: usize,
    pub ic: usize,
    pub converged: bool,
    pub long: bool,
    pub ids: Vec<String>,
}

fn normalize_measure(m: &str) -> String {
    let l = m.trim().to_ascii_lowercase();
    if l == "l2" || l == "euclidean" || l == "euclid" || l == "euc" || l == "e" {
        "L2".into()
    } else if l == "l1" || l == "abs" || l == "absolute" || l == "manhattan" {
        "L1".into()
    } else if l == "linf" || l == "max" || l == "chebyshev" {
        "Linf".into()
    } else if l.starts_with("corr") {
        "correlation".into()
    } else if l.starts_with("match") {
        "matching".into()
    } else if l.starts_with("jacc") {
        "Jaccard".into()
    } else if l.starts_with("dice") {
        "Dice".into()
    } else if l.starts_with("cos") {
        "cosine".into()
    } else if l.starts_with("canb") {
        "canberra".into()
    } else {
        m.trim().to_string()
    }
}

fn pair_dist(a: &[f64], b: &[f64], measure: &str) -> f64 {
    let p = a.len();
    match measure {
        "L1" => a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum(),
        "Linf" => a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max),
        "correlation" => {
            let ma = a.iter().sum::<f64>() / p as f64;
            let mb = b.iter().sum::<f64>() / p as f64;
            let mut sxy = 0.0;
            let mut sxx = 0.0;
            let mut syy = 0.0;
            for i in 0..p {
                let x = a[i] - ma;
                let y = b[i] - mb;
                sxy += x * y;
                sxx += x * x;
                syy += y * y;
            }
            if sxx > 0.0 && syy > 0.0 {
                sxy / (sxx * syy).sqrt()
            } else {
                0.0
            }
        }
        "cosine" => {
            let dot: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
            let na: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
            let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
            if na > 0.0 && nb > 0.0 {
                dot / (na * nb)
            } else {
                0.0
            }
        }
        "matching" | "Jaccard" | "Dice" => {
            let mut aa = 0.0;
            let mut ab = 0.0;
            for i in 0..p {
                let x = a[i] != 0.0;
                let y = b[i] != 0.0;
                if x && y {
                    aa += 1.0;
                } else if x != y {
                    ab += 1.0;
                }
            }
            if measure == "Jaccard" {
                if aa + ab > 0.0 { aa / (aa + ab) } else { 0.0 }
            } else if measure == "Dice" {
                if 2.0 * aa + ab > 0.0 { 2.0 * aa / (2.0 * aa + ab) } else { 0.0 }
            } else if p > 0 {
                1.0 - ab / p as f64
            } else {
                0.0
            }
        }
        "canberra" => a
            .iter()
            .zip(b)
            .map(|(x, y)| {
                let d = x.abs() + y.abs();
                if d > 0.0 { (x - y).abs() / d } else { 0.0 }
            })
            .sum(),
        _ => a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt(),
    }
}

fn is_similarity(measure: &str) -> bool {
    matches!(measure, "correlation" | "cosine" | "matching" | "Jaccard" | "Dice")
}

fn dbl_center_square(dist: &Mat) -> Mat {
    let n = dist.len();
    let mut d2 = zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            d2[i][j] = dist[i][j] * dist[i][j];
        }
    }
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

fn canonicalize_config(config: &mut Mat) {
    let n = config.len();
    let d = config.first().map_or(0, Vec::len);
    for k in 0..d {
        // Center column
        let m = config.iter().map(|r| r[k]).sum::<f64>() / n.max(1) as f64;
        for row in config.iter_mut() {
            row[k] -= m;
        }
        // Make largest absolute coordinate positive (tie break: first obs)
        let mut mi = 0;
        let mut mv = 0.0;
        for i in 0..n {
            if config[i][k].abs() > mv {
                mv = config[i][k].abs();
                mi = i;
            }
        }
        if config[mi][k] < 0.0 {
            for row in config.iter_mut() {
                row[k] = -row[k];
            }
        }
    }
}

fn normalize_principal(y: &Mat) -> Mat {
    let n = y.len();
    let d = y.first().map_or(0, Vec::len);
    if n == 0 || d == 0 {
        return y.clone();
    }
    let mut yc = y.clone();
    for k in 0..d {
        let m = yc.iter().map(|r| r[k]).sum::<f64>() / n as f64;
        for row in &mut yc {
            row[k] -= m;
        }
    }
    let cov = matmul(&transpose(&yc), &yc);
    let (_, evecs) = eigen_symmetric(&cov);
    let mut out = matmul(&yc, &evecs);
    canonicalize_config(&mut out);
    out
}

/// Orthogonal Procrustes alignment of `x` onto `target` (translation + rotation/reflection).
fn normalize_procrustes(x: &Mat, target: &Mat) -> Mat {
    let n = x.len();
    let d = x.first().map_or(0, Vec::len);
    if n == 0 || d == 0 || target.len() != n {
        return x.clone();
    }
    let dt = target.first().map_or(0, Vec::len).min(d);
    let mut xc = x.clone();
    let mut tc = target.clone();
    let mut tm = vec![0.0; d];
    for k in 0..d {
        let mx = xc.iter().map(|r| r[k]).sum::<f64>() / n as f64;
        for row in &mut xc {
            row[k] -= mx;
        }
        if k < dt {
            let mt = tc.iter().map(|r| r[k]).sum::<f64>() / n as f64;
            tm[k] = mt;
            for row in &mut tc {
                row[k] -= mt;
            }
        }
    }
    let c = matmul(&transpose(&xc), &tc);
    let (u, _, vt) = svd_rect(&c);
    let r_mat = matmul(&u, &vt);
    let mut out = matmul(&xc, &r_mat);
    for row in &mut out {
        for k in 0..dt {
            row[k] += tm[k];
        }
    }
    out
}

fn classical_mds(dist: &Mat, dim: usize, addconstant: bool) -> (Vec<f64>, Mat, Mat, f64, f64, usize, f64) {
    let n = dist.len();
    let mut d_use = dist.clone();
    let mut b = dbl_center_square(&d_use);
    let (mut evals, mut evecs) = eigen_symmetric(&b);
    let mut addcons = 0.0;
    if addconstant {
        let min_ev = evals.iter().copied().fold(f64::INFINITY, f64::min);
        if min_ev < -1e-12 {
            addcons = -2.0 * min_ev;
            for i in 0..n {
                for j in 0..n {
                    if i != j {
                        d_use[i][j] = (d_use[i][j] * d_use[i][j] + addcons).max(0.0).sqrt();
                    }
                }
            }
            b = dbl_center_square(&d_use);
            let pair = eigen_symmetric(&b);
            evals = pair.0;
            evecs = pair.1;
        }
    }
    let positive = evals.iter().filter(|&&v| v > 1e-12).count();
    let total_abs: f64 = evals.iter().map(|v| v.abs()).sum();
    let total_sq: f64 = evals.iter().map(|v| v * v).sum();
    let d = dim.min(n);
    let top_abs: f64 = evals.iter().take(d).map(|v| v.abs()).sum();
    let top_sq: f64 = evals.iter().take(d).map(|v| v * v).sum();
    let mardia1 = if total_abs > 0.0 { top_abs / total_abs } else { 0.0 };
    let mardia2 = if total_sq > 0.0 { top_sq / total_sq } else { 0.0 };
    let mut config = zeros(n, d);
    for i in 0..n {
        for k in 0..d {
            let ev = evals.get(k).copied().unwrap_or(0.0).max(0.0);
            config[i][k] = evecs[i][k] * ev.sqrt();
        }
    }
    canonicalize_config(&mut config);
    (evals, evecs, config, mardia1, mardia2, positive, addcons)
}

fn dist_from_config(x: &Mat) -> Mat {
    let n = x.len();
    let mut d = zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            let s: f64 = x[i].iter().zip(&x[j]).map(|(a, b)| (a - b).powi(2)).sum();
            let v = s.sqrt();
            d[i][j] = v;
            d[j][i] = v;
        }
    }
    d
}

fn unit_weights(n: usize) -> Mat {
    let mut w = zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            if i != j {
                w[i][j] = 1.0;
            }
        }
    }
    w
}

/// Evaluate MDS loss criterion matching Stata 19 `[MV] mdsmat`.
fn eval_mds_loss(disp: &Mat, fitted: &Mat, w: &Mat, loss: &str) -> f64 {
    let n = disp.len();
    match loss {
        "nstress" => {
            let mut num = 0.0;
            let mut den = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let dif = fitted[i][j] - disp[i][j];
                    num += wij * dif * dif;
                    den += wij * disp[i][j] * disp[i][j];
                }
            }
            if den > 0.0 { (num / den).sqrt() } else { 0.0 }
        }
        "sammon" => {
            let mut num = 0.0;
            let mut den = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let dij = disp[i][j].max(1e-12);
                    let wij = w[i][j];
                    let dif = fitted[i][j] - disp[i][j];
                    num += wij * dif * dif / dij;
                    den += wij * disp[i][j];
                }
            }
            if den > 0.0 { num / den } else { 0.0 }
        }
        "sstress" => {
            let mut num = 0.0;
            let mut den = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let b2 = fitted[i][j] * fitted[i][j];
                    let d2 = disp[i][j] * disp[i][j];
                    let dif = b2 - d2;
                    num += wij * dif * dif;
                    den += wij * b2 * b2;
                }
            }
            if den > 0.0 { (num / den).sqrt() } else { 0.0 }
        }
        "nsstress" => {
            let mut num = 0.0;
            let mut den = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let b2 = fitted[i][j] * fitted[i][j];
                    let d2 = disp[i][j] * disp[i][j];
                    let dif = b2 - d2;
                    num += wij * dif * dif;
                    den += wij * d2 * d2;
                }
            }
            if den > 0.0 { (num / den).sqrt() } else { 0.0 }
        }
        "strain" => {
            let b_disp = dbl_center_square(disp);
            let b_fit = dbl_center_square(fitted);
            let mut num = 0.0;
            let mut wsum = 0.0;
            for i in 0..n {
                for j in 0..n {
                    let wij = w[i][j];
                    let dif = b_disp[i][j] - b_fit[i][j];
                    num += wij * wij * dif * dif;
                    wsum += wij;
                }
            }
            if wsum > 0.0 { num.sqrt() / wsum } else { 0.0 }
        }
        _ => {
            // Kruskal stress-1: sqrt(sum w (b - d_hat)^2 / sum w b^2)
            let mut num = 0.0;
            let mut den = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let dif = fitted[i][j] - disp[i][j];
                    num += wij * dif * dif;
                    den += wij * fitted[i][j] * fitted[i][j];
                }
            }
            if den > 0.0 { (num / den).sqrt() } else { 0.0 }
        }
    }
}

/// Pool-Adjacent-Violators Algorithm (PAVA) for weakly monotonic regression.
/// Ties in `dist` are ordered by ascending `fitted` (Kruskal's primary approach).
fn isotonic_disparities(dist: &Mat, fitted: &Mat, w: &Mat) -> Mat {
    let n = dist.len();
    let mut pairs: Vec<(f64, f64, f64, usize, usize)> = Vec::with_capacity(n * (n - 1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            if w[i][j] > 0.0 {
                pairs.push((dist[i][j], fitted[i][j], w[i][j], i, j));
            }
        }
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));
    // PAVA blocks: (weighted_sum, total_weight, start_idx, end_idx_excl)
    let mut blocks: Vec<(f64, f64, usize, usize)> = Vec::with_capacity(pairs.len());
    for (idx, &(_, fy, wt, _, _)) in pairs.iter().enumerate() {
        blocks.push((fy * wt, wt, idx, idx + 1));
        while blocks.len() >= 2 {
            let blen = blocks.len();
            let (s1, w1, st1, _) = blocks[blen - 2];
            let (s2, w2, _, en2) = blocks[blen - 1];
            if s1 / w1 > s2 / w2 {
                blocks.pop();
                blocks[blen - 2] = (s1 + s2, w1 + w2, st1, en2);
            } else {
                break;
            }
        }
    }
    let mut disp = zeros(n, n);
    let mut sum_wd2 = 0.0;
    let mut sum_wb2 = 0.0;
    for (ws, wt, st, en) in blocks {
        let val = (ws / wt).max(0.0);
        for item in &pairs[st..en] {
            let (_, fy, wij, i, j) = *item;
            disp[i][j] = val;
            disp[j][i] = val;
            sum_wd2 += wij * val * val;
            sum_wb2 += wij * fy * fy;
        }
    }
    // Scale disparities so their weighted squared norm matches target norm (avoid collapse to 0).
    let scale = if sum_wd2 > 1e-18 && sum_wb2 > 1e-18 {
        (sum_wb2 / sum_wd2).sqrt()
    } else {
        1.0
    };
    for i in 0..n {
        for j in 0..n {
            disp[i][j] *= scale;
        }
    }
    disp
}

/// Power disparities `s * (dist / d_ref)^alpha`, with `s` chosen to optimally align
/// scale with `fitted` under `loss` so 1D optimization over `alpha` is scale-free.
fn power_disparities_scaled(dist: &Mat, fitted: &Mat, w: &Mat, alpha: f64, loss: &str) -> Mat {
    let n = dist.len();
    let mut w_sum = 0.0;
    let mut wd2_orig = 0.0;
    for i in 0..n {
        for j in (i + 1)..n {
            let wij = w[i][j];
            w_sum += wij;
            wd2_orig += wij * dist[i][j] * dist[i][j];
        }
    }
    let d_ref = if w_sum > 0.0 && wd2_orig > 0.0 {
        (wd2_orig / w_sum).sqrt().max(1e-12)
    } else {
        1.0
    };
    let mut out = zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            let v = (dist[i][j].max(0.0) / d_ref).powf(alpha);
            out[i][j] = v;
            out[j][i] = v;
        }
    }
    let scale = match loss {
        "stress" => {
            let mut bd = 0.0;
            let mut dd = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    bd += wij * fitted[i][j] * out[i][j];
                    dd += wij * out[i][j] * out[i][j];
                }
            }
            if dd > 1e-30 && bd > 0.0 { bd / dd } else { 1.0 }
        }
        "nstress" => {
            let mut bb = 0.0;
            let mut bd = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    bb += wij * fitted[i][j] * fitted[i][j];
                    bd += wij * fitted[i][j] * out[i][j];
                }
            }
            if bd > 1e-30 && bb > 0.0 { bb / bd } else { 1.0 }
        }
        "sstress" => {
            let mut b2d2 = 0.0;
            let mut d4 = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let b2 = fitted[i][j] * fitted[i][j];
                    let d2 = out[i][j] * out[i][j];
                    b2d2 += wij * b2 * d2;
                    d4 += wij * d2 * d2;
                }
            }
            if d4 > 1e-30 && b2d2 > 0.0 { (b2d2 / d4).sqrt() } else { 1.0 }
        }
        "nsstress" => {
            let mut b4 = 0.0;
            let mut b2d2 = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let b2 = fitted[i][j] * fitted[i][j];
                    let d2 = out[i][j] * out[i][j];
                    b4 += wij * b2 * b2;
                    b2d2 += wij * b2 * d2;
                }
            }
            if b2d2 > 1e-30 && b4 > 0.0 { (b4 / b2d2).sqrt() } else { 1.0 }
        }
        _ => {
            let mut bb = 0.0;
            let mut dd = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    bb += wij * fitted[i][j] * fitted[i][j];
                    dd += wij * out[i][j] * out[i][j];
                }
            }
            if dd > 1e-30 && bb > 0.0 { (bb / dd).sqrt() } else { 1.0 }
        }
    };
    if scale.is_finite() && scale > 0.0 {
        for i in 0..n {
            for j in 0..n {
                out[i][j] *= scale;
            }
        }
    }
    out
}

/// One SMACOF Guttman-transform update: minimizes weighted raw stress wrt `Y` given `disp`.
fn smacof_step(y: &Mat, disp: &Mat, fitted: &Mat, w: &Mat, v_pinv: &Mat) -> Mat {
    let n = y.len();
    let mut b = zeros(n, n);
    for i in 0..n {
        let mut row_sum = 0.0;
        for j in 0..n {
            if i == j {
                continue;
            }
            let bij = if fitted[i][j] > 1e-12 {
                -w[i][j] * disp[i][j] / fitted[i][j]
            } else {
                0.0
            };
            b[i][j] = bij;
            row_sum -= bij;
        }
        b[i][i] = row_sum;
    }
    let by = matmul(&b, y);
    matmul(v_pinv, &by)
}

fn weighted_laplacian_pinv(w: &Mat) -> Mat {
    let n = w.len();
    let mut v = zeros(n, n);
    for i in 0..n {
        let mut s = 0.0;
        for j in 0..n {
            if i != j {
                v[i][j] = -w[i][j];
                s += w[i][j];
            }
        }
        v[i][i] = s;
    }
    // Add (1/n) 11' and invert, then subtract (1/n) 11' (exact Moore-Penrose pseudoinverse for connected W)
    let inv_n = 1.0 / n as f64;
    let mut vp = v;
    for i in 0..n {
        for j in 0..n {
            vp[i][j] += inv_n;
        }
    }
    if let Ok(mut inv) = inverse(&vp) {
        for i in 0..n {
            for j in 0..n {
                inv[i][j] -= inv_n;
            }
        }
        inv
    } else {
        let mut out = eye(n);
        for row in &mut out {
            for x in row {
                *x *= inv_n;
            }
        }
        out
    }
}

/// Optimize configuration `Y` for modern/nonmetric MDS.
#[allow(clippy::too_many_arguments)]
fn run_modern_mds(
    dist: &Mat,
    w: &Mat,
    dim: usize,
    loss: &str,
    transform: &str,
    init_y: &Mat,
    max_iter: usize,
    tol: f64,
    ltol: f64,
) -> (Mat, Mat, f64, f64, usize, bool) {
    let n = dist.len();
    let v_pinv = weighted_laplacian_pinv(w);
    let mut y = init_y.clone();
    let mut alpha = 1.0_f64;
    let mut disp = dist.clone();
    let mut fitted = dist_from_config(&y);
    let is_mono = transform.starts_with("mono");
    let is_power = transform.starts_with("pow");

    // Pre-rescale initial Y to match dist norm for stable convergence.
    // For Kruskal stress-1 (`loss == "stress"`), optimal scale is D2 / C (not C / B2).
    if !is_mono {
        let mut c_sum = 0.0;
        let mut b2_sum = 0.0;
        let mut d2_sum = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                c_sum += w[i][j] * dist[i][j] * fitted[i][j];
                b2_sum += w[i][j] * fitted[i][j] * fitted[i][j];
                d2_sum += w[i][j] * dist[i][j] * dist[i][j];
            }
        }
        let sc = if loss == "stress" {
            if c_sum > 1e-15 && d2_sum > 0.0 { d2_sum / c_sum } else { 1.0 }
        } else if c_sum > 0.0 && b2_sum > 0.0 {
            c_sum / b2_sum
        } else {
            1.0
        };
        if (sc - 1.0).abs() > 1e-12 && sc.is_finite() && sc > 0.0 {
            for row in &mut y {
                for v in row {
                    *v *= sc;
                }
            }
            fitted = dist_from_config(&y);
        }
    }

    if is_mono {
        disp = isotonic_disparities(dist, &fitted, w);
    }

    let mut cur_loss = eval_mds_loss(&disp, &fitted, w, loss);
    let mut ic = 0usize;
    let mut converged = false;

    for it in 1..=max_iter {
        ic = it;
        let y_next = if matches!(loss, "stress" | "nstress" | "strain") {
            let mut eff_w = w.clone();
            if loss == "strain" {
                // Strain: classical MDS on disparities (weighted via SMACOF approx)
                let (_, _, c_new, _, _, _, _) = classical_mds(&disp, dim, false);
                c_new
            } else {
                // Standard SMACOF majorization (exact for raw stress; monotonically decreases stress-1/nstress)
                let _ = &mut eff_w;
                smacof_step(&y, &disp, &fitted, w, &v_pinv)
            }
        } else {
            // Gradient descent with backtracking line search for sammon / sstress / nsstress
            let mut grad = zeros(n, dim);
            for i in 0..n {
                for j in (i + 1)..n {
                    let wij = w[i][j];
                    let bij = fitted[i][j].max(1e-12);
                    let dij = disp[i][j];
                    let coef = match loss {
                        "sammon" => 2.0 * wij * (bij - dij) / (dij.max(1e-12) * bij),
                        "sstress" | "nsstress" => 4.0 * wij * (bij * bij - dij * dij),
                        _ => 2.0 * wij * (bij - dij) / bij,
                    };
                    for k in 0..dim {
                        let g = coef * (y[i][k] - y[j][k]);
                        grad[i][k] += g;
                        grad[j][k] -= g;
                    }
                }
            }
            let gnorm = grad.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
            if gnorm < 1e-14 {
                converged = true;
                break;
            }
            let mut step = (1.0 / gnorm).min(0.5);
            let mut best_y = y.clone();
            let best_l = cur_loss;
            for _ in 0..25 {
                let mut cand = zeros(n, dim);
                for i in 0..n {
                    for k in 0..dim {
                        cand[i][k] = y[i][k] - step * grad[i][k];
                    }
                }
                let f_c = dist_from_config(&cand);
                let l_c = eval_mds_loss(&disp, &f_c, w, loss);
                if l_c < best_l {
                    best_y = cand;
                    break;
                }
                step *= 0.5;
            }
            best_y
        };

        let mut y_cand = y_next;
        // Center candidate
        for k in 0..dim {
            let m = y_cand.iter().map(|r| r[k]).sum::<f64>() / n as f64;
            for row in &mut y_cand {
                row[k] -= m;
            }
        }
        let mut fitted_next = dist_from_config(&y_cand);
        // For Kruskal stress-1 (`loss == "stress"`), exact radial minimizer is c* = D2 / C.
        if matches!(loss, "stress") && !is_mono {
            let mut c_sum = 0.0;
            let mut d2_sum = 0.0;
            for i in 0..n {
                for j in (i + 1)..n {
                    c_sum += w[i][j] * disp[i][j] * fitted_next[i][j];
                    d2_sum += w[i][j] * disp[i][j] * disp[i][j];
                }
            }
            if c_sum > 1e-15 && d2_sum > 0.0 {
                let sc = d2_sum / c_sum;
                for row in &mut y_cand {
                    for v in row {
                        *v *= sc;
                    }
                }
                fitted_next = dist_from_config(&y_cand);
            }
        }

        let disp_next = if is_mono {
            isotonic_disparities(dist, &fitted_next, w)
        } else if is_power {
            // 1D golden-section search for alpha in [0.05, 5.0] using scale-profiled disparities.
            let phi = 0.5 * (5.0_f64.sqrt() - 1.0);
            let mut a = 0.05_f64;
            let mut b = 5.0_f64;
            let mut c = b - phi * (b - a);
            let mut d = a + phi * (b - a);
            let mut fc = eval_mds_loss(&power_disparities_scaled(dist, &fitted_next, w, c, loss), &fitted_next, w, loss);
            let mut fd = eval_mds_loss(&power_disparities_scaled(dist, &fitted_next, w, d, loss), &fitted_next, w, loss);
            for _ in 0..18 {
                if fc < fd {
                    b = d;
                    d = c;
                    fd = fc;
                    c = b - phi * (b - a);
                    fc = eval_mds_loss(&power_disparities_scaled(dist, &fitted_next, w, c, loss), &fitted_next, w, loss);
                } else {
                    a = c;
                    c = d;
                    fc = fd;
                    d = a + phi * (b - a);
                    fd = eval_mds_loss(&power_disparities_scaled(dist, &fitted_next, w, d, loss), &fitted_next, w, loss);
                }
            }
            alpha = 0.5 * (a + b);
            power_disparities_scaled(dist, &fitted_next, w, alpha, loss)
        } else {
            disp.clone()
        };

        let next_loss = eval_mds_loss(&disp_next, &fitted_next, w, loss);
        let y_norm = y.iter().flatten().map(|x| x * x).sum::<f64>().sqrt().max(1e-12);
        let y_diff = y_cand
            .iter()
            .zip(&y)
            .flat_map(|(r1, r2)| r1.iter().zip(r2).map(|(a, b)| (a - b) * (a - b)))
            .sum::<f64>()
            .sqrt()
            / y_norm;
        let l_diff = (cur_loss - next_loss).abs() / cur_loss.max(1e-12);

        y = y_cand;
        disp = disp_next;
        fitted = fitted_next;
        cur_loss = next_loss;

        if y_diff <= tol && l_diff <= ltol {
            converged = true;
            break;
        }
    }
    (y, disp, cur_loss, alpha, ic, converged)
}

struct MdsOptions {
    method: String,
    loss: String,
    transform: String,
    normalize: String,
    init: String,
    init_mat: Option<String>,
    norm_target: Option<String>,
    dim: usize,
    noplot: bool,
    id1: Option<String>,
    id2: Option<String>,
    std_vars: bool,
    addconstant: bool,
    force: bool,
    neigen: usize,
    max_iter: usize,
    tol: f64,
    ltol: f64,
    protect: usize,
    measure: String,
    s2d: String,
    has_s2d: bool,
    shape: String,
    names_opt: Vec<String>,
}

fn parse_common_mds_options(options: &str) -> MdsOptions {
    let mut o = MdsOptions {
        method: String::new(),
        loss: String::new(),
        transform: String::new(),
        normalize: "principal".to_string(),
        init: "classical".to_string(),
        init_mat: None,
        norm_target: None,
        dim: 2,
        noplot: false,
        id1: None,
        id2: None,
        std_vars: false,
        addconstant: false,
        force: false,
        neigen: 10,
        max_iter: 1000,
        tol: 1e-4,
        ltol: 1e-8,
        protect: 1,
        measure: "L2".to_string(),
        s2d: "standard".to_string(),
        has_s2d: false,
        shape: "full".to_string(),
        names_opt: Vec::new(),
    };
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        // Do NOT alias "m" to method() because it shadows measure()!
        if let Some(inner) = parse_paren_option(&opt, &["method", "meth"]) {
            o.method = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["loss"]) {
            o.loss = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["transform", "trans", "tr"]) {
            o.transform = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["normalize", "norm"]) {
            let nl = inner.trim().to_ascii_lowercase();
            if let Some(tgt) = nl.strip_prefix("target(").and_then(|s| s.strip_suffix(')')) {
                o.normalize = "target".to_string();
                o.norm_target = Some(tgt.split(',').next().unwrap_or("").trim().to_string());
            } else if nl.starts_with("class") {
                o.normalize = "classical".to_string();
            } else {
                o.normalize = "principal".to_string();
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["dimension", "dim", "d"]) {
            o.dim = inner.trim().parse().unwrap_or(2).max(1);
        } else if let Some(inner) = parse_paren_option(&opt, &["measure", "meas"]) {
            o.measure = normalize_measure(&inner);
        } else if let Some(inner) = parse_paren_option(&opt, &["s2d"]) {
            o.s2d = inner.trim().to_ascii_lowercase();
            o.has_s2d = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["shape"]) {
            o.shape = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["names", "name"]) {
            o.names_opt = split_names(&inner);
        } else if let Some(inner) = parse_paren_option(&opt, &["id"]) {
            let parts: Vec<String> = inner.split_whitespace().map(|s| s.to_string()).collect();
            if !parts.is_empty() {
                o.id1 = Some(parts[0].clone());
            }
            if parts.len() >= 2 {
                o.id2 = Some(parts[1].clone());
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["neigen"]) {
            o.neigen = inner.trim().parse().unwrap_or(10);
        } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
            o.max_iter = inner.trim().parse().unwrap_or(1000);
        } else if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol"]) {
            o.tol = inner.trim().parse().unwrap_or(1e-4);
        } else if let Some(inner) = parse_paren_option(&opt, &["ltolerance", "ltol"]) {
            o.ltol = inner.trim().parse().unwrap_or(1e-8);
        } else if let Some(inner) = parse_paren_option(&opt, &["protect"]) {
            o.protect = inner.trim().parse::<usize>().unwrap_or(1).max(1);
        } else if let Some(inner) = parse_paren_option(&opt, &["initialize", "init"]) {
            let il = inner.trim().to_ascii_lowercase();
            if il.starts_with("rand") {
                o.init = "random".to_string();
            } else if let Some(rest_f) = inner.trim().strip_prefix("from(").and_then(|s| s.strip_suffix(')')) {
                o.init = "from".to_string();
                o.init_mat = Some(rest_f.split(',').next().unwrap_or("").trim().to_string());
            } else {
                o.init = "classical".to_string();
            }
        } else if low.starts_with("noplot") {
            o.noplot = true;
        } else if low == "std" || low.starts_with("std(") || low == "unit" || low.starts_with("unit(") {
            o.std_vars = true;
        } else if low.starts_with("addconst") {
            o.addconstant = true;
        } else if low == "force" || low == "fo" {
            o.force = true;
        }
    }
    if o.method.is_empty() {
        if !o.loss.is_empty() || !o.transform.is_empty() {
            o.method = "modern".into();
        } else {
            o.method = "classical".into();
        }
    }
    if o.method.starts_with("non") {
        o.method = "nonmetric".into();
    } else if o.method.starts_with("mod") {
        o.method = "modern".into();
    } else {
        o.method = "classical".into();
    }
    if o.loss.is_empty() && o.method != "classical" {
        o.loss = "stress".into();
    }
    if o.transform.is_empty() {
        if o.method == "nonmetric" {
            o.transform = "monotonic".into();
        } else if o.method == "modern" {
            o.transform = "identity".into();
        }
    }
    if o.method == "nonmetric" {
        o.loss = "stress".into();
        o.transform = "monotonic".into();
    }
    o
}

#[allow(clippy::too_many_arguments)]
fn fit_mds_core(
    interp: &mut Interpreter,
    cmd: &str,
    dist: Mat,
    weights: Mat,
    obs_names: Vec<String>,
    obs_indices: Vec<usize>,
    measure: String,
    dtype: String,
    opts: &MdsOptions,
    long: bool,
    ids: Vec<String>,
) -> Result<MdsFit, String> {
    let n = dist.len();
    let d = opts.dim.min(n.saturating_sub(1)).max(1);
    let (eigvals, eigvecs, class_cfg, mardia1, mardia2, positive, addcons) =
        classical_mds(&dist, d, opts.addconstant);

    let (mut config, disparities, critval, alpha, ic, converged) = if opts.method == "classical" {
        (class_cfg.clone(), None, 0.0, 1.0, 0, true)
    } else {
        let mut best: Option<(Mat, Mat, f64, f64, usize, bool)> = None;
        let runs = opts.protect;
        for run in 0..runs {
            let init_y = if run == 0 && opts.init == "from" {
                if let Some(ref mname) = opts.init_mat {
                    let raw = parse_matrix_arg(interp, mname)?;
                    if raw.len() == n && raw.first().map_or(0, Vec::len) == d {
                        raw
                    } else {
                        return Err(rc_err(503, format!("initialize(from({mname})) must be {n} x {d}")));
                    }
                } else {
                    class_cfg.clone()
                }
            } else if run == 0 && opts.init == "classical" {
                class_cfg.clone()
            } else {
                // Random start scaled to typical dissimilarity
                let mean_d = {
                    let mut s = 0.0;
                    let mut cnt = 0usize;
                    for i in 0..n {
                        for j in (i + 1)..n {
                            s += dist[i][j];
                            cnt += 1;
                        }
                    }
                    if cnt > 0 { s / cnt as f64 } else { 1.0 }
                };
                let mut y = zeros(n, d);
                for i in 0..n {
                    for k in 0..d {
                        let u = (interp.rng_state.borrow_mut().next_u64() as f64) / (u64::MAX as f64) - 0.5;
                        y[i][k] = u * mean_d;
                    }
                }
                y
            };
            let res = run_modern_mds(
                &dist,
                &weights,
                d,
                &opts.loss,
                &opts.transform,
                &init_y,
                opts.max_iter,
                opts.tol,
                opts.ltol,
            );
            if best.as_ref().is_none_or(|b| res.2 < b.2) {
                best = Some(res);
            }
        }
        let (y, disp, cv, al, iters, conv) = best.unwrap();
        let disp_opt = if opts.transform.starts_with("mono") || opts.transform.starts_with("pow") {
            Some(disp)
        } else {
            None
        };
        (y, disp_opt, cv, al, iters, conv)
    };

    // Apply normalization
    if opts.normalize == "classical" && opts.method != "classical" {
        config = normalize_procrustes(&config, &class_cfg);
    } else if opts.normalize == "target" {
        if let Some(ref mname) = opts.norm_target {
            let tgt = parse_matrix_arg(interp, mname)?;
            config = normalize_procrustes(&config, &tgt);
        }
    } else {
        config = normalize_principal(&config);
    }

    Ok(MdsFit {
        cmd: cmd.to_string(),
        method: opts.method.clone(),
        measure,
        dtype,
        s2d: opts.s2d.clone(),
        loss: opts.loss.clone(),
        transform: opts.transform.clone(),
        normalize: opts.normalize.clone(),
        init: opts.init.clone(),
        n,
        dim: d,
        obs_names,
        obs_indices,
        dist,
        disparities,
        weights,
        eigvals,
        config,
        eigvecs,
        mardia1,
        mardia2,
        addcons,
        alpha,
        critval,
        positive,
        ic,
        converged,
        long,
        ids,
    })
}

fn mds_store(interp: &mut Interpreter, fit: &MdsFit, cmdline: &str) {
    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String(fit.cmd.clone()));
    e.insert("cmdline".into(), Cell::String(cmdline.into()));
    e.insert("N".into(), Cell::Number(fit.n as f64));
    e.insert("p".into(), Cell::Number(fit.dim as f64));
    e.insert("np".into(), Cell::Number(fit.positive as f64));
    e.insert("mardia1".into(), Cell::Number(fit.mardia1));
    e.insert("mardia2".into(), Cell::Number(fit.mardia2));
    e.insert("addcons".into(), Cell::Number(fit.addcons));
    e.insert("critval".into(), Cell::Number(fit.critval));
    e.insert("ic".into(), Cell::Number(fit.ic as f64));
    e.insert("rc".into(), Cell::Number(0.0));
    e.insert("converged".into(), Cell::Number(if fit.converged { 1.0 } else { 0.0 }));
    if fit.transform.starts_with("pow") {
        e.insert("alpha".into(), Cell::Number(fit.alpha));
    }
    e.insert(
        "method".into(),
        Cell::String(if fit.method == "classical" { "classical".into() } else { "modern".into() }),
    );
    if fit.method == "nonmetric" {
        e.insert("method2".into(), Cell::String("nonmetric".into()));
    }
    e.insert("loss".into(), Cell::String(fit.loss.clone()));
    e.insert("tfunction".into(), Cell::String(fit.transform.clone()));
    e.insert("dtype".into(), Cell::String(fit.dtype.clone()));
    if fit.dtype == "similarity" {
        e.insert("s2d".into(), Cell::String(fit.s2d.clone()));
    }
    e.insert("measure".into(), Cell::String(fit.measure.clone()));
    e.insert("norm".into(), Cell::String(fit.normalize.clone()));
    e.insert("init".into(), Cell::String(fit.init.clone()));
    e.insert(
        "properties".into(),
        Cell::String(if fit.method == "classical" { "nob noV eigen".into() } else { "nob noV".into() }),
    );
    e.insert("predict".into(), Cell::String("mdspredict".into()));
    e.insert("estat_cmd".into(), Cell::String("mds_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    let k = fit.eigvals.len();
    interp.e_matrices.insert("Ev".into(), to_stata_matrix(1, k, std::slice::from_ref(&fit.eigvals)));
    // Stata stores the configuration coordinates in e(Y).
    let mut sy = to_stata_matrix(fit.n, fit.dim, &fit.config);
    if !fit.obs_names.is_empty() {
        sy.row_names = fit.obs_names.clone();
    }
    sy.col_names = (0..fit.dim).map(|j| format!("Dim{}", j + 1)).collect();
    interp.e_matrices.insert("Y".into(), sy);
    let mut sd = to_stata_matrix(fit.n, fit.n, &fit.dist);
    if !fit.obs_names.is_empty() {
        sd.row_names = fit.obs_names.clone();
        sd.col_names = fit.obs_names.clone();
    }
    interp.e_matrices.insert("D".into(), sd);
    interp.e_matrices.insert("W".into(), to_stata_matrix(fit.n, fit.n, &fit.weights));
    if let Some(ref disp) = fit.disparities {
        interp.e_matrices.insert("Disparities".into(), to_stata_matrix(fit.n, fit.n, disp));
    }
    if !fit.obs_indices.is_empty() {
        if let Some(ds) = interp.dataset.as_ref() {
            let mut mask = vec![false; ds.row_count()];
            for &r in &fit.obs_indices {
                if r < mask.len() {
                    mask[r] = true;
                }
            }
            interp.e_sample = Some(mask);
        }
    }
    interp.mv_state.last_mds = Some(fit.clone());
}

fn print_mds_fit(fit: &MdsFit, quiet: bool, neigen: usize, label: &str) {
    if quiet {
        return;
    }
    if fit.method == "classical" {
        println!("Classical metric multidimensional scaling");
    } else if fit.method == "nonmetric" {
        println!("Modern multidimensional scaling (nonmetric)");
    } else {
        println!("Modern multidimensional scaling");
    }
    println!("{label}");
    if fit.dtype == "similarity" {
        let conv = if fit.s2d.starts_with("onem") {
            "1 - similarity"
        } else {
            "sqrt(2(1-similarity))"
        };
        println!("Dissimilarity: {conv}");
    }
    println!("                                                    Number of obs        = {:>10}", fit.n);
    if fit.method == "classical" {
        println!("          Eigenvalues > 0          = {:>10}     Mardia fit measure 1 = {:>10.4}", fit.positive, fit.mardia1);
        println!("          Retained dimensions      = {:>10}     Mardia fit measure 2 = {:>10.4}", fit.dim, fit.mardia2);
        println!();
        let total_abs: f64 = fit.eigvals.iter().map(|v| v.abs()).sum();
        let total_sq: f64 = fit.eigvals.iter().map(|v| v * v).sum();
        let mut cum_p = 0.0;
        let mut cum_s = 0.0;
        println!("                                      abs(eigenvalue)            (eigenvalue)^2");
        println!("         Dimension     Eigenvalue     Percent   Cumul.           Percent   Cumul.");
        for (k, &ev) in fit.eigvals.iter().enumerate().take(neigen) {
            let p = if total_abs > 0.0 { ev.abs() / total_abs * 100.0 } else { 0.0 };
            let sq = if total_sq > 0.0 { ev * ev / total_sq * 100.0 } else { 0.0 };
            cum_p += p;
            cum_s += sq;
            println!(
                "         {:>9}   {:>12.5}     {:>7.2}  {:>7.2}           {:>7.2}  {:>7.2}",
                k + 1, ev, p, cum_p, sq, cum_s
            );
        }
    } else {
        println!("          Loss criterion: {:<10}                Dimensions           = {:>10}", fit.loss, fit.dim);
        println!("          Transformation: {:<10}                Loss criterion       = {:>10.6}", fit.transform, fit.critval);
        println!("          Normalization:  {:<10}                Iterations           = {:>10}", fit.normalize, fit.ic);
        if fit.transform.starts_with("pow") {
            println!("          Power alpha:    {:>10.4}", fit.alpha);
        }
    }
}

pub(super) fn exec_mds_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let opts = parse_common_mds_options(options);
    let idvar = opts.id1.clone().ok_or_else(|| rc_err(198, "option id() is required"))?;
    let (names, obs_indices, rows) = {
        let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        let cols = expand_varlist_columns(ds, &var_part)?;
        if cols.is_empty() {
            return Err(rc_err(100, "varlist required"));
        }
        let idcol = ds.column_index(&idvar)?;
        let mask = interp.selected_mask(ds, &qualifiers)?;
        let mut names = Vec::new();
        let mut obs_idx = Vec::new();
        let mut rows: Vec<Vec<f64>> = Vec::new();
        for r in 0..ds.row_count() {
            if !mask[r] {
                continue;
            }
            let id = match &ds.rows[r][idcol] {
                Cell::Number(v) => format!("{}", v),
                Cell::String(s) => s.trim().to_string(),
                _ => continue,
            };
            let mut vals = Vec::with_capacity(cols.len());
            let mut ok = true;
            for &c in &cols {
                if let Some(v) = ds.rows[r][c].as_number() {
                    vals.push(v);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                names.push(id);
                obs_idx.push(r);
                rows.push(vals);
            }
        }
        (names, obs_idx, rows)
    };
    let n = rows.len();
    if n < 2 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let mut data = rows;
    if opts.std_vars {
        for j in 0..data[0].len() {
            let m: f64 = data.iter().map(|r| r[j]).sum::<f64>() / n as f64;
            let sd: f64 = (data.iter().map(|r| (r[j] - m).powi(2)).sum::<f64>() / (n as f64 - 1.0)).sqrt();
            for r in &mut data {
                r[j] = if sd > 0.0 { (r[j] - m) / sd } else { 0.0 };
            }
        }
    }
    let mut dist = zeros(n, n);
    let sim = is_similarity(&opts.measure);
    if sim {
        let mut simmat = zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                simmat[i][j] = if i == j { 1.0 } else { pair_dist(&data[i], &data[j], &opts.measure) };
            }
        }
        for i in 0..n {
            for j in 0..n {
                dist[i][j] = if i == j {
                    0.0
                } else if opts.s2d.starts_with("onem") {
                    (1.0 - simmat[i][j]).max(0.0)
                } else {
                    (simmat[i][i] + simmat[j][j] - 2.0 * simmat[i][j]).max(0.0).sqrt()
                };
            }
        }
    } else {
        for i in 0..n {
            for j in (i + 1)..n {
                let d = pair_dist(&data[i], &data[j], &opts.measure);
                dist[i][j] = d;
                dist[j][i] = d;
            }
        }
    }
    let weights = unit_weights(n);
    let dtype = if sim { "similarity".to_string() } else { "dissimilarity".to_string() };
    let fit = fit_mds_core(
        interp,
        "mds",
        dist,
        weights,
        names,
        obs_indices,
        opts.measure.clone(),
        dtype,
        &opts,
        false,
        vec![idvar],
    )?;
    mds_store(interp, &fit, &format!("mds {rest}"));
    let label = if sim {
        format!("Similarity: {}, computed on variables", opts.measure)
    } else {
        format!("Dissimilarity: {}, computed on variables", opts.measure)
    };
    print_mds_fit(&fit, quiet, opts.neigen, &label);
    if !opts.noplot {
        super::mv_cmds::exec_mv_plot(interp, "mdsconfig", "", true)?;
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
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
) -> Result<(Vec<String>, Mat, Mat), String> {
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let dcol = ds.column_index(depvar)?;
    let c1 = ds.column_index(id1)?;
    let c2 = ds.column_index(id2)?;
    let wcol = match weight {
        Some((_, v)) => Some(ds.column_index(v)?),
        None => None,
    };
    let mask = interp.selected_mask(ds, qualifiers)?;
    let mut obj_names: Vec<String> = Vec::new();
    let mut entries: Vec<(String, String, f64, f64)> = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let a = match &ds.rows[r][c1] {
            Cell::Number(v) => format!("{}", v),
            Cell::String(s) => s.clone(),
            _ => continue,
        };
        let b = match &ds.rows[r][c2] {
            Cell::Number(v) => format!("{}", v),
            Cell::String(s) => s.clone(),
            _ => continue,
        };
        let Some(val) = ds.rows[r][dcol].as_number() else { continue; };
        let w = if let Some(wc) = wcol {
            match ds.rows[r][wc].as_number() {
                Some(v) if v >= 0.0 => v,
                _ => continue,
            }
        } else {
            1.0
        };
        if !obj_names.contains(&a) {
            obj_names.push(a.clone());
        }
        if !obj_names.contains(&b) {
            obj_names.push(b.clone());
        }
        entries.push((a, b, val, w));
    }
    obj_names.sort_by(|a, b| match (a.parse::<f64>(), b.parse::<f64>()) {
        (Ok(x), Ok(y)) => x.total_cmp(&y),
        _ => a.cmp(b),
    });
    let n = obj_names.len();
    let mut sum_v = zeros(n, n);
    let mut sum_w = zeros(n, n);
    let mut cnt = vec![vec![0usize; n]; n];
    let mut simdiag = vec![1.0; n];
    for (a, b, val, w) in &entries {
        let i = obj_names.iter().position(|x| x == a).unwrap();
        let j = obj_names.iter().position(|x| x == b).unwrap();
        if i == j {
            if similarity && (val - 1.0).abs() > 1e-6 && !force {
                return Err(rc_err(198, "objects should have unit similarity to themselves"));
            }
            simdiag[i] = *val;
        } else {
            if cnt[i][j] > 0 && !force {
                return Err(rc_err(198, "multiple measurements for pair"));
            }
            sum_v[i][j] += *val * *w;
            sum_w[i][j] += *w;
            cnt[i][j] += 1;
        }
    }
    let mut dist = zeros(n, n);
    let mut wmat = zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            let total_w = sum_w[i][j] + sum_w[j][i];
            if total_w <= 0.0 {
                if !force {
                    return Err(rc_err(198, "missing proximity pair"));
                }
                continue;
            }
            let v = (sum_v[i][j] + sum_v[j][i]) / total_w;
            let d = if similarity {
                if s2d.starts_with("onem") {
                    1.0 - v
                } else {
                    (simdiag[i] + simdiag[j] - 2.0 * v).max(0.0).sqrt()
                }
            } else {
                v
            };
            dist[i][j] = d.max(0.0);
            dist[j][i] = d.max(0.0);
            wmat[i][j] = total_w;
            wmat[j][i] = total_w;
        }
    }
    Ok((obj_names, dist, wmat))
}

pub(super) fn exec_mdslong_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (main, qualifiers) = split_qualifiers(&main_nw)?;
    let depvar = main.split_whitespace().next().unwrap_or("").to_string();
    if depvar.is_empty() {
        return Err(rc_err(198, "mdslong requires depvar"));
    }
    let opts = parse_common_mds_options(options);
    let id1 = opts.id1.clone().ok_or_else(|| rc_err(198, "option id(var1 var2) is required"))?;
    let id2 = opts.id2.clone().ok_or_else(|| rc_err(198, "option id(var1 var2) is required"))?;
    let similarity = opts.has_s2d;
    let (names, dist, wmat) = build_dist_matrix_from_long(
        interp,
        &depvar,
        &id1,
        &id2,
        &qualifiers,
        similarity,
        &opts.s2d,
        opts.force,
        weight.as_ref(),
    )?;
    let dtype = if similarity { "similarity".to_string() } else { "dissimilarity".to_string() };
    let fit = fit_mds_core(
        interp,
        "mdslong",
        dist,
        wmat,
        names,
        Vec::new(),
        if similarity { "similarity".into() } else { "dissimilarity".into() },
        dtype,
        &opts,
        true,
        vec![id1, id2],
    )?;
    mds_store(interp, &fit, &format!("mdslong {rest}"));
    let label = format!("{} variable: {depvar} in long format", if similarity { "Similarity" } else { "Dissimilarity" });
    print_mds_fit(&fit, quiet, opts.neigen, &label);
    if !opts.noplot {
        super::mv_cmds::exec_mv_plot(interp, "mdsconfig", "", true)?;
    }
    Ok(())
}

pub(super) fn exec_mdsmat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let matname = main.split_whitespace().next().unwrap_or("").to_string();
    if matname.is_empty() {
        return Err(rc_err(198, "mdsmat requires matrix name"));
    }
    let raw = parse_matrix_arg(interp, &matname)?;
    let sm = interp.matrices.get(&matname).cloned();
    let opts = parse_common_mds_options(options);
    let r_raw = raw.len();
    let c_raw = raw.first().map_or(0, Vec::len);
    let is_square = r_raw == c_raw;
    let shape = opts.shape.as_str();
    let strict = shape == "llower" || shape == "uupper";
    let (n, mut d) = if shape == "full" || (is_square && (shape == "lower" || shape == "upper")) {
        if !is_square {
            return Err(rc_err(503, "matrix must be square"));
        }
        let mut mat = zeros(r_raw, r_raw);
        for i in 0..r_raw {
            for j in 0..r_raw {
                let v = if shape == "lower" {
                    if j <= i { raw[i][j] } else { raw[j][i] }
                } else if shape == "upper" {
                    if j >= i { raw[i][j] } else { raw[j][i] }
                } else {
                    raw[i][j]
                };
                mat[i][j] = v;
            }
        }
        (r_raw, mat)
    } else {
        let len = r_raw * c_raw;
        let p = if strict {
            ((1.0 + 8.0 * len as f64).sqrt() + 1.0) / 2.0
        } else {
            ((8.0 * len as f64 + 1.0).sqrt() - 1.0) / 2.0
        };
        let n = p.round() as usize;
        let expected_len = if strict {
            n.saturating_mul(n.saturating_sub(1)) / 2
        } else {
            n.saturating_mul(n + 1) / 2
        };
        if n < 2 || len != expected_len {
            return Err(rc_err(503, "matrix is not a valid triangular vector"));
        }
        let mut mat = zeros(n, n);
        let flat: Vec<f64> = raw.iter().flatten().copied().collect();
        let mut k = 0;
        if shape.starts_with('l') {
            for i in 0..n {
                let end = if strict { i } else { i + 1 };
                for j in 0..end {
                    let v = flat.get(k).copied().unwrap_or(0.0);
                    k += 1;
                    mat[i][j] = v;
                    mat[j][i] = v;
                }
            }
        } else {
            for i in 0..n {
                let start = if strict { i + 1 } else { i };
                for j in start..n {
                    let v = flat.get(k).copied().unwrap_or(0.0);
                    k += 1;
                    mat[i][j] = v;
                    mat[j][i] = v;
                }
            }
        }
        (n, mat)
    };
    let names: Vec<String> = if !opts.names_opt.is_empty() {
        opts.names_opt.clone()
    } else if let Some(m) = sm.as_ref().filter(|m| !m.row_names.is_empty()) {
        m.row_names.clone()
    } else {
        (1..=n).map(|i| format!("{}", i)).collect()
    };
    let similarity = opts.has_s2d;
    if similarity {
        if strict {
            for i in 0..n {
                d[i][i] = 1.0;
            }
        }
        let mut dist = zeros(n, n);
        for i in 0..n {
            for j in 0..n {
                if i == j {
                    dist[i][j] = 0.0;
                } else if opts.s2d.starts_with("onem") {
                    dist[i][j] = (1.0 - d[i][j]).max(0.0);
                } else {
                    dist[i][j] = (d[i][i] + d[j][j] - 2.0 * d[i][j]).max(0.0).sqrt();
                }
            }
        }
        d = dist;
    }
    let weights = unit_weights(n);
    let dtype = if similarity { "similarity".to_string() } else { "dissimilarity".to_string() };
    let fit = fit_mds_core(
        interp,
        "mdsmat",
        d,
        weights,
        names,
        Vec::new(),
        "matrix".into(),
        dtype,
        &opts,
        false,
        Vec::new(),
    )?;
    mds_store(interp, &fit, &format!("mdsmat {rest}"));
    print_mds_fit(&fit, quiet, opts.neigen, &format!("Dissimilarity matrix: {matname}"));
    if !opts.noplot {
        super::mv_cmds::exec_mv_plot(interp, "mdsconfig", "", true)?;
    }
    Ok(())
}

fn build_pairwise_dataset(fit: &MdsFit, newvars: &[String], stats: &[String], full: bool) -> Result<Dataset, String> {
    let fitted = dist_from_config(&fit.config);
    let disp = fit.disparities.as_ref().unwrap_or(&fit.dist);
    let mut i_col = Vec::new();
    let mut j_col = Vec::new();
    let mut stat_cols: Vec<Vec<Cell>> = vec![Vec::new(); newvars.len()];
    for i in 0..fit.n {
        let j_iter: Vec<usize> = if full {
            (0..fit.n).collect()
        } else {
            ((i + 1)..fit.n).collect()
        };
        for j in j_iter {
            i_col.push(Cell::Number((i + 1) as f64));
            j_col.push(Cell::Number((j + 1) as f64));
            for (si, st) in stats.iter().enumerate().take(newvars.len()) {
                let v = match st.as_str() {
                    "disparities" | "d_hat" | "dhat" => disp[i][j],
                    "dissimilarities" | "dissim" => fit.dist[i][j],
                    "distances" | "eudist" | "config" => fitted[i][j],
                    "residuals" | "resid" => disp[i][j] - fitted[i][j],
                    "weights" | "weight" => fit.weights[i][j],
                    _ => fitted[i][j],
                };
                stat_cols[si].push(Cell::Number(v));
            }
        }
    }
    let mut ds = Dataset::empty();
    ds.rows = vec![Vec::new(); i_col.len()];
    ds.add_variable("_id1".into(), VariableType::Long, i_col)?;
    ds.add_variable("_id2".into(), VariableType::Long, j_col)?;
    for (si, nv) in newvars.iter().enumerate() {
        ds.add_variable(nv.clone(), VariableType::Float, stat_cols[si].clone())?;
    }
    Ok(ds)
}

pub(super) fn exec_mds_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_mds.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut raw_names = split_names(&spec);
    while !raw_names.is_empty() {
        let low = raw_names[0].to_ascii_lowercase();
        if matches!(low.as_str(), "double" | "float" | "byte" | "int" | "long") {
            raw_names.remove(0);
        } else {
            break;
        }
    }
    if raw_names.is_empty() {
        return Err(rc_err(198, "predict requires new variables"));
    }
    let mut is_config = false;
    let mut pairwise_stats: Vec<String> = Vec::new();
    let mut saving_file: Option<String> = None;
    let mut full = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["config", "conf"]) {
            is_config = true;
            let _ = inner;
        } else if low == "config" || low == "configuration" {
            is_config = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["pairwise", "pair"]) {
            pairwise_stats = inner.split_whitespace().map(|s| s.to_ascii_lowercase()).collect();
        } else if let Some(inner) = parse_paren_option(&opt, &["saving", "sav", "sa"]) {
            let fname = strip_quotes(inner.split(',').next().unwrap_or("").trim()).to_string();
            saving_file = Some(fname);
        } else if low == "full" {
            full = true;
        }
    }
    let newvars = if raw_names.len() == 1 && raw_names[0].ends_with('*') {
        let prefix = raw_names[0].trim_end_matches('*');
        let cnt = if is_config { fit.dim } else { pairwise_stats.len().max(1) };
        (1..=cnt).map(|i| format!("{prefix}{i}")).collect()
    } else {
        raw_names
    };

    if is_config {
        if let Some(fname) = saving_file {
            let mut ds_out = Dataset::empty();
            ds_out.rows = vec![Vec::new(); fit.n];
            let names_col: Vec<Cell> = fit.obs_names.iter().map(|s| Cell::String(s.clone())).collect();
            ds_out.add_variable("id".into(), VariableType::FixedString(32), names_col)?;
            for (k, nv) in newvars.iter().enumerate().take(fit.dim) {
                let vals: Vec<Cell> = (0..fit.n).map(|i| Cell::Number(fit.config[i][k])).collect();
                ds_out.add_variable(nv.clone(), VariableType::Float, vals)?;
            }
            let mut pth = interp.resolve_path(&fname)?;
            if pth.extension().is_none() {
                pth.set_extension("dta");
            }
            ds_out.to_dta(&pth)?;
            return Ok(());
        }
        let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        let mask = interp.selected_mask(ds, &qualifiers)?;
        let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; newvars.len()];
        if !fit.obs_indices.is_empty() {
            for (pos, &r) in fit.obs_indices.iter().enumerate() {
                if r < ds.row_count() && mask[r] {
                    for k in 0..newvars.len().min(fit.dim) {
                        cols[k][r] = Cell::Number(fit.config[pos][k]);
                    }
                }
            }
        } else {
            for r in 0..ds.row_count().min(fit.n) {
                if mask[r] {
                    for k in 0..newvars.len().min(fit.dim) {
                        cols[k][r] = Cell::Number(fit.config[r][k]);
                    }
                }
            }
        }
        let ds_mut = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        for (k, nv) in newvars.iter().enumerate() {
            ds_mut.add_variable(nv.clone(), VariableType::Float, cols[k].clone())?;
        }
        return Ok(());
    }

    // Pairwise predictions
    if pairwise_stats.is_empty() {
        pairwise_stats = vec!["distances".into(), "residuals".into()];
    }
    if let Some(fname) = saving_file {
        let ds_out = build_pairwise_dataset(&fit, &newvars, &pairwise_stats, full)?;
        let mut pth = interp.resolve_path(&fname)?;
        if pth.extension().is_none() {
            pth.set_extension("dta");
        }
        ds_out.to_dta(&pth)?;
        return Ok(());
    }
    // Without saving(): add pairwise stats matched on (id1, id2) for mdslong
    if fit.ids.len() == 2 {
        let fitted = dist_from_config(&fit.config);
        let disp = fit.disparities.as_ref().unwrap_or(&fit.dist);
        let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        let mask = interp.selected_mask(ds, &qualifiers)?;
        let c1 = ds.column_index(&fit.ids[0])?;
        let c2 = ds.column_index(&fit.ids[1])?;
        let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; newvars.len()];
        for r in 0..ds.row_count() {
            if !mask[r] {
                continue;
            }
            let a = match &ds.rows[r][c1] { Cell::Number(v) => format!("{}", v), Cell::String(s) => s.clone(), _ => continue };
            let b = match &ds.rows[r][c2] { Cell::Number(v) => format!("{}", v), Cell::String(s) => s.clone(), _ => continue };
            if let (Some(i), Some(j)) = (fit.obs_names.iter().position(|x| x == &a), fit.obs_names.iter().position(|x| x == &b)) {
                for (si, st) in pairwise_stats.iter().enumerate().take(newvars.len()) {
                    let v = match st.as_str() {
                        "disparities" | "d_hat" | "dhat" => disp[i][j],
                        "dissimilarities" | "dissim" => fit.dist[i][j],
                        "distances" | "eudist" | "config" => fitted[i][j],
                        "residuals" | "resid" => disp[i][j] - fitted[i][j],
                        "weights" | "weight" => fit.weights[i][j],
                        _ => fitted[i][j],
                    };
                    cols[si][r] = Cell::Number(v);
                }
            }
        }
        let ds_mut = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        for (si, nv) in newvars.iter().enumerate() {
            ds_mut.add_variable(nv.clone(), VariableType::Float, cols[si].clone())?;
        }
        Ok(())
    } else {
        Err(rc_err(198, "saving() is required for pairwise predictions after mds/mdsmat"))
    }
}

fn pearson_corr(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    if n < 2 {
        return f64::NAN;
    }
    let mx: f64 = x.iter().sum::<f64>() / n as f64;
    let my: f64 = y.iter().sum::<f64>() / n as f64;
    let mut num = 0.0;
    let mut dx = 0.0;
    let mut dy = 0.0;
    for i in 0..n {
        let a = x[i] - mx;
        let b = y[i] - my;
        num += a * b;
        dx += a * a;
        dy += b * b;
    }
    if dx > 0.0 && dy > 0.0 { num / (dx * dy).sqrt() } else { f64::NAN }
}

fn average_ranks(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| x[a].total_cmp(&x[b]));
    let mut r = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (x[idx[j]] - x[idx[i]]).abs() <= 1e-12 {
            j += 1;
        }
        let avg = 0.5 * ((i + 1) + j) as f64;
        for k in i..j {
            r[idx[k]] = avg;
        }
        i = j;
    }
    r
}

fn quantile_linear(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let pos = q * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let frac = pos - lo as f64;
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

pub(super) fn exec_mds_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_mds.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, _opts) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    let fitted = dist_from_config(&fit.config);
    let disp = fit.disparities.as_ref().unwrap_or(&fit.dist);

    if low.starts_with("config") {
        if !quiet {
            println!("Configuration");
            print!("{:>16}", "Object");
            for k in 0..fit.dim {
                print!("{:>12}", format!("Dim{}", k + 1));
            }
            println!();
            for i in 0..fit.n {
                print!("{:>16}", fit.obs_names.get(i).map(|s| s.as_str()).unwrap_or(""));
                for k in 0..fit.dim {
                    print!("{:>12.6}", fit.config[i][k]);
                }
                println!();
            }
        }
        return Ok(());
    }
    if low.starts_with("stress") {
        let mut per_obj = vec![vec![0.0]; fit.n];
        let mut num_tot = 0.0;
        let mut den_tot = 0.0;
        for i in 0..fit.n {
            let mut ni = 0.0;
            let mut di = 0.0;
            for j in 0..fit.n {
                if i == j {
                    continue;
                }
                let wij = fit.weights[i][j];
                let dif = fitted[i][j] - disp[i][j];
                ni += wij * dif * dif;
                di += wij * fitted[i][j] * fitted[i][j];
            }
            per_obj[i][0] = if di > 0.0 { (ni / di).sqrt() } else { 0.0 };
            num_tot += ni;
            den_tot += di;
        }
        let tot = if den_tot > 0.0 { (num_tot / den_tot).sqrt() } else { 0.0 };
        if !quiet {
            println!("Kruskal stress (total = {:.4})", tot);
            for i in 0..fit.n {
                println!("  {:>16}  {:>8.4}", fit.obs_names[i], per_obj[i][0]);
            }
        }
        let mut sm = to_stata_matrix(fit.n, 1, &per_obj);
        sm.row_names = fit.obs_names.clone();
        sm.col_names = vec!["Kruskal".into()];
        interp.r_matrices.insert("S".into(), sm);
        interp.r_matrices.insert("T".into(), to_stata_matrix(1, 1, &[vec![tot]]));
        return Ok(());
    }
    if low.starts_with("corr") {
        let mut rmat = zeros(fit.n, 3);
        let mut all_d = Vec::new();
        let mut all_f = Vec::new();
        for i in 0..fit.n {
            let mut xd = Vec::new();
            let mut yf = Vec::new();
            for j in 0..fit.n {
                if i != j {
                    xd.push(disp[i][j]);
                    yf.push(fitted[i][j]);
                    if j > i {
                        all_d.push(disp[i][j]);
                        all_f.push(fitted[i][j]);
                    }
                }
            }
            let pr = pearson_corr(&xd, &yf);
            let sr = pearson_corr(&average_ranks(&xd), &average_ranks(&yf));
            rmat[i] = vec![xd.len() as f64, pr, sr];
        }
        let tp = pearson_corr(&all_d, &all_f);
        let ts = pearson_corr(&average_ranks(&all_d), &average_ranks(&all_f));
        if !quiet {
            println!("Correlations between dissimilarities and fitted distances");
            println!("  {:>16}    {:>6}  {:>10}  {:>10}", "Object", "N", "Pearson", "Spearman");
            for i in 0..fit.n {
                println!("  {:>16}    {:>6.0}  {:>10.4}  {:>10.4}", fit.obs_names[i], rmat[i][0], rmat[i][1], rmat[i][2]);
            }
            println!("  {:>16}    {:>6}  {:>10.4}  {:>10.4}", "Total", all_d.len(), tp, ts);
        }
        let mut rsm = to_stata_matrix(fit.n, 3, &rmat);
        rsm.row_names = fit.obs_names.clone();
        rsm.col_names = vec!["N".into(), "Pearson".into(), "Spearman".into()];
        interp.r_matrices.insert("R".into(), rsm);
        interp.r_matrices.insert("T".into(), to_stata_matrix(1, 3, &[vec![all_d.len() as f64, tp, ts]]));
        return Ok(());
    }
    if low.starts_with("quant") {
        let mut qmat = zeros(fit.n, 6);
        let mut all_r = Vec::new();
        for i in 0..fit.n {
            let mut vals: Vec<f64> = (0..fit.n).filter(|&j| j != i).map(|j| disp[i][j] - fitted[i][j]).collect();
            vals.sort_by(|a, b| a.total_cmp(b));
            qmat[i] = vec![
                vals.len() as f64,
                quantile_linear(&vals, 0.0),
                quantile_linear(&vals, 0.25),
                quantile_linear(&vals, 0.50),
                quantile_linear(&vals, 0.75),
                quantile_linear(&vals, 1.0),
            ];
            for j in (i + 1)..fit.n {
                all_r.push(disp[i][j] - fitted[i][j]);
            }
        }
        all_r.sort_by(|a, b| a.total_cmp(b));
        let trow = vec![
            all_r.len() as f64,
            quantile_linear(&all_r, 0.0),
            quantile_linear(&all_r, 0.25),
            quantile_linear(&all_r, 0.50),
            quantile_linear(&all_r, 0.75),
            quantile_linear(&all_r, 1.0),
        ];
        if !quiet {
            println!("Quantiles of residuals (disparity - distance)");
            println!("  {:>16}  {:>4}  {:>8}  {:>8}  {:>8}  {:>8}  {:>8}", "Object", "N", "min", "p25", "p50", "p75", "max");
            for i in 0..fit.n {
                println!(
                    "  {:>16}  {:>4.0}  {:>8.4}  {:>8.4}  {:>8.4}  {:>8.4}  {:>8.4}",
                    fit.obs_names[i], qmat[i][0], qmat[i][1], qmat[i][2], qmat[i][3], qmat[i][4], qmat[i][5]
                );
            }
        }
        let mut qsm = to_stata_matrix(fit.n, 6, &qmat);
        qsm.row_names = fit.obs_names.clone();
        qsm.col_names = vec!["N".into(), "min".into(), "p25".into(), "p50".into(), "p75".into(), "max".into()];
        interp.r_matrices.insert("Q".into(), qsm);
        interp.r_matrices.insert("T".into(), to_stata_matrix(1, 6, &[trow]));
        return Ok(());
    }
    if low.starts_with("summar") {
        if !quiet {
            println!("Estimation sample {} (N = {}, dim = {})", fit.cmd, fit.n, fit.dim);
        }
        return Ok(());
    }
    Err(rc_err(198, format!("estat {main} is not valid after mds")))
}
