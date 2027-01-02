#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]
//! Discriminant analysis commands: discrim lda/qda/logistic/knn, candisc,
//! and their postestimation.
//!
//! Reference:
//! - <https://www.stata.com/manuals/mvdiscrimknn.pdf>
//! - <https://www.stata.com/manuals/mvdiscrimlda.pdf>
//! - <https://www.stata.com/manuals/mvdiscrimqda.pdf>
//! - <https://www.stata.com/manuals/mvdiscrimlogistic.pdf>
//! - <https://www.stata.com/manuals/mvcandisc.pdf>
//! - <https://www.stata.com/manuals/mvdiscrimestat.pdf>

use super::*;
use crate::mv::*;
use crate::output::{print, println};
use crate::regression::chi2_sf;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct DiscrimTermSpec {
    pub src_var: String,
    pub is_factor: bool,
    pub no_base: bool,
    pub base_val: Option<f64>,
    pub level_val: Option<f64>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct DiscrimFit {
    pub cmd: String,
    pub kind: String,
    pub names: Vec<String>,
    pub terms: Vec<DiscrimTermSpec>,
    pub group_var: String,
    pub groups: Vec<f64>,
    pub group_names: Vec<String>,
    pub priors: Vec<f64>,
    pub prior_equal: bool,
    pub n: usize,
    pub total_w: f64,
    pub counts: Vec<usize>,
    pub counts_w: Vec<f64>,
    pub means: Vec<Vec<f64>>,
    pub total_cov: Mat,
    pub pooled_cov: Mat,
    pub group_cov: Vec<Mat>,
    pub obs_indices: Vec<usize>,
    pub obs_weights: Vec<f64>,
    pub group_assign: Vec<usize>,
    #[serde(with = "super::mv_cmds::opt_usize_vec_serde")]
    pub class_resub: Vec<Option<usize>>,
    #[serde(with = "super::mv_cmds::opt_usize_vec_serde")]
    pub class_loo: Vec<Option<usize>>,
    pub prob_resub: Vec<Vec<f64>>,
    pub prob_loo: Vec<Vec<f64>>,
    pub canon_eig: Vec<f64>,
    pub canon_corr: Vec<f64>,
    pub canon_const: Vec<f64>,
    pub canon_struct: Mat,
    pub canon_means: Mat,
    pub loadings_unstd: Mat,
    pub loadings_std: Mat,
    pub loadings_totalstd: Mat,
    pub knn_k: usize,
    pub knn_mahal: bool,
    pub knn_measure: String,
    pub knn_whiten: Option<Mat>,
    pub knn_ranges: Vec<f64>,
    pub sample_mask: Vec<bool>,
    pub ties: String,
    pub logistic_beta: Mat,
    pub train_rows: Vec<Vec<f64>>,
    pub train_groups: Vec<usize>,
}

fn parse_priors(spec: &str, counts_w: &[f64], total_w: f64) -> Result<(Vec<f64>, bool), String> {
    let low = spec.trim().to_ascii_lowercase();
    let k = counts_w.len();
    if low.is_empty() || low.starts_with("equal") || low == "e" {
        return Ok((vec![1.0 / k as f64; k], true));
    }
    if low.starts_with("prop") || low == "p" {
        return Ok((counts_w.iter().map(|&c| c / total_w.max(1e-30)).collect(), false));
    }
    let vals: Vec<f64> = low
        .split(|c: char| c.is_whitespace() || c == ',')
        .filter_map(|x| x.parse::<f64>().ok())
        .collect();
    if vals.len() == k {
        let s: f64 = vals.iter().sum();
        if s > 0.0 {
            return Ok((vals.iter().map(|v| v / s).collect(), false));
        }
    }
    Ok((vec![1.0 / k as f64; k], true))
}

fn group_label(ds: &Dataset, var: &str, val: f64) -> String {
    let key = if (val - val.round()).abs() < 1e-9 {
        format!("{}", val.round() as i64)
    } else {
        format!("{}", val)
    };
    super::coef_table::lookup_value_label(Some(ds), var, &key).unwrap_or(key)
}

fn fmt_level(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else {
        format!("{}", v)
    }
}

fn weighted_means_of(rows: &[Vec<f64>], weights: &[f64], p: usize) -> Vec<f64> {
    let mut m = vec![0.0; p];
    let mut sw = 0.0;
    for (r, &w) in rows.iter().zip(weights) {
        for j in 0..p {
            m[j] += w * r[j];
        }
        sw += w;
    }
    if sw > 0.0 {
        for v in &mut m {
            *v /= sw;
        }
    }
    m
}

fn weighted_covariance(rows: &[Vec<f64>], weights: &[f64], means: &[f64]) -> Mat {
    let p = means.len();
    let mut c = zeros(p, p);
    let mut sw = 0.0;
    for (r, &w) in rows.iter().zip(weights) {
        sw += w;
        for i in 0..p {
            let di = r[i] - means[i];
            for j in 0..p {
                c[i][j] += w * di * (r[j] - means[j]);
            }
        }
    }
    let den = (sw - 1.0).max(1.0);
    for i in 0..p {
        for j in 0..p {
            c[i][j] /= den;
        }
    }
    c
}

fn inv_sqrt_pd(cov: &Mat) -> Option<Mat> {
    let p = cov.len();
    let (evals, evecs) = eigen_symmetric(cov);
    let mut out = zeros(p, p);
    for k in 0..p {
        if evals[k] <= 1e-12 {
            continue;
        }
        let s = 1.0 / evals[k].sqrt();
        for i in 0..p {
            for j in 0..p {
                out[i][j] += evecs[i][k] * s * evecs[j][k];
            }
        }
    }
    Some(out)
}

/// Expand a varlist supporting `i.`, `ib#.`, `ibn.`, and continuous variables.
fn build_discrim_design(
    ds: &Dataset,
    var_part: &str,
    mask: &[bool],
    gcol: usize,
    wcol: Option<usize>,
) -> Result<(Vec<String>, Vec<DiscrimTermSpec>, Vec<usize>, Vec<Vec<f64>>, Vec<f64>, Vec<f64>), String> {
    // First pass: parse tokens into continuous vs factor specs
    enum RawTok {
        Cont(usize),
        Factor { col: usize, no_base: bool, base: Option<f64> },
    }
    let mut specs: Vec<RawTok> = Vec::new();
    let mut all_cols: Vec<usize> = Vec::new();
    for raw in var_part.split_whitespace() {
        let tok = raw.trim();
        if tok.is_empty() {
            continue;
        }
        if let Some((prefix, vspec)) = tok.split_once('.') {
            let pl = prefix.to_ascii_lowercase();
            let expanded = expand_varlist_columns(ds, vspec)?;
            if expanded.is_empty() {
                return Err(rc_err(111, format!("variable '{vspec}' not found")));
            }
            if pl == "c" {
                for c in expanded {
                    all_cols.push(c);
                    specs.push(RawTok::Cont(c));
                }
            } else {
                let no_base = pl == "ibn";
                let base = if let Some(b) = pl.strip_prefix("ib") {
                    if b == "n" || b.is_empty() { None } else { b.parse::<f64>().ok() }
                } else {
                    None
                };
                for c in expanded {
                    all_cols.push(c);
                    specs.push(RawTok::Factor { col: c, no_base, base });
                }
            }
        } else {
            let expanded = expand_varlist_columns(ds, tok)?;
            if expanded.is_empty() {
                return Err(rc_err(111, format!("variable '{tok}' not found")));
            }
            for c in expanded {
                all_cols.push(c);
                specs.push(RawTok::Cont(c));
            }
        }
    }
    if specs.is_empty() {
        return Err(rc_err(100, "varlist required"));
    }

    // Listwise complete observations
    let mut obs_indices = Vec::new();
    let mut raw_groups = Vec::new();
    let mut obs_weights = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let Some(gv) = ds.rows[r][gcol].as_number() else { continue; };
        let w = if let Some(wc) = wcol {
            match ds.rows[r][wc].as_number() {
                Some(v) if v > 0.0 && v.is_finite() => v,
                _ => continue,
            }
        } else {
            1.0
        };
        if all_cols.iter().any(|&c| ds.rows[r][c].as_number().is_none()) {
            continue;
        }
        obs_indices.push(r);
        raw_groups.push(gv);
        obs_weights.push(w);
    }
    if obs_indices.len() < 2 {
        return Err(rc_err(2001, "insufficient observations"));
    }

    // Build columns and term metadata
    let mut names = Vec::new();
    let mut terms = Vec::new();
    let mut cols_data: Vec<Vec<f64>> = Vec::new();
    for sp in specs {
        match sp {
            RawTok::Cont(c) => {
                let vn = ds.variables[c].name.clone();
                let vals: Vec<f64> = obs_indices.iter().map(|&r| ds.rows[r][c].as_number().unwrap()).collect();
                names.push(vn.clone());
                terms.push(DiscrimTermSpec {
                    src_var: vn,
                    is_factor: false,
                    no_base: false,
                    base_val: None,
                    level_val: None,
                });
                cols_data.push(vals);
            }
            RawTok::Factor { col, no_base, base } => {
                let vn = ds.variables[col].name.clone();
                let mut levels: Vec<f64> = obs_indices.iter().map(|&r| ds.rows[r][col].as_number().unwrap()).collect();
                levels.sort_by(|a, b| a.total_cmp(b));
                levels.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
                let chosen_base = if no_base {
                    None
                } else {
                    base.or_else(|| levels.first().copied())
                };
                for lv in levels {
                    if let Some(bv) = chosen_base {
                        if (lv - bv).abs() < 1e-12 {
                            continue;
                        }
                    }
                    let vals: Vec<f64> = obs_indices
                        .iter()
                        .map(|&r| {
                            let x = ds.rows[r][col].as_number().unwrap();
                            if (x - lv).abs() < 1e-12 { 1.0 } else { 0.0 }
                        })
                        .collect();
                    names.push(format!("{}.{}", fmt_level(lv), vn));
                    terms.push(DiscrimTermSpec {
                        src_var: vn.clone(),
                        is_factor: true,
                        no_base,
                        base_val: chosen_base,
                        level_val: Some(lv),
                    });
                    cols_data.push(vals);
                }
            }
        }
    }
    let p = cols_data.len();
    let n = obs_indices.len();
    let mut rows = vec![vec![0.0; p]; n];
    for j in 0..p {
        for i in 0..n {
            rows[i][j] = cols_data[j][i];
        }
    }
    Ok((names, terms, obs_indices, rows, raw_groups, obs_weights))
}

fn lda_scores(x: &[f64], means: &[Vec<f64>], inv: &Mat, priors: &[f64]) -> Vec<f64> {
    let k = means.len();
    let p = x.len();
    let mut scores = vec![0.0; k];
    for g in 0..k {
        let mu = &means[g];
        let mut mx = 0.0;
        let mut mm = 0.0;
        for i in 0..p {
            let mut v = 0.0;
            for j in 0..p {
                v += inv[i][j] * mu[j];
            }
            mx += x[i] * v;
            mm += mu[i] * v;
        }
        scores[g] = mx - 0.5 * mm + priors[g].max(1e-300).ln();
    }
    scores
}

fn qda_scores(x: &[f64], means: &[Vec<f64>], inv_cov: &[Mat], logdet: &[f64], priors: &[f64]) -> Vec<f64> {
    let k = means.len();
    let p = x.len();
    let mut scores = vec![0.0; k];
    for g in 0..k {
        let d: Vec<f64> = (0..p).map(|i| x[i] - means[g][i]).collect();
        let mut q = 0.0;
        for i in 0..p {
            for j in 0..p {
                q += d[i] * inv_cov[g][i][j] * d[j];
            }
        }
        scores[g] = -0.5 * logdet[g] - 0.5 * q + priors[g].max(1e-300).ln();
    }
    scores
}

fn argmax_with_ties(scores: &[f64], ties: &str, rng: &RefCell<crate::rng::Mt64>) -> Option<usize> {
    let best = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !best.is_finite() {
        return None;
    }
    let tied: Vec<usize> = scores
        .iter()
        .enumerate()
        .filter(|(_, &s)| (s - best).abs() <= 1e-10)
        .map(|(i, _)| i)
        .collect();
    if tied.len() == 1 || ties.starts_with("first") || ties.starts_with("nearest") {
        Some(tied[0])
    } else if ties.starts_with("random") {
        let idx = (rng.borrow_mut().next_u64() as usize) % tied.len();
        Some(tied[idx])
    } else {
        None
    }
}

fn softmax_probs(scores: &[f64]) -> Vec<f64> {
    let m = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let ex: Vec<f64> = scores.iter().map(|s| (s - m).exp()).collect();
    let sum: f64 = ex.iter().sum();
    if sum > 0.0 {
        ex.iter().map(|v| v / sum).collect()
    } else {
        vec![1.0 / scores.len() as f64; scores.len()]
    }
}

fn lda_predict_all(
    rows: &[Vec<f64>],
    means: &[Vec<f64>],
    inv: &Mat,
    priors: &[f64],
    ties: &str,
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let mut cls = Vec::with_capacity(rows.len());
    let mut probs = Vec::with_capacity(rows.len());
    for x in rows {
        let sc = lda_scores(x, means, inv, priors);
        cls.push(argmax_with_ties(&sc, ties, rng));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

fn qda_predict_all(
    rows: &[Vec<f64>],
    means: &[Vec<f64>],
    inv_cov: &[Mat],
    logdet: &[f64],
    priors: &[f64],
    ties: &str,
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let mut cls = Vec::with_capacity(rows.len());
    let mut probs = Vec::with_capacity(rows.len());
    for x in rows {
        let sc = qda_scores(x, means, inv_cov, logdet, priors);
        cls.push(argmax_with_ties(&sc, ties, rng));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

#[allow(clippy::too_many_arguments)]
fn lda_loo_predict(
    rows: &[Vec<f64>],
    weights: &[f64],
    groups: &[usize],
    k: usize,
    p: usize,
    priors_kind: &str,
    priors: &[f64],
    ties: &str,
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let n = rows.len();
    let mut cls = Vec::with_capacity(n);
    let mut probs = Vec::with_capacity(n);
    for i in 0..n {
        let mut sums = vec![vec![0.0; p]; k];
        let mut wcounts = vec![0.0; k];
        let mut tot_w = 0.0;
        for t in 0..n {
            if t == i {
                continue;
            }
            let g = groups[t];
            let w = weights[t];
            wcounts[g] += w;
            tot_w += w;
            for j in 0..p {
                sums[g][j] += w * rows[t][j];
            }
        }
        let means: Vec<Vec<f64>> = (0..k)
            .map(|g| {
                if wcounts[g] > 0.0 {
                    sums[g].iter().map(|v| v / wcounts[g]).collect()
                } else {
                    vec![0.0; p]
                }
            })
            .collect();
        let mut within = zeros(p, p);
        for t in 0..n {
            if t == i {
                continue;
            }
            let g = groups[t];
            let w = weights[t];
            for a in 0..p {
                let da = rows[t][a] - means[g][a];
                for b in 0..p {
                    within[a][b] += w * da * (rows[t][b] - means[g][b]);
                }
            }
        }
        let df = (tot_w - k as f64).max(1.0);
        for a in 0..p {
            for b in 0..p {
                within[a][b] /= df;
            }
        }
        let inv = inverse(&within).unwrap_or_else(|_| eye(p));
        let pr: Vec<f64> = if priors_kind == "equal" {
            vec![1.0 / k as f64; k]
        } else if priors_kind == "proportional" {
            wcounts.iter().map(|&c| c / tot_w.max(1e-30)).collect()
        } else {
            priors.to_vec()
        };
        let sc = lda_scores(&rows[i], &means, &inv, &pr);
        cls.push(argmax_with_ties(&sc, ties, rng));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

#[allow(clippy::too_many_arguments)]
fn qda_loo_predict(
    rows: &[Vec<f64>],
    weights: &[f64],
    groups: &[usize],
    k: usize,
    p: usize,
    priors_kind: &str,
    priors: &[f64],
    ties: &str,
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let n = rows.len();
    let mut cls = Vec::with_capacity(n);
    let mut probs = Vec::with_capacity(n);
    for i in 0..n {
        let mut group_rows: Vec<Vec<Vec<f64>>> = vec![Vec::new(); k];
        let mut group_w: Vec<Vec<f64>> = vec![Vec::new(); k];
        let mut wcounts = vec![0.0; k];
        let mut tot_w = 0.0;
        for t in 0..n {
            if t == i {
                continue;
            }
            let g = groups[t];
            group_rows[g].push(rows[t].clone());
            group_w[g].push(weights[t]);
            wcounts[g] += weights[t];
            tot_w += weights[t];
        }
        let mut means = Vec::with_capacity(k);
        let mut inv_cov = Vec::with_capacity(k);
        let mut logdet = Vec::with_capacity(k);
        for g in 0..k {
            let mu = weighted_means_of(&group_rows[g], &group_w[g], p);
            let cov = weighted_covariance(&group_rows[g], &group_w[g], &mu);
            let ld = log_det(&cov);
            means.push(mu);
            inv_cov.push(inverse(&cov).unwrap_or_else(|_| eye(p)));
            logdet.push(ld);
        }
        let pr: Vec<f64> = if priors_kind == "equal" {
            vec![1.0 / k as f64; k]
        } else if priors_kind == "proportional" {
            wcounts.iter().map(|&c| c / tot_w.max(1e-30)).collect()
        } else {
            priors.to_vec()
        };
        let sc = qda_scores(&rows[i], &means, &inv_cov, &logdet, &pr);
        cls.push(argmax_with_ties(&sc, ties, rng));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

fn compute_ranges(rows: &[Vec<f64>]) -> Vec<f64> {
    let p = rows.first().map_or(0, Vec::len);
    (0..p)
        .map(|j| {
            let mut mn = f64::INFINITY;
            let mut mx = f64::NEG_INFINITY;
            for r in rows {
                if r[j] < mn { mn = r[j]; }
                if r[j] > mx { mx = r[j]; }
            }
            if mx > mn { mx - mn } else { 0.0 }
        })
        .collect()
}

fn knn_distance(a: &[f64], b: &[f64], measure: &str, ranges: &[f64]) -> f64 {
    let l = measure.to_ascii_lowercase();
    if let Some(inner) = l.strip_prefix("l(").and_then(|s| s.strip_suffix(')')) {
        if let Ok(mp) = inner.trim().parse::<f64>() {
            if mp > 0.0 && mp.is_finite() {
                return a.iter().zip(b).map(|(x, y)| (x - y).abs().powf(mp)).sum::<f64>().powf(1.0 / mp);
            }
        }
    }
    if l == "l1" || l.starts_with("abs") || l == "manhattan" {
        a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum()
    } else if l == "linf" || l == "max" || l == "chebyshev" {
        a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
    } else if l.starts_with("canb") {
        a.iter()
            .zip(b)
            .map(|(x, y)| {
                let d = x.abs() + y.abs();
                if d > 0.0 { (x - y).abs() / d } else { 0.0 }
            })
            .sum()
    } else if l.starts_with("gower") {
        let mut num = 0.0;
        let mut den = 0.0;
        for i in 0..a.len() {
            let rng = ranges.get(i).copied().unwrap_or(0.0);
            if rng > 0.0 {
                num += (a[i] - b[i]).abs() / rng;
                den += 1.0;
            }
        }
        if den > 0.0 { num / den } else { 0.0 }
    } else if l.starts_with("corr") {
        let ma = a.iter().sum::<f64>() / a.len().max(1) as f64;
        let mb = b.iter().sum::<f64>() / b.len().max(1) as f64;
        let mut sxy = 0.0;
        let mut sxx = 0.0;
        let mut syy = 0.0;
        for i in 0..a.len() {
            let x = a[i] - ma;
            let y = b[i] - mb;
            sxy += x * y;
            sxx += x * x;
            syy += y * y;
        }
        if sxx > 0.0 && syy > 0.0 { 1.0 - sxy / (sxx * syy).sqrt() } else { 1.0 }
    } else if l.starts_with("cos") {
        // Uncentered cosine dissimilarity: 1 - x'y / (||x|| ||y||)
        let dot: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
        let na: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
        let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
        if na > 0.0 && nb > 0.0 { 1.0 - dot / (na * nb) } else { 1.0 }
    } else if l.starts_with("match") || l.starts_with("jacc") || l.starts_with("dice") {
        let mut aa = 0.0;
        let mut ab = 0.0;
        for i in 0..a.len() {
            let x = a[i] != 0.0;
            let y = b[i] != 0.0;
            if x && y { aa += 1.0; } else if x != y { ab += 1.0; }
        }
        if l.starts_with("jacc") {
            if aa + ab > 0.0 { 1.0 - aa / (aa + ab) } else { 1.0 }
        } else if l.starts_with("dice") {
            if 2.0 * aa + ab > 0.0 { 1.0 - 2.0 * aa / (2.0 * aa + ab) } else { 1.0 }
        } else if !a.is_empty() {
            ab / a.len() as f64
        } else {
            0.0
        }
    } else {
        a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt()
    }
}

#[allow(clippy::too_many_arguments)]
fn knn_predict(
    train: &[Vec<f64>],
    train_weights: &[f64],
    train_groups: &[usize],
    k: usize,
    k_groups: usize,
    priors: &[f64],
    test: &[Vec<f64>],
    loo: bool,
    measure: &str,
    ties: &str,
    whiten: Option<&Mat>,
    ranges: &[f64],
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let w_train: Vec<Vec<f64>> = if let Some(wm) = whiten {
        train.iter().map(|r| matvec(wm, r)).collect()
    } else {
        train.to_vec()
    };
    let w_test: Vec<Vec<f64>> = if let Some(wm) = whiten {
        test.iter().map(|r| matvec(wm, r)).collect()
    } else {
        test.to_vec()
    };
    let mut cls = Vec::with_capacity(test.len());
    let mut probs = Vec::with_capacity(test.len());
    for (ti, x) in w_test.iter().enumerate() {
        let mut ds: Vec<(f64, usize, f64)> = Vec::with_capacity(w_train.len());
        let mut group_n = vec![0.0; k_groups];
        for (j, y) in w_train.iter().enumerate() {
            let base_w = train_weights.get(j).copied().unwrap_or(1.0);
            let eff_w = if loo && ti == j {
                if base_w > 1.0 { base_w - 1.0 } else { continue; }
            } else {
                base_w
            };
            if eff_w <= 0.0 {
                continue;
            }
            group_n[train_groups[j]] += eff_w;
            let d = if whiten.is_some() {
                x.iter().zip(y).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt()
            } else {
                knn_distance(x, y, measure, ranges)
            };
            ds.push((d, j, eff_w));
        }
        ds.sort_by(|a, b| a.0.total_cmp(&b.0));
        if ds.is_empty() || k == 0 {
            cls.push(None);
            probs.push(vec![1.0 / k_groups as f64; k_groups]);
            continue;
        }
        // Find the k-th distance threshold using cumulative fweight.
        let mut cum_w = 0.0;
        let mut kth_d = ds.last().unwrap().0;
        for &(d, _, ew) in &ds {
            cum_w += ew;
            if cum_w >= k as f64 - 1e-12 {
                kth_d = d;
                break;
            }
        }
        // Include ALL neighbors tied at the k-th distance (Stata's exact kNN rule).
        let mut votes = vec![0.0; k_groups];
        let mut min_dist = vec![f64::INFINITY; k_groups];
        for &(d, j, ew) in &ds {
            if d > kth_d + 1e-12 {
                break;
            }
            let g = train_groups[j];
            votes[g] += ew;
            if d < min_dist[g] {
                min_dist[g] = d;
            }
        }
        // Stata Bayes posterior proportional to (votes[g] / n_g) * priors[g].
        let scores: Vec<f64> = (0..k_groups)
            .map(|g| if group_n[g] > 0.0 { (votes[g] / group_n[g]) * priors[g] } else { 0.0 })
            .collect();
        let best = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if best <= 0.0 {
            cls.push(None);
            probs.push(vec![1.0 / k_groups as f64; k_groups]);
            continue;
        }
        let tied: Vec<usize> = (0..k_groups).filter(|&g| (scores[g] - best).abs() < 1e-12).collect();
        let chosen = if tied.len() == 1 {
            Some(tied[0])
        } else if ties.starts_with("nearest") {
            let mut bd = f64::INFINITY;
            let mut bg = None;
            for &g in &tied {
                if min_dist[g] < bd {
                    bd = min_dist[g];
                    bg = Some(g);
                }
            }
            bg
        } else if ties.starts_with("first") {
            Some(tied[0])
        } else if ties.starts_with("random") {
            let idx = (rng.borrow_mut().next_u64() as usize) % tied.len();
            Some(tied[idx])
        } else {
            None
        };
        cls.push(chosen);
        let sum: f64 = scores.iter().sum();
        if sum > 0.0 {
            probs.push(scores.iter().map(|v| v / sum).collect());
        } else {
            probs.push(vec![1.0 / k_groups as f64; k_groups]);
        }
    }
    (cls, probs)
}

fn multinomial_logit_fit(
    x: &[Vec<f64>],
    weights: &[f64],
    groups: &[usize],
    k: usize,
    init: Option<&Mat>,
    max_iter: usize,
) -> (Mat, Mat) {
    let n = x.len();
    let p = x.first().map_or(0, Vec::len);
    let d = p + 1;
    let nm = k.saturating_sub(1);
    let mut beta = init.cloned().unwrap_or_else(|| zeros(nm, d));
    let mut last_inv_h = eye(nm * d);
    if nm == 0 {
        return (beta, last_inv_h);
    }
    for _it in 0..max_iter.min(200) {
        let mut grad = vec![0.0; nm * d];
        let mut hess = vec![vec![0.0; nm * d]; nm * d];
        for i in 0..n {
            let wi = weights[i];
            let mut z = vec![0.0; k];
            let row: Vec<f64> = std::iter::once(1.0).chain(x[i].iter().copied()).collect();
            for g in 0..nm {
                for j in 0..d {
                    z[g] += beta[g][j] * row[j];
                }
            }
            let m = z.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let ex: Vec<f64> = z.iter().map(|v| (v - m).exp()).collect();
            let sum: f64 = ex.iter().sum();
            let pr: Vec<f64> = ex.iter().map(|v| v / sum).collect();
            for g in 0..nm {
                let ind = if groups[i] == g { 1.0 } else { 0.0 };
                let diff = wi * (ind - pr[g]);
                for j in 0..d {
                    grad[g * d + j] += diff * row[j];
                }
                for h in 0..nm {
                    let w = wi * if g == h { pr[g] * (1.0 - pr[g]) } else { -pr[g] * pr[h] };
                    for a in 0..d {
                        for b in 0..d {
                            hess[g * d + a][h * d + b] += w * row[a] * row[b];
                        }
                    }
                }
            }
        }
        for i in 0..nm * d {
            hess[i][i] += 1e-8;
        }
        let inv_h = inverse(&hess).unwrap_or_else(|_| eye(nm * d));
        let step = matvec(&inv_h, &grad);
        last_inv_h = inv_h;
        let mut max_change = 0.0_f64;
        for g in 0..nm {
            for j in 0..d {
                let delta = step[g * d + j].clamp(-5.0, 5.0);
                beta[g][j] += delta;
                if delta.abs() > max_change {
                    max_change = delta.abs();
                }
            }
        }
        if max_change < 1e-10 {
            break;
        }
    }
    (beta, last_inv_h)
}

fn logit_predict_one(
    xi: &[f64],
    beta: &Mat,
    k: usize,
    priors: &[f64],
    sample_props: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let nm = beta.len();
    let mut z = vec![0.0; k];
    let row: Vec<f64> = std::iter::once(1.0).chain(xi.iter().copied()).collect();
    for g in 0..nm {
        for j in 0..row.len() {
            z[g] += beta[g][j] * row[j];
        }
    }
    // Adjust log-odds by ln(prior_g / sample_prop_g) (Bayes rule for arbitrary priors).
    for g in 0..k {
        let adj = (priors[g].max(1e-300) / sample_props[g].max(1e-300)).ln();
        z[g] += adj;
    }
    let pr = softmax_probs(&z);
    (z, pr)
}

fn logit_predict(
    x: &[Vec<f64>],
    beta: &Mat,
    k: usize,
    priors: &[f64],
    sample_props: &[f64],
    ties: &str,
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let mut cls = Vec::with_capacity(x.len());
    let mut probs = Vec::with_capacity(x.len());
    for xi in x {
        let (_, pr) = logit_predict_one(xi, beta, k, priors, sample_props);
        cls.push(argmax_with_ties(&pr, ties, rng));
        probs.push(pr);
    }
    (cls, probs)
}

/// Genuine leave-one-out predictions for multinomial logistic discriminant analysis.
#[allow(clippy::too_many_arguments)]
fn logit_loo_predict(
    x: &[Vec<f64>],
    weights: &[f64],
    groups: &[usize],
    beta_full: &Mat,
    inv_h: &Mat,
    k: usize,
    priors_kind: &str,
    priors: &[f64],
    ties: &str,
    rng: &RefCell<crate::rng::Mt64>,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let n = x.len();
    let p = x.first().map_or(0, Vec::len);
    let d = p + 1;
    let nm = k.saturating_sub(1);
    let tot_w: f64 = weights.iter().sum();
    let mut cls = Vec::with_capacity(n);
    let mut probs = Vec::with_capacity(n);
    for i in 0..n {
        let mut wcounts = vec![0.0; k];
        for t in 0..n {
            if t != i {
                wcounts[groups[t]] += weights[t];
            }
        }
        let rem_w = (tot_w - weights[i]).max(1e-30);
        let props: Vec<f64> = wcounts.iter().map(|&c| c / rem_w).collect();
        let pr_i = if priors_kind == "proportional" { props.clone() } else { priors.to_vec() };
        let beta_i = if n <= 200 {
            let mut sub_x = Vec::with_capacity(n - 1);
            let mut sub_w = Vec::with_capacity(n - 1);
            let mut sub_g = Vec::with_capacity(n - 1);
            for t in 0..n {
                if t != i {
                    sub_x.push(x[t].clone());
                    sub_w.push(weights[t]);
                    sub_g.push(groups[t]);
                }
            }
            multinomial_logit_fit(&sub_x, &sub_w, &sub_g, k, Some(beta_full), 30).0
        } else {
            // One-step Newton-Raphson leave-one-out influence: beta_{-i} = beta - H^{-1} g_i
            let row: Vec<f64> = std::iter::once(1.0).chain(x[i].iter().copied()).collect();
            let (_, pr_full) = logit_predict_one(&x[i], beta_full, k, &props, &props);
            let mut g_i = vec![0.0; nm * d];
            for g in 0..nm {
                let ind = if groups[i] == g { 1.0 } else { 0.0 };
                let diff = weights[i] * (ind - pr_full[g]);
                for j in 0..d {
                    g_i[g * d + j] = diff * row[j];
                }
            }
            let delta = matvec(inv_h, &g_i);
            let mut b = beta_full.clone();
            for g in 0..nm {
                for j in 0..d {
                    b[g][j] -= delta[g * d + j];
                }
            }
            b
        };
        let (_, pr) = logit_predict_one(&x[i], &beta_i, k, &pr_i, &props);
        cls.push(argmax_with_ties(&pr, ties, rng));
        probs.push(pr);
    }
    (cls, probs)
}

#[allow(clippy::type_complexity)]
fn compute_canonical(
    rows: &[Vec<f64>],
    weights: &[f64],
    groups: &[usize],
    k: usize,
    p: usize,
    means: &[Vec<f64>],
    pooled_cov: &Mat,
    total_cov: &Mat,
) -> (Vec<f64>, Vec<f64>, Mat, Vec<f64>, Mat, Mat, Mat, Mat, Mat, Mat) {
    let n = rows.len();
    let tot_w: f64 = weights.iter().sum();
    let mut w_sscp = zeros(p, p);
    for i in 0..n {
        let g = groups[i];
        let wi = weights[i];
        for a in 0..p {
            let da = rows[i][a] - means[g][a];
            for b in 0..p {
                w_sscp[a][b] += wi * da * (rows[i][b] - means[g][b]);
            }
        }
    }
    let gm = weighted_means_of(rows, weights, p);
    let mut b_sscp = zeros(p, p);
    for g in 0..k {
        let cnt: f64 = groups.iter().zip(weights).filter(|(&x, _)| x == g).map(|(_, &w)| w).sum();
        for a in 0..p {
            for bb in 0..p {
                b_sscp[a][bb] += cnt * (means[g][a] - gm[a]) * (means[g][bb] - gm[bb]);
            }
        }
    }
    let wcov = scale(&w_sscp, 1.0 / (tot_w - k as f64).max(1.0));
    let (evals, evecs) = generalized_eigen_symmetric(&b_sscp, &w_sscp);
    let r = p.min(k.saturating_sub(1));
    let eig: Vec<f64> = evals.iter().take(r).map(|&l| l.max(0.0)).collect();
    let canon_corr: Vec<f64> = eig.iter().map(|&l| (l / (1.0 + l)).sqrt().min(1.0)).collect();
    let mut unstd = zeros(p, r);
    let mut structm = zeros(p, r);
    for j in 0..r {
        let mut v: Vec<f64> = (0..p).map(|i| evecs[i][j]).collect();
        let mut vw = 0.0;
        for a in 0..p {
            for bb in 0..p {
                vw += v[a] * wcov[a][bb] * v[bb];
            }
        }
        let sc = if vw > 0.0 { 1.0 / vw.sqrt() } else { 1.0 };
        for x in &mut v {
            *x *= sc;
        }
        for i in 0..p {
            unstd[i][j] = v[i];
        }
        let wv = matvec(&wcov, &v);
        let var: f64 = (0..p).map(|i| v[i] * wv[i]).sum();
        for i in 0..p {
            structm[i][j] = if var > 0.0 {
                (wv[i] / var.sqrt()) / pooled_cov[i][i].max(1e-30).sqrt()
            } else {
                0.0
            };
        }
    }
    let mut cmeans = zeros(k, r);
    for g in 0..k {
        for j in 0..r {
            let mut s = 0.0;
            for i in 0..p {
                s += (means[g][i] - gm[i]) * unstd[i][j];
            }
            cmeans[g][j] = s;
        }
    }
    let mut stdload = zeros(p, r);
    let mut totalstd = zeros(p, r);
    for i in 0..p {
        let sd_w = pooled_cov[i][i].max(0.0).sqrt();
        let sd_t = total_cov[i][i].max(0.0).sqrt();
        for j in 0..r {
            stdload[i][j] = unstd[i][j] * sd_w;
            totalstd[i][j] = unstd[i][j] * sd_t;
        }
    }
    let mut cconst = vec![0.0; r];
    for j in 0..r {
        let mut s = 0.0;
        for i in 0..p {
            s += gm[i] * unstd[i][j];
        }
        cconst[j] = -s;
    }
    // Canonical sign: largest absolute standardized loading positive.
    for j in 0..r {
        let mut mi = 0;
        let mut mv = 0.0;
        for i in 0..p {
            if stdload[i][j].abs() > mv {
                mv = stdload[i][j].abs();
                mi = i;
            }
        }
        if stdload[mi][j] < 0.0 {
            for i in 0..p {
                unstd[i][j] = -unstd[i][j];
                stdload[i][j] = -stdload[i][j];
                totalstd[i][j] = -totalstd[i][j];
                structm[i][j] = -structm[i][j];
            }
            cconst[j] = -cconst[j];
            for g in 0..k {
                cmeans[g][j] = -cmeans[g][j];
            }
        }
    }
    (eig, canon_corr, unstd, cconst, structm, cmeans, stdload, totalstd, w_sscp, b_sscp)
}

fn print_classification_table(fit: &DiscrimFit, table: &[Vec<usize>], title: &str) {
    let k = fit.groups.len();
    println!("{title}");
    println!();
    println!("                                  Classified");
    print!("  True {:>10}", fit.group_var);
    for g in 0..k {
        print!("  {:>12}", fit.group_names[g]);
    }
    println!("  {:>8}", "Total");
    for i in 0..k {
        print!("  {:>15}", fit.group_names[i]);
        let rowsum: usize = table[i].iter().sum();
        for j in 0..k {
            print!("  {:>12}", table[i][j]);
        }
        println!("  {:>8}", rowsum);
        print!("  {:>15}", "");
        for j in 0..k {
            let pct = if rowsum > 0 { table[i][j] as f64 / rowsum as f64 * 100.0 } else { 0.0 };
            print!("  {:>12.2}", pct);
        }
        println!("  {:>8.2}", 100.0);
        println!();
    }
    print!("  {:>15}", "Total");
    for j in 0..k {
        let colsum: usize = (0..k).map(|i| table[i][j]).sum();
        print!("  {:>12}", colsum);
    }
    println!("  {:>8}", fit.n);
    println!();
    println!("       Priors");
    for g in 0..k {
        print!("  {:>12.4}", fit.priors[g]);
    }
    println!();
}

fn classification_counts(fit: &DiscrimFit, which: &str) -> Vec<Vec<usize>> {
    let k = fit.groups.len();
    let mut tbl = vec![vec![0usize; k]; k];
    let classes = if which == "loo" { &fit.class_loo } else { &fit.class_resub };
    for (idx, cl) in classes.iter().enumerate() {
        let trueg = fit.group_assign[idx];
        if trueg < k {
            if let Some(pred) = cl {
                if *pred < k {
                    tbl[trueg][*pred] += 1;
                }
            }
        }
    }
    tbl
}

struct DiscrimOptions {
    group: String,
    priors_kind: String,
    priors_spec: String,
    ties: String,
    lootable: bool,
    notable: bool,
    knn_k: usize,
    measure: String,
    mahal: bool,
}

fn parse_discrim_common(options: &str) -> DiscrimOptions {
    let mut o = DiscrimOptions {
        group: String::new(),
        priors_kind: "equal".to_string(),
        priors_spec: String::new(),
        ties: "missing".to_string(),
        lootable: false,
        notable: false,
        knn_k: 5,
        measure: "L2".to_string(),
        mahal: false,
    };
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["group", "gr"]) {
            o.group = inner.trim().to_string();
        } else if let Some(inner) = parse_paren_option(&opt, &["priors", "prior", "pr"]) {
            o.priors_kind = inner.trim().to_ascii_lowercase();
            o.priors_spec = inner.trim().to_string();
        } else if let Some(inner) = parse_paren_option(&opt, &["ties", "tie"]) {
            o.ties = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["k"]) {
            o.knn_k = inner.trim().parse().unwrap_or(5);
        } else if let Some(inner) = parse_paren_option(&opt, &["measure", "meas"]) {
            o.measure = inner.trim().to_ascii_lowercase();
        } else if low.starts_with("lootable") {
            o.lootable = true;
        } else if low.starts_with("notable") {
            o.notable = true;
        } else if low.starts_with("mahalanobis") || low == "mahal" {
            o.mahal = true;
        }
    }
    o
}

fn parse_discrim_fit(interp: &mut Interpreter, kind: &str, rest: &str, quiet: bool) -> Result<DiscrimFit, String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (var_part, qualifiers) = split_qualifiers(&main_nw)?;
    let opts = parse_discrim_common(options);
    if opts.group.is_empty() {
        return Err(rc_err(198, "option group() is required"));
    }
    let group_var = opts.group.split_whitespace().next().unwrap_or("").to_string();
    let (names, terms, obs_indices, rows, raw_groups, obs_weights, mask, group_names_all) = {
        let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        let gcol = ds.column_index(&group_var)?;
        let wcol = match weight {
            Some((_, ref wv)) => Some(ds.column_index(wv)?),
            None => None,
        };
        let mask = interp.selected_mask(ds, &qualifiers)?;
        let (names, terms, obs_indices, rows, raw_groups, obs_weights) =
            build_discrim_design(ds, &var_part, &mask, gcol, wcol)?;
        let mut gs = raw_groups.clone();
        gs.sort_by(|a, b| a.total_cmp(b));
        gs.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
        let gnames: Vec<String> = gs.iter().map(|&g| group_label(ds, &group_var, g)).collect();
        (names, terms, obs_indices, rows, raw_groups, obs_weights, mask, (gs, gnames))
    };
    let (groups_sorted, group_names) = group_names_all;
    let k = groups_sorted.len();
    if k < 2 {
        return Err(rc_err(2001, "group variable must have at least 2 groups"));
    }
    let p = names.len();
    let n = rows.len();
    let total_w: f64 = obs_weights.iter().sum();
    let group_assign: Vec<usize> = raw_groups
        .iter()
        .map(|g| groups_sorted.iter().position(|x| (x - g).abs() < 1e-12).unwrap_or(0))
        .collect();
    let counts: Vec<usize> = (0..k).map(|g| group_assign.iter().filter(|&&x| x == g).count()).collect();
    let counts_w: Vec<f64> = (0..k)
        .map(|g| {
            group_assign
                .iter()
                .zip(&obs_weights)
                .filter(|(&x, _)| x == g)
                .map(|(_, &w)| w)
                .sum()
        })
        .collect();
    let (priors, prior_equal) = parse_priors(&opts.priors_spec, &counts_w, total_w)?;
    let means: Vec<Vec<f64>> = (0..k)
        .map(|g| {
            let mut gr = Vec::new();
            let mut gw = Vec::new();
            for (i, r) in rows.iter().enumerate() {
                if group_assign[i] == g {
                    gr.push(r.clone());
                    gw.push(obs_weights[i]);
                }
            }
            weighted_means_of(&gr, &gw, p)
        })
        .collect();
    let group_cov: Vec<Mat> = (0..k)
        .map(|g| {
            let mut gr = Vec::new();
            let mut gw = Vec::new();
            for (i, r) in rows.iter().enumerate() {
                if group_assign[i] == g {
                    gr.push(r.clone());
                    gw.push(obs_weights[i]);
                }
            }
            weighted_covariance(&gr, &gw, &means[g])
        })
        .collect();
    let mut pooled = zeros(p, p);
    for g in 0..k {
        let df = (counts_w[g] - 1.0).max(0.0);
        for a in 0..p {
            for b in 0..p {
                pooled[a][b] += df * group_cov[g][a][b];
            }
        }
    }
    let dfw = (total_w - k as f64).max(1.0);
    for a in 0..p {
        for b in 0..p {
            pooled[a][b] /= dfw;
        }
    }
    let gm = weighted_means_of(&rows, &obs_weights, p);
    let total_cov = weighted_covariance(&rows, &obs_weights, &gm);
    let knn_whiten = if kind == "knn" && opts.mahal { inv_sqrt_pd(&pooled) } else { None };
    let knn_ranges = compute_ranges(&rows);

    let mut fit = DiscrimFit {
        cmd: if kind == "candisc" { "candisc".into() } else { "discrim".into() },
        kind: kind.to_string(),
        names: names.clone(),
        terms,
        group_var: group_var.clone(),
        groups: groups_sorted.clone(),
        group_names: group_names.clone(),
        priors: priors.clone(),
        prior_equal,
        n,
        total_w,
        counts: counts.clone(),
        counts_w: counts_w.clone(),
        means: means.clone(),
        total_cov: total_cov.clone(),
        pooled_cov: pooled.clone(),
        group_cov: group_cov.clone(),
        obs_indices,
        obs_weights: obs_weights.clone(),
        group_assign: group_assign.clone(),
        class_resub: Vec::new(),
        class_loo: Vec::new(),
        prob_resub: Vec::new(),
        prob_loo: Vec::new(),
        canon_eig: Vec::new(),
        canon_corr: Vec::new(),
        canon_const: Vec::new(),
        canon_struct: zeros(p, 0),
        canon_means: zeros(k, 0),
        loadings_unstd: zeros(p, 0),
        loadings_std: zeros(p, 0),
        loadings_totalstd: zeros(p, 0),
        knn_k: opts.knn_k,
        knn_mahal: opts.mahal,
        knn_measure: opts.measure.clone(),
        knn_whiten: knn_whiten.clone(),
        knn_ranges: knn_ranges.clone(),
        sample_mask: mask,
        ties: opts.ties.clone(),
        logistic_beta: zeros(k.saturating_sub(1), p + 1),
        train_rows: rows.clone(),
        train_groups: group_assign.clone(),
    };

    let pk = if opts.priors_kind.starts_with("prop") {
        "proportional"
    } else if opts.priors_kind.starts_with("equal") {
        "equal"
    } else {
        "given"
    };
    let mut w_sscp = zeros(p, p);
    let mut b_sscp = zeros(p, p);
    let inv_p = inverse(&pooled).unwrap_or_else(|_| eye(p));

    match kind {
        "lda" | "candisc" => {
            let (cls, probs) = lda_predict_all(&rows, &means, &inv_p, &priors, &opts.ties, &interp.rng_state);
            fit.class_resub = cls;
            fit.prob_resub = probs;
            let (lcls, lprobs) = lda_loo_predict(&rows, &obs_weights, &group_assign, k, p, pk, &priors, &opts.ties, &interp.rng_state);
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
            let (eig, ccorr, coef, cconst, structm, cmeans, stdload, totalstd, ws, bs) =
                compute_canonical(&rows, &obs_weights, &group_assign, k, p, &means, &pooled, &total_cov);
            fit.canon_eig = eig;
            fit.canon_corr = ccorr;
            fit.loadings_unstd = coef;
            fit.canon_const = cconst;
            fit.canon_struct = structm;
            fit.canon_means = cmeans;
            fit.loadings_std = stdload;
            fit.loadings_totalstd = totalstd;
            w_sscp = ws;
            b_sscp = bs;
        }
        "qda" => {
            let inv_cov: Vec<Mat> = (0..k).map(|g| inverse(&group_cov[g]).unwrap_or_else(|_| eye(p))).collect();
            let logdet: Vec<f64> = (0..k).map(|g| log_det(&group_cov[g])).collect();
            let (cls, probs) = qda_predict_all(&rows, &means, &inv_cov, &logdet, &priors, &opts.ties, &interp.rng_state);
            fit.class_resub = cls;
            fit.prob_resub = probs;
            let (lcls, lprobs) = qda_loo_predict(&rows, &obs_weights, &group_assign, k, p, pk, &priors, &opts.ties, &interp.rng_state);
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
        }
        "logistic" => {
            let (beta, inv_h) = multinomial_logit_fit(&rows, &obs_weights, &group_assign, k, None, 100);
            let props: Vec<f64> = counts_w.iter().map(|&c| c / total_w.max(1e-30)).collect();
            let (cls, probs) = logit_predict(&rows, &beta, k, &priors, &props, &opts.ties, &interp.rng_state);
            let (lcls, lprobs) = logit_loo_predict(&rows, &obs_weights, &group_assign, &beta, &inv_h, k, pk, &priors, &opts.ties, &interp.rng_state);
            fit.class_resub = cls;
            fit.prob_resub = probs;
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
            fit.logistic_beta = beta;
        }
        "knn" => {
            let (cls, probs) = knn_predict(
                &rows, &obs_weights, &group_assign, opts.knn_k, k, &priors, &rows, false,
                &opts.measure, &opts.ties, knn_whiten.as_ref(), &knn_ranges, &interp.rng_state,
            );
            fit.class_resub = cls;
            fit.prob_resub = probs;
            let (lcls, lprobs) = knn_predict(
                &rows, &obs_weights, &group_assign, opts.knn_k, k, &priors, &rows, true,
                &opts.measure, &opts.ties, knn_whiten.as_ref(), &knn_ranges, &interp.rng_state,
            );
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
        }
        _ => return Err(rc_err(198, format!("unknown discrim method {kind}"))),
    }

    // Store e() results
    let mut e = HashMap::new();
    let cmd_str = if kind == "candisc" { "candisc" } else { "discrim" };
    let cmdline = if kind == "candisc" {
        format!("candisc {rest}")
    } else {
        format!("discrim {kind} {rest}")
    };
    e.insert("cmd".into(), Cell::String(cmd_str.into()));
    e.insert("cmdline".into(), Cell::String(cmdline));
    e.insert("kind".into(), Cell::String(kind.into()));
    e.insert("N".into(), Cell::Number(n as f64));
    e.insert("ngroups".into(), Cell::Number(k as f64));
    e.insert("prior_eq".into(), Cell::Number(if prior_equal { 1.0 } else { 0.0 }));
    e.insert("properties".into(), Cell::String("nob noV".into()));
    e.insert("predict".into(), Cell::String("discrim_predict".into()));
    e.insert("estat_cmd".into(), Cell::String("discrim_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    let cnt = classification_counts(&fit, "resub");
    let tbl_mat: Mat = cnt.iter().map(|r| r.iter().map(|&v| v as f64).collect()).collect();
    interp.e_matrices.insert("table".into(), to_stata_matrix(k, k, &tbl_mat));
    let gc: Vec<f64> = counts.iter().map(|&c| c as f64).collect();
    interp.e_matrices.insert("groupcounts".into(), to_stata_matrix(1, k, std::slice::from_ref(&gc)));
    interp.e_matrices.insert("grouppriors".into(), to_stata_matrix(1, k, std::slice::from_ref(&priors)));
    interp.e_matrices.insert("groupvalues".into(), to_stata_matrix(1, k, std::slice::from_ref(&groups_sorted)));
    interp.e_matrices.insert("means".into(), to_stata_matrix(k, p, &means));
    if matches!(kind, "lda" | "candisc") {
        let r = fit.canon_corr.len();
        interp.e_matrices.insert("SSCP_W".into(), to_stata_matrix(p, p, &w_sscp));
        interp.e_matrices.insert("SSCP_B".into(), to_stata_matrix(p, p, &b_sscp));
        interp.e_matrices.insert("SSCP_T".into(), to_stata_matrix(p, p, &add(&w_sscp, &b_sscp)));
        interp.e_matrices.insert("S".into(), to_stata_matrix(p, p, &pooled));
        interp.e_matrices.insert("Sinv".into(), to_stata_matrix(p, p, &inv_p));
        interp.e_matrices.insert("Ev".into(), to_stata_matrix(1, r, std::slice::from_ref(&fit.canon_eig)));
        interp.e_matrices.insert("canorr".into(), to_stata_matrix(1, r, std::slice::from_ref(&fit.canon_corr)));
        interp.e_matrices.insert("L_unstd".into(), to_stata_matrix(p, r, &fit.loadings_unstd));
        interp.e_matrices.insert("L_std".into(), to_stata_matrix(p, r, &fit.loadings_std));
        interp.e_matrices.insert("L_totalstd".into(), to_stata_matrix(p, r, &fit.loadings_totalstd));
        interp.e_matrices.insert("cmeans".into(), to_stata_matrix(k, r, &fit.canon_means));
        interp.e_matrices.insert("canstruct".into(), to_stata_matrix(p, r, &fit.canon_struct));
        let mut cmat = zeros(p + 1, k);
        for g in 0..k {
            let mut mm = 0.0;
            for i in 0..p {
                let v: f64 = (0..p).map(|j| means[g][j] * inv_p[j][i]).sum();
                cmat[i][g] = v;
                mm += means[g][i] * v;
            }
            cmat[p][g] = -0.5 * mm + if !prior_equal { priors[g].max(1e-300).ln() } else { 0.0 };
        }
        interp.e_matrices.insert("C".into(), to_stata_matrix(p + 1, k, &cmat));
    }
    interp.e_sample = Some(fit.sample_mask.clone());
    interp.mv_state.last_discrim = Some(fit.clone());

    if !quiet {
        if kind != "candisc" {
            let title = match kind {
                "lda" => "Linear discriminant analysis",
                "qda" => "Quadratic discriminant analysis",
                "logistic" => "Logistic discriminant analysis",
                "knn" => "Kth-nearest-neighbor discriminant analysis",
                _ => "Discriminant analysis",
            };
            println!("{title}");
            if !opts.notable {
                let tbl = classification_counts(&fit, "resub");
                print_classification_table(&fit, &tbl, "Resubstitution classification summary");
            }
            if opts.lootable {
                let tbl = classification_counts(&fit, "loo");
                print_classification_table(&fit, &tbl, "Leave-one-out classification summary");
            }
        } else {
            print_candisc(&fit);
        }
    }
    Ok(fit)
}

fn print_candisc(fit: &DiscrimFit) {
    let k = fit.groups.len();
    let p = fit.names.len();
    let r = fit.canon_corr.len();
    println!("Canonical linear discriminant analysis");
    println!("                                                   Number of obs     = {:>8}", fit.n);
    println!("                                                   Groups            = {:>8}", k);
    println!("                                                   Variables         = {:>8}", p);
    println!("                                                   Canonical corr.   = {:>8}", r);
    println!();
    println!("  Fcn  Eigenvalue   Canon. corr.   Wilks' lambda   chi2   df   Prob>chi2");
    for j in 0..r {
        let mut lambda = 1.0;
        for m in j..r {
            lambda *= 1.0 / (1.0 + fit.canon_eig[m]);
        }
        let df = (p - j) * (k - 1 - j);
        let chi2 = -(fit.n as f64 - 1.0 - (p as f64 + k as f64) / 2.0) * lambda.ln();
        let pv = chi2_sf(chi2.max(0.0), df as f64);
        println!(
            "  {:>3}  {:>10.6}   {:>12.6}   {:>13.6}   {:>8.2}  {:>3}  {:>8.4}",
            j + 1, fit.canon_eig[j], fit.canon_corr[j], lambda, chi2, df, pv
        );
    }
    println!();
    println!("Standardized canonical discriminant function coefficients");
    print!("{:>16}", "");
    for j in 0..r {
        print!("{:>12}", format!("function{}", j + 1));
    }
    println!();
    for i in 0..p {
        print!("{:>16}", fit.names[i]);
        for j in 0..r {
            print!("{:>12.6}", fit.loadings_std[i][j]);
        }
        println!();
    }
    println!();
    println!("Canonical structure");
    print!("{:>16}", "");
    for j in 0..r {
        print!("{:>12}", format!("function{}", j + 1));
    }
    println!();
    for i in 0..p {
        print!("{:>16}", fit.names[i]);
        for j in 0..r {
            print!("{:>12.6}", fit.canon_struct[i][j]);
        }
        println!();
    }
    println!();
    println!("Group means on canonical variables");
    print!("{:>16}", "");
    for j in 0..r {
        print!("{:>12}", format!("function{}", j + 1));
    }
    println!();
    for g in 0..k {
        print!("{:>16}", fit.group_names[g]);
        for j in 0..r {
            print!("{:>12.6}", fit.canon_means[g][j]);
        }
        println!();
    }
    let tbl = classification_counts(fit, "resub");
    print_classification_table(fit, &tbl, "Resubstitution classification summary");
}

pub(super) fn exec_discrim_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (sub, after) = split_word(rest.trim());
    let low = sub.to_ascii_lowercase();
    let kind = match low.as_str() {
        "" => return Err(rc_err(198, "discrim requires a method")),
        "lda" | "ld" => "lda",
        "qda" | "qd" => "qda",
        "logistic" | "logit" | "log" => "logistic",
        "knn" | "k" => "knn",
        _ => return Err(rc_err(198, format!("discrim {sub} is not valid"))),
    };
    parse_discrim_fit(interp, kind, after, quiet)?;
    Ok(())
}

pub(super) fn exec_candisc_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    parse_discrim_fit(interp, "candisc", rest, quiet)?;
    Ok(())
}

fn parse_predict_priors(opt: &str, fit: &DiscrimFit) -> Vec<f64> {
    let low = opt.to_ascii_lowercase();
    if let Some(idx) = low.find("priors(") {
        let rest = &opt[idx + 7..];
        let end = rest.find(')').unwrap_or(rest.len());
        let spec = &rest[..end];
        if spec.trim().eq_ignore_ascii_case("equal") {
            return vec![1.0 / fit.groups.len() as f64; fit.groups.len()];
        }
        if spec.trim().eq_ignore_ascii_case("proportional") {
            return fit.counts_w.iter().map(|&c| c / fit.total_w.max(1e-30)).collect();
        }
        let vals: Vec<f64> = spec
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter_map(|s| s.parse().ok())
            .collect();
        if vals.len() == fit.groups.len() {
            let s: f64 = vals.iter().sum();
            if s > 0.0 {
                return vals.iter().map(|v| v / s).collect();
            }
        }
    }
    fit.priors.clone()
}

fn parse_group_opt(opt: &str, fit: &DiscrimFit) -> Option<usize> {
    let inner = split_option_tokens(opt)
        .into_iter()
        .find_map(|tok| parse_paren_option(&tok, &["group", "gr"]))?;
    let val = strip_quotes(inner.trim());
    if let Ok(num) = val.parse::<f64>() {
        if let Some(pos) = fit.groups.iter().position(|&g| (g - num).abs() < 1e-9) {
            return Some(pos);
        }
        if let Ok(idx) = val.parse::<usize>() {
            if idx >= 1 && idx <= fit.groups.len() {
                return Some(idx - 1);
            }
        }
    }
    fit.group_names.iter().position(|n| n.eq_ignore_ascii_case(val))
}

fn expand_newvars(spec: &str, n_expand: usize) -> Vec<String> {
    let mut out = Vec::new();
    for tok in spec.split(|c: char| c == ',' || c.is_whitespace()).filter(|t| !t.is_empty()) {
        if tok.contains('*') {
            for i in 1..=n_expand {
                out.push(tok.replace('*', &i.to_string()));
            }
        } else {
            out.push(tok.to_string());
        }
    }
    out
}

fn eval_terms_row(ds: &Dataset, row: usize, terms: &[DiscrimTermSpec]) -> Option<Vec<f64>> {
    let mut x = Vec::with_capacity(terms.len());
    for t in terms {
        let col = ds.column_index(&t.src_var).ok()?;
        let v = ds.rows[row][col].as_number()?;
        if t.is_factor {
            let lv = t.level_val?;
            x.push(if (v - lv).abs() < 1e-12 { 1.0 } else { 0.0 });
        } else {
            x.push(v);
        }
    }
    Some(x)
}

pub(super) fn exec_discrim_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_discrim.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options_comma) = split_comma(rest);
    let (mut spec, qualifiers) = split_qualifiers(main)?;
    let mut options = options_comma.to_string();
    let known = ["classification", "class", "looclass", "pr", "loopr", "clscore", "dscore", "mahalanobis", "loomahal"];
    let mut extra_opts: Vec<String> = Vec::new();
    let mut keep: Vec<String> = Vec::new();
    for tok in spec.split_whitespace() {
        let low = tok.to_ascii_lowercase();
        if known.contains(&low.as_str()) || low.starts_with("priors(") || low.starts_with("group(") {
            extra_opts.push(tok.to_string());
        } else {
            keep.push(tok.to_string());
        }
    }
    // Strip optional storage type prefix (double/float/byte/int/long)
    while !keep.is_empty() {
        let low = keep[0].to_ascii_lowercase();
        if matches!(low.as_str(), "double" | "float" | "byte" | "int" | "long") {
            keep.remove(0);
        } else {
            break;
        }
    }
    spec = keep.join(" ");
    if !extra_opts.is_empty() {
        if !options.is_empty() {
            options.push(' ');
        }
        options.push_str(&extra_opts.join(" "));
    }
    let opt_low = options.to_ascii_lowercase();
    if spec.trim().is_empty() {
        return Err(rc_err(198, "predict requires new variable"));
    }
    let p = fit.names.len();
    let k = fit.groups.len();
    let r = fit.canon_corr.len();
    let priors = parse_predict_priors(&options, &fit);
    let group_opt = parse_group_opt(&options, &fit);
    let sample_props: Vec<f64> = fit.counts_w.iter().map(|&c| c / fit.total_w.max(1e-30)).collect();

    let is_dscore = opt_low.contains("dscore");
    let is_clscore = opt_low.contains("clscore");
    let is_loomahal = opt_low.contains("loomahal");
    let is_mahal = opt_low.contains("mahalanobis") || is_loomahal;
    let is_loopr = opt_low.contains("loopr");
    let is_looclass = opt_low.contains("looclass");
    let is_prob = !is_dscore
        && !is_clscore
        && !is_mahal
        && (opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| matches!(t, "pr" | "probabilities" | "probability" | "loopr")));
    let n_expand = if group_opt.is_some() {
        1
    } else if is_dscore {
        r.max(1)
    } else if is_clscore || is_mahal || is_prob {
        k
    } else {
        1
    };
    let newvars = expand_newvars(&spec, n_expand);
    if newvars.is_empty() {
        return Err(rc_err(198, "predict requires new variable"));
    }

    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let inv = inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p));
    let qda_inv: Vec<Mat> = (0..k).map(|g| inverse(&fit.group_cov[g]).unwrap_or_else(|_| eye(p))).collect();
    let qda_ld: Vec<f64> = (0..k).map(|g| log_det(&fit.group_cov[g])).collect();
    let mut row_to_fit: HashMap<usize, usize> = HashMap::new();
    for (i, &rr) in fit.obs_indices.iter().enumerate() {
        row_to_fit.insert(rr, i);
    }

    let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; newvars.len()];
    for rrow in 0..ds.row_count() {
        if !mask[rrow] {
            continue;
        }
        let Some(x) = eval_terms_row(ds, rrow, &fit.terms) else { continue; };
        let in_est = row_to_fit.get(&rrow).copied();
        let (scores_k, probs_k, cls_k, dsc): (Vec<f64>, Vec<f64>, Option<usize>, Vec<f64>) = match fit.kind.as_str() {
            "lda" | "candisc" => {
                let sc = lda_scores(&x, &fit.means, &inv, &priors);
                let d: Vec<f64> = (0..r)
                    .map(|j| {
                        let mut s = fit.canon_const.get(j).copied().unwrap_or(0.0);
                        for i in 0..p {
                            s += x[i] * fit.loadings_unstd.get(i).and_then(|row| row.get(j)).copied().unwrap_or(0.0);
                        }
                        s
                    })
                    .collect();
                let cl = if is_looclass {
                    in_est.and_then(|ii| fit.class_loo.get(ii).and_then(|v| *v))
                } else {
                    argmax_with_ties(&sc, &fit.ties, &interp.rng_state)
                };
                let pr = if is_loopr {
                    in_est.and_then(|ii| fit.prob_loo.get(ii).cloned()).unwrap_or_else(|| vec![f64::NAN; k])
                } else {
                    softmax_probs(&sc)
                };
                (sc, pr, cl, d)
            }
            "qda" => {
                let sc = qda_scores(&x, &fit.means, &qda_inv, &qda_ld, &priors);
                let cl = if is_looclass {
                    in_est.and_then(|ii| fit.class_loo.get(ii).and_then(|v| *v))
                } else {
                    argmax_with_ties(&sc, &fit.ties, &interp.rng_state)
                };
                let pr = if is_loopr {
                    in_est.and_then(|ii| fit.prob_loo.get(ii).cloned()).unwrap_or_else(|| vec![f64::NAN; k])
                } else {
                    softmax_probs(&sc)
                };
                (sc, pr, cl, vec![])
            }
            "logistic" => {
                let (z, pr) = logit_predict_one(&x, &fit.logistic_beta, k, &priors, &sample_props);
                let cl = if is_looclass {
                    in_est.and_then(|ii| fit.class_loo.get(ii).and_then(|v| *v))
                } else {
                    argmax_with_ties(&pr, &fit.ties, &interp.rng_state)
                };
                let pr_out = if is_loopr {
                    in_est.and_then(|ii| fit.prob_loo.get(ii).cloned()).unwrap_or_else(|| vec![f64::NAN; k])
                } else {
                    pr
                };
                (z, pr_out, cl, vec![])
            }
            "knn" => {
                let loo_req = is_looclass || is_loopr;
                let (cls_v, pr_v) = if loo_req {
                    if let Some(ii) = in_est {
                        let cl = fit.class_loo.get(ii).and_then(|v| *v);
                        let pr = fit.prob_loo.get(ii).cloned().unwrap_or_else(|| vec![f64::NAN; k]);
                        (cl, pr)
                    } else {
                        (None, vec![f64::NAN; k])
                    }
                } else {
                    let (cls_all, pr_all) = knn_predict(
                        &fit.train_rows, &fit.obs_weights, &fit.train_groups, fit.knn_k, k, &priors,
                        std::slice::from_ref(&x), false, &fit.knn_measure, &fit.ties,
                        fit.knn_whiten.as_ref(), &fit.knn_ranges, &interp.rng_state,
                    );
                    (cls_all.into_iter().next().unwrap_or(None), pr_all.into_iter().next().unwrap_or(vec![f64::NAN; k]))
                };
                (vec![0.0; k], pr_v, cls_v, vec![])
            }
            _ => (vec![0.0; k], vec![1.0 / k as f64; k], None, vec![]),
        };

        if is_dscore {
            for j in 0..newvars.len() {
                if let Some(&v) = dsc.get(j) {
                    if v.is_finite() {
                        cols[j][rrow] = Cell::Number(v);
                    }
                }
            }
        } else if is_clscore {
            if let Some(g) = group_opt {
                let v = scores_k.get(g).copied().unwrap_or(f64::NAN);
                if v.is_finite() {
                    cols[0][rrow] = Cell::Number(v);
                }
            } else {
                for j in 0..newvars.len() {
                    let v = scores_k.get(j).copied().unwrap_or(f64::NAN);
                    if v.is_finite() {
                        cols[j][rrow] = Cell::Number(v);
                    }
                }
            }
        } else if is_mahal {
            let g_list: Vec<usize> = if let Some(g) = group_opt {
                vec![g]
            } else {
                (0..newvars.len()).map(|j| j.min(k - 1)).collect()
            };
            for (j, g) in g_list.into_iter().enumerate() {
                let q = if is_loomahal {
                    if let Some(ii) = in_est {
                        if fit.kind == "qda" {
                            // Genuine LOO QDA Mahalanobis
                            let mut gr = Vec::new();
                            let mut gw = Vec::new();
                            for (t, row) in fit.train_rows.iter().enumerate() {
                                if t != ii && fit.train_groups[t] == g {
                                    gr.push(row.clone());
                                    gw.push(fit.obs_weights[t]);
                                }
                            }
                            let mu = weighted_means_of(&gr, &gw, p);
                            let cov = weighted_covariance(&gr, &gw, &mu);
                            let inv_g = inverse(&cov).unwrap_or_else(|_| eye(p));
                            let d: Vec<f64> = (0..p).map(|t| x[t] - mu[t]).collect();
                            (0..p).map(|a| (0..p).map(|b| d[a] * inv_g[a][b] * d[b]).sum::<f64>()).sum()
                        } else {
                            // Genuine LOO LDA Mahalanobis
                            let mut sums = vec![vec![0.0; p]; k];
                            let mut wc = vec![0.0; k];
                            let mut tw = 0.0;
                            for (t, row) in fit.train_rows.iter().enumerate() {
                                if t == ii { continue; }
                                let tg = fit.train_groups[t];
                                let w = fit.obs_weights[t];
                                wc[tg] += w;
                                tw += w;
                                for a in 0..p { sums[tg][a] += w * row[a]; }
                            }
                            let means_l: Vec<Vec<f64>> = (0..k).map(|gg| {
                                if wc[gg] > 0.0 { sums[gg].iter().map(|v| v / wc[gg]).collect() } else { vec![0.0; p] }
                            }).collect();
                            let mut w_l = zeros(p, p);
                            for (t, row) in fit.train_rows.iter().enumerate() {
                                if t == ii { continue; }
                                let tg = fit.train_groups[t];
                                let w = fit.obs_weights[t];
                                for a in 0..p {
                                    let da = row[a] - means_l[tg][a];
                                    for b in 0..p { w_l[a][b] += w * da * (row[b] - means_l[tg][b]); }
                                }
                            }
                            let df = (tw - k as f64).max(1.0);
                            for a in 0..p { for b in 0..p { w_l[a][b] /= df; } }
                            let inv_l = inverse(&w_l).unwrap_or_else(|_| eye(p));
                            let d: Vec<f64> = (0..p).map(|t| x[t] - means_l[g][t]).collect();
                            (0..p).map(|a| (0..p).map(|b| d[a] * inv_l[a][b] * d[b]).sum::<f64>()).sum()
                        }
                    } else {
                        f64::NAN
                    }
                } else {
                    let mat_inv = if fit.kind == "qda" { &qda_inv[g] } else { &inv };
                    let d: Vec<f64> = (0..p).map(|t| x[t] - fit.means[g][t]).collect();
                    (0..p).map(|a| (0..p).map(|b| d[a] * mat_inv[a][b] * d[b]).sum::<f64>()).sum()
                };
                if q.is_finite() {
                    cols[j][rrow] = Cell::Number(q);
                }
            }
        } else if is_prob {
            if let Some(g) = group_opt {
                let v = probs_k.get(g).copied().unwrap_or(f64::NAN);
                if v.is_finite() {
                    cols[0][rrow] = Cell::Number(v);
                }
            } else {
                for j in 0..newvars.len() {
                    let v = probs_k.get(j).copied().unwrap_or(f64::NAN);
                    if v.is_finite() {
                        cols[j][rrow] = Cell::Number(v);
                    }
                }
            }
        } else if let Some(cidx) = cls_k {
            cols[0][rrow] = Cell::Number(fit.groups[cidx]);
        }
    }
    let ds_mut = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    for (j, nv) in newvars.iter().enumerate() {
        ds_mut.add_variable(nv.clone(), VariableType::Float, cols[j].clone())?;
    }
    Ok(())
}

fn fmt_stat_val(v: f64) -> String {
    if !v.is_finite() {
        ".".to_string()
    } else if v == v.round() && v.abs() < 1e12 {
        format!("{}", v as i64)
    } else {
        let s = format!("{:.7}", v);
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn print_matrix_named(title: &str, row_names: &[String], col_names: &[String], mat: &Mat, digits: usize) {
    println!("{title}");
    print!("{:>16}", "");
    for c in col_names {
        print!("  {:>12}", c);
    }
    println!();
    for (i, rn) in row_names.iter().enumerate() {
        print!("{:>16}", rn);
        for j in 0..col_names.len() {
            let v = mat.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
            if digits == 0 {
                print!("  {:>12}", fmt_stat_val(v));
            } else {
                print!("  {:>12.*}", digits, v);
            }
        }
        println!();
    }
}

pub(super) fn exec_discrim_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_discrim.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main_raw, options) = split_comma(rest);
    let (main_part, qualifiers) = split_qualifiers(main_raw)?;
    let low = main_part.trim().to_ascii_lowercase();
    let opt_low = options.to_ascii_lowercase();
    let p = fit.names.len();
    let k = fit.groups.len();
    let has_priors_opt = opt_low.contains("priors(");
    let has_qual = qualifiers.condition.is_some() || qualifiers.in_range.is_some();
    let eval_subset_and_priors = |interp: &mut Interpreter, which: &str| -> Result<(Vec<usize>, Vec<f64>, Vec<Option<usize>>, Vec<Vec<f64>>), String> {
        let eval_priors = if has_priors_opt {
            parse_predict_priors(options, &fit)
        } else {
            fit.priors.clone()
        };
        let keep_idx: Vec<usize> = if has_qual {
            let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
            let mask = interp.selected_mask(ds, &qualifiers)?;
            (0..fit.n)
                .filter(|&i| fit.obs_indices.get(i).copied().is_some_and(|r| r < mask.len() && mask[r]))
                .collect()
        } else {
            (0..fit.n).collect()
        };
        let (cls_all, pr_all) = if has_priors_opt {
            match fit.kind.as_str() {
                "lda" | "candisc" => {
                    let inv = inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p));
                    if which == "loo" {
                        let pkind = if eval_priors.iter().all(|&x| (x - eval_priors[0]).abs() < 1e-12) { "equal" } else { "matrix" };
                        lda_loo_predict(&fit.train_rows, &fit.obs_weights, &fit.train_groups, k, p, pkind, &eval_priors, &fit.ties, &interp.rng_state)
                    } else {
                        lda_predict_all(&fit.train_rows, &fit.means, &inv, &eval_priors, &fit.ties, &interp.rng_state)
                    }
                }
                "qda" => {
                    let inv_cov: Vec<Mat> = (0..k).map(|g| inverse(&fit.group_cov[g]).unwrap_or_else(|_| eye(p))).collect();
                    let ld: Vec<f64> = (0..k).map(|g| log_det(&fit.group_cov[g])).collect();
                    if which == "loo" {
                        let pkind = if eval_priors.iter().all(|&x| (x - eval_priors[0]).abs() < 1e-12) { "equal" } else { "matrix" };
                        qda_loo_predict(&fit.train_rows, &fit.obs_weights, &fit.train_groups, k, p, pkind, &eval_priors, &fit.ties, &interp.rng_state)
                    } else {
                        qda_predict_all(&fit.train_rows, &fit.means, &inv_cov, &ld, &eval_priors, &fit.ties, &interp.rng_state)
                    }
                }
                "knn" => knn_predict(
                    &fit.train_rows, &fit.obs_weights, &fit.train_groups, fit.knn_k, k, &eval_priors,
                    &fit.train_rows, which == "loo", &fit.knn_measure, &fit.ties,
                    fit.knn_whiten.as_ref(), &fit.knn_ranges, &interp.rng_state,
                ),
                "logistic" => {
                    let tot_w: f64 = fit.obs_weights.iter().sum::<f64>().max(1e-30);
                    let mut gc = vec![0.0; k];
                    for (i, &g) in fit.train_groups.iter().enumerate() {
                        if g < k {
                            gc[g] += fit.obs_weights.get(i).copied().unwrap_or(1.0);
                        }
                    }
                    let props: Vec<f64> = gc.iter().map(|&c| c / tot_w).collect();
                    if which == "loo" {
                        let (_, inv_h) = multinomial_logit_fit(&fit.train_rows, &fit.obs_weights, &fit.train_groups, k, None, 100);
                        let pkind = if eval_priors.iter().all(|&x| (x - eval_priors[0]).abs() < 1e-12) { "equal" } else { "matrix" };
                        logit_loo_predict(&fit.train_rows, &fit.obs_weights, &fit.train_groups, &fit.logistic_beta, &inv_h, k, pkind, &eval_priors, &fit.ties, &interp.rng_state)
                    } else {
                        logit_predict(&fit.train_rows, &fit.logistic_beta, k, &eval_priors, &props, &fit.ties, &interp.rng_state)
                    }
                }
                _ => {
                    let c = if which == "loo" { fit.class_loo.clone() } else { fit.class_resub.clone() };
                    let pr = if which == "loo" { fit.prob_loo.clone() } else { fit.prob_resub.clone() };
                    (c, pr)
                }
            }
        } else {
            let c = if which == "loo" { fit.class_loo.clone() } else { fit.class_resub.clone() };
            let pr = if which == "loo" { fit.prob_loo.clone() } else { fit.prob_resub.clone() };
            (c, pr)
        };
        Ok((keep_idx, eval_priors, cls_all, pr_all))
    };
    let _ = &eval_subset_and_priors;
    match low.as_str() {
        s if s.starts_with("summar") => {
            if !quiet {
                println!("Estimation sample {}", fit.cmd);
                println!("{:>60}Number of obs = {:>8}", "", fit.n);
                println!();
                println!("    Variable              Mean           Std. dev.            Min             Max");
                for j in 0..p {
                    let vals: Vec<f64> = fit.train_rows.iter().map(|r| r[j]).collect();
                    let n = vals.len() as f64;
                    let mean = vals.iter().sum::<f64>() / n;
                    let sd = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
                    let mn = vals.iter().copied().fold(f64::INFINITY, f64::min);
                    let mx = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                    println!("  {:>16} {:>12} {:>17} {:>15} {:>15}", fit.names[j], fmt_stat_val(mean), fmt_stat_val(sd), fmt_stat_val(mn), fmt_stat_val(mx));
                }
            }
            Ok(())
        }
        s if s.starts_with("grsummar") || s.starts_with("grsumm") => {
            let want_min = opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "min" || t == "minimum");
            let want_max = opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "max" || t == "maximum");
            let want_sd = opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "sd" || t == "std");
            let want_mean = opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "mean") || (!want_min && !want_max && !want_sd);
            let transpose = opt_low.contains("transpose");
            let mut min_m = vec![vec![f64::INFINITY; k + 1]; p];
            let mut max_m = vec![vec![f64::NEG_INFINITY; k + 1]; p];
            let mut mean_m = vec![vec![0.0; k + 1]; p];
            let mut sd_m = vec![vec![0.0; k + 1]; p];
            for j in 0..p {
                for g in 0..=k {
                    let vals: Vec<f64> = fit
                        .train_rows
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| g == k || fit.train_groups[*i] == g)
                        .map(|(_, r)| r[j])
                        .collect();
                    if !vals.is_empty() {
                        let n = vals.len() as f64;
                        mean_m[j][g] = vals.iter().sum::<f64>() / n;
                        min_m[j][g] = vals.iter().copied().fold(f64::INFINITY, f64::min);
                        max_m[j][g] = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                        let var: f64 = vals.iter().map(|v| (v - mean_m[j][g]).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
                        sd_m[j][g] = var.sqrt();
                    }
                }
            }
            if !quiet {
                println!("Estimation sample {}", fit.cmd);
                println!("Summarized by {}", fit.group_var);
                if transpose {
                    let mut cols = vec!["N".to_string()];
                    for st in [("Mean", want_mean), ("Min", want_min), ("Max", want_max), ("Std. dev.", want_sd)] {
                        if st.1 { cols.push(st.0.to_string()); }
                    }
                    print!("{:>16}", "");
                    for j in 0..p {
                        for c in &cols {
                            print!("  {:>12}", format!("{}_{}", fit.names[j], c));
                        }
                    }
                    println!();
                    for g in 0..=k {
                        let rn = if g < k { fit.group_names[g].clone() } else { "Total".into() };
                        let ng = if g < k { fit.counts[g] } else { fit.n };
                        print!("{:>16}", rn);
                        for j in 0..p {
                            print!("  {:>12}", ng);
                            if want_mean { print!("  {:>12}", fmt_stat_val(mean_m[j][g])); }
                            if want_min { print!("  {:>12}", fmt_stat_val(min_m[j][g])); }
                            if want_max { print!("  {:>12}", fmt_stat_val(max_m[j][g])); }
                            if want_sd { print!("  {:>12}", fmt_stat_val(sd_m[j][g])); }
                        }
                        println!();
                    }
                } else {
                    if want_mean {
                        println!("Mean");
                        print!("{:>16}", "");
                        for g in 0..=k { print!("  {:>12}", if g < k { fit.group_names[g].clone() } else { "Total".into() }); }
                        println!();
                        for j in 0..p {
                            print!("{:>16}", fit.names[j]);
                            for g in 0..=k { print!("  {:>12}", fmt_stat_val(mean_m[j][g])); }
                            println!();
                        }
                        println!();
                    }
                    if want_min {
                        println!("Min");
                        print!("{:>16}", "");
                        for g in 0..=k { print!("  {:>12}", if g < k { fit.group_names[g].clone() } else { "Total".into() }); }
                        println!();
                        for j in 0..p {
                            print!("{:>16}", fit.names[j]);
                            for g in 0..=k { print!("  {:>12}", fmt_stat_val(min_m[j][g])); }
                            println!();
                        }
                        println!();
                    }
                    if want_max {
                        println!("Max");
                        print!("{:>16}", "");
                        for g in 0..=k { print!("  {:>12}", if g < k { fit.group_names[g].clone() } else { "Total".into() }); }
                        println!();
                        for j in 0..p {
                            print!("{:>16}", fit.names[j]);
                            for g in 0..=k { print!("  {:>12}", fmt_stat_val(max_m[j][g])); }
                            println!();
                        }
                        println!();
                    }
                    if want_sd {
                        println!("Std. dev.");
                        print!("{:>16}", "");
                        for g in 0..=k { print!("  {:>12}", if g < k { fit.group_names[g].clone() } else { "Total".into() }); }
                        println!();
                        for j in 0..p {
                            print!("{:>16}", fit.names[j]);
                            for g in 0..=k { print!("  {:>12}", fmt_stat_val(sd_m[j][g])); }
                            println!();
                        }
                        println!();
                    }
                    println!("N");
                    print!("{:>16}", "");
                    for g in 0..k { print!("  {:>12}", fit.counts[g]); }
                    println!("  {:>12}", fit.n);
                }
            }
            interp.r_matrices.insert("means".into(), to_stata_matrix(p, k + 1, &mean_m));
            Ok(())
        }
        s if s.starts_with("grmean") => {
            let all = opt_low.contains("all");
            let raw = all || (!opt_low.contains("totalstd") && !opt_low.contains("withinstd") && !opt_low.contains("canonical"));
            let gm: Vec<f64> = (0..p)
                .map(|j| fit.means.iter().map(|mg| mg[j]).zip(&fit.counts_w).map(|(v, &c)| v * c).sum::<f64>() / fit.total_w.max(1e-30))
                .collect();
            if !quiet {
                if raw {
                    let mut m = zeros(p, k);
                    for j in 0..p { for g in 0..k { m[j][g] = fit.means[g][j]; } }
                    print_matrix_named("Group means", &fit.names, &fit.group_names, &m, 0);
                }
                if all || opt_low.contains("totalstd") {
                    let mut m = zeros(p, k);
                    for j in 0..p {
                        let sd = fit.total_cov[j][j].max(0.0).sqrt();
                        for g in 0..k { m[j][g] = if sd > 0.0 { (fit.means[g][j] - gm[j]) / sd } else { 0.0 }; }
                    }
                    print_matrix_named("Total-sample standardized group means", &fit.names, &fit.group_names, &m, 0);
                }
                if all || opt_low.contains("withinstd") {
                    let mut m = zeros(p, k);
                    for j in 0..p {
                        let sd = fit.pooled_cov[j][j].max(0.0).sqrt();
                        for g in 0..k { m[j][g] = if sd > 0.0 { (fit.means[g][j] - gm[j]) / sd } else { 0.0 }; }
                    }
                    print_matrix_named("Pooled within-group standardized group means", &fit.names, &fit.group_names, &m, 0);
                }
                if all || opt_low.contains("canonical") {
                    let fnames: Vec<String> = (0..fit.canon_corr.len()).map(|j| format!("function{}", j + 1)).collect();
                    print_matrix_named("Group means on canonical variables", &fit.group_names, &fnames, &fit.canon_means, 0);
                }
            }
            let mut m = zeros(p, k);
            for j in 0..p { for g in 0..k { m[j][g] = fit.means[g][j]; } }
            interp.r_matrices.insert("means".into(), to_stata_matrix(p, k, &m));
            Ok(())
        }
        s if s.starts_with("grdistance") => {
            let is_qda = fit.kind == "qda";
            let pooled_inv = inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p));
            let generalized = opt_low.contains("generalized");
            let priors = if generalized { parse_predict_priors(options, &fit) } else { fit.priors.clone() };
            let mut dist = zeros(k, k);
            for i in 0..k {
                for j in 0..k {
                    let (inv, ld_j) = if is_qda {
                        (
                            inverse(&fit.group_cov[j]).unwrap_or_else(|_| eye(p)),
                            log_det(&fit.group_cov[j]),
                        )
                    } else {
                        (pooled_inv.clone(), 0.0)
                    };
                    let d: Vec<f64> = (0..p).map(|t| fit.means[i][t] - fit.means[j][t]).collect();
                    let mut q = 0.0;
                    for a in 0..p {
                        for b in 0..p {
                            q += d[a] * inv[a][b] * d[b];
                        }
                    }
                    if generalized {
                        let p_term = if priors[j] > 0.0 { -2.0 * priors[j].ln() } else { 0.0 };
                        q += p_term + if is_qda && ld_j.is_finite() { ld_j } else { 0.0 };
                    }
                    dist[i][j] = q;
                }
            }
            if !quiet {
                println!(
                    "{}Mahalanobis squared distances between groups",
                    if generalized { "Generalized " } else { "" }
                );
                print_matrix_named("", &fit.group_names, &fit.group_names, &dist, 0);
            }
            // Store in r(), not e()!
            interp.r_matrices.insert(if generalized { "G" } else { "D" }.into(), to_stata_matrix(k, k, &dist));
            Ok(())
        }
        s if s.starts_with("covariance") || s.starts_with("corr") => {
            let is_corr = s.starts_with("corr");
            let within = opt_low.contains("within") || (!opt_low.contains("total") && !opt_low.contains("between") && !opt_low.contains("groups"));
            let total = opt_low.contains("total");
            let between = opt_low.contains("between");
            let groups = opt_low.contains("groups");
            if within {
                let mut m = fit.pooled_cov.clone();
                if is_corr { m = cov_to_corr(&m); }
                if !quiet {
                    print_matrix_named(
                        if is_corr { "Pooled within-group correlations" } else { "Pooled within-group covariance matrix" },
                        &fit.names, &fit.names, &m, 6,
                    );
                }
                interp.r_matrices.insert(if is_corr { "R" } else { "C" }.into(), to_stata_matrix(p, p, &m));
            }
            if total {
                let mut m = fit.total_cov.clone();
                if is_corr { m = cov_to_corr(&m); }
                if !quiet {
                    print_matrix_named(
                        if is_corr { "Total-sample correlations" } else { "Total-sample covariance matrix" },
                        &fit.names, &fit.names, &m, 6,
                    );
                }
                interp.r_matrices.insert(if is_corr { "R_t" } else { "C_t" }.into(), to_stata_matrix(p, p, &m));
            }
            if between {
                // Between-groups covariance: divide B_SSCP by (k - 1), NOT (n - 1)!
                let gm: Vec<f64> = (0..p)
                    .map(|j| fit.means.iter().map(|mg| mg[j]).zip(&fit.counts_w).map(|(v, &c)| v * c).sum::<f64>() / fit.total_w.max(1e-30))
                    .collect();
                let mut b_cov = zeros(p, p);
                let df_b = (k.saturating_sub(1)).max(1) as f64;
                for g in 0..k {
                    for a in 0..p {
                        for b in 0..p {
                            b_cov[a][b] += fit.counts_w[g] * (fit.means[g][a] - gm[a]) * (fit.means[g][b] - gm[b]) / df_b;
                        }
                    }
                }
                if is_corr { b_cov = cov_to_corr(&b_cov); }
                if !quiet {
                    print_matrix_named(
                        if is_corr { "Between-groups correlations" } else { "Between-groups covariance matrix" },
                        &fit.names, &fit.names, &b_cov, 6,
                    );
                }
                interp.r_matrices.insert(if is_corr { "R_b" } else { "C_b" }.into(), to_stata_matrix(p, p, &b_cov));
            }
            if groups {
                for g in 0..k {
                    let mut m = fit.group_cov[g].clone();
                    if is_corr { m = cov_to_corr(&m); }
                    if !quiet {
                        print_matrix_named(
                            &format!("{} {}", fit.group_names[g], if is_corr { "correlations" } else { "covariance" }),
                            &fit.names, &fit.names, &m, 6,
                        );
                    }
                    interp.r_matrices.insert(format!("{}_{}", if is_corr { "R" } else { "C" }, g + 1), to_stata_matrix(p, p, &m));
                }
            }
            Ok(())
        }
        s if s.starts_with("classfunction") => {
            let inv = inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p));
            let unequal = !fit.prior_equal;
            let adjustequal = opt_low.contains("adjustequal");
            let mut m = zeros(p + 1, k);
            for g in 0..k {
                for i in 0..p {
                    m[i][g] = (0..p).map(|j| fit.means[g][j] * inv[j][i]).sum();
                }
                let mu_inv_mu: f64 = (0..p).map(|i| (0..p).map(|j| fit.means[g][i] * inv[i][j] * fit.means[g][j]).sum::<f64>()).sum();
                let mut c = -0.5 * mu_inv_mu;
                if unequal || adjustequal {
                    c += fit.priors[g].max(1e-300).ln();
                }
                m[p][g] = c;
            }
            let mut rnames = fit.names.clone();
            rnames.push("_cons".into());
            if !quiet {
                print_matrix_named("Classification functions", &rnames, &fit.group_names, &m, 6);
            }
            interp.r_matrices.insert("C".into(), to_stata_matrix(p + 1, k, &m));
            Ok(())
        }
        s if s.starts_with("manova") => {
            let mut wilks = 1.0;
            let mut pillai = 0.0;
            let mut hotelling = 0.0;
            for &l in &fit.canon_eig {
                wilks *= 1.0 / (1.0 + l);
                pillai += l / (1.0 + l);
                hotelling += l;
            }
            if !quiet {
                println!("Multivariate analysis of variance");
                println!("  Number of obs          = {}", fit.n);
                println!("  Wilks' lambda          = {:.7}", wilks);
                println!("  Pillai's trace         = {:.7}", pillai);
                println!("  Lawley-Hotelling trace = {:.7}", hotelling);
            }
            interp.r_results.insert("wilks".into(), Cell::Number(wilks));
            interp.r_results.insert("pillai".into(), Cell::Number(pillai));
            interp.r_results.insert("hotelling".into(), Cell::Number(hotelling));
            Ok(())
        }
        s if s.starts_with("anova") => {
            let df1 = k - 1;
            let df2 = fit.n - k;
            let mut amat = zeros(p, 5);
            if !quiet {
                println!("Univariate ANOVA");
                println!("{:>16} {:>12} {:>8} {:>8} {:>10}", "Variable", "F", "df1", "df2", "Prob>F");
            }
            for j in 0..p {
                let within_ss = fit.pooled_cov[j][j] * df2 as f64;
                let gm: f64 = fit.means.iter().map(|m| m[j]).zip(&fit.counts_w).map(|(v, &c)| v * c).sum::<f64>() / fit.total_w.max(1e-30);
                let between_ss: f64 = (0..k).map(|g| fit.counts_w[g] * (fit.means[g][j] - gm).powi(2)).sum();
                let f = (between_ss / df1.max(1) as f64) / (within_ss / df2.max(1) as f64).max(1e-30);
                let pv = crate::regression::f_sf(f, df1 as f64, df2 as f64);
                amat[j] = vec![within_ss + between_ss, f, df1 as f64, df2 as f64, pv];
                if !quiet {
                    println!("{:>16} {:>12.4} {:>8} {:>8} {:>10.4}", fit.names[j], f, df1, df2, pv);
                }
            }
            interp.r_matrices.insert("anova_stats".into(), to_stata_matrix(p, 5, &amat));
            Ok(())
        }
        s if s.starts_with("canontest") => {
            let r = fit.canon_eig.len();
            if !quiet {
                println!("Canonical discriminant analysis tests");
                println!("  Eigenvalue   Canon. corr.   Wilks' lambda   chi2   df   Prob>chi2");
            }
            let mut cmat = zeros(r, 6);
            for (j, &l) in fit.canon_eig.iter().enumerate() {
                let mut lambda = 1.0;
                for m in j..r {
                    lambda *= 1.0 / (1.0 + fit.canon_eig[m]);
                }
                let df = (p - j) * (k - 1 - j);
                let chi2 = -(fit.n as f64 - 1.0 - (p as f64 + k as f64) / 2.0) * lambda.ln();
                let pv = chi2_sf(chi2.max(0.0), df as f64);
                cmat[j] = vec![l, fit.canon_corr[j], lambda, chi2, df as f64, pv];
                if !quiet {
                    println!("  {:>10.6} {:>12.6} {:>14.6} {:>10.4} {:>4} {:>10.4}", l, fit.canon_corr[j], lambda, chi2, df, pv);
                }
            }
            interp.r_matrices.insert("stat".into(), to_stata_matrix(r, 6, &cmat));
            Ok(())
        }
        s if s.starts_with("error") || s.starts_with("err") => {
            let which = if opt_low.contains("loo") { "loo" } else { "resub" };
            let use_pp = opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "pp");
            let unstrat = opt_low.contains("unstrat");
            let nopriors = opt_low.contains("noprior");
            let (keep_idx, eval_priors, cls_all, pr_all) = eval_subset_and_priors(interp, which)?;
            let mut tbl = vec![vec![0usize; k]; k];
            let mut p_mat = zeros(k, k); // P_{j, i}: sum of assigned-group posterior prob over obs from true group j assigned to group i
            let mut n_j = vec![0.0_f64; k];
            let mut n_tot = 0.0_f64;
            for &i in &keep_idx {
                let true_g = fit.group_assign[i];
                if let Some(pred_g) = cls_all.get(i).and_then(|x| *x) {
                    if true_g < k && pred_g < k {
                        tbl[true_g][pred_g] += 1;
                        n_j[true_g] += 1.0;
                        n_tot += 1.0;
                        if let Some(prob_v) = pr_all.get(i).and_then(|pv| pv.get(pred_g)).copied() {
                            if prob_v.is_finite() {
                                p_mat[true_g][pred_g] += prob_v;
                            }
                        }
                    }
                }
            }
            let q_weights: Vec<f64> = if nopriors {
                n_j.iter().map(|&c| c / n_tot.max(1.0)).collect()
            } else {
                eval_priors.clone()
            };
            let mut rates = Vec::with_capacity(k + 1);
            let mut weighted_err = 0.0;
            for g in 0..k {
                let rate = if use_pp {
                    if unstrat {
                        let col_sum: f64 = (0..k).map(|j| p_mat[j][g]).sum();
                        let den = n_tot * q_weights[g];
                        if den > 0.0 { 1.0 - col_sum / den } else { 0.0 }
                    } else {
                        let mut acc = 0.0;
                        for j in 0..k {
                            if n_j[j] > 0.0 {
                                acc += (q_weights[j] / n_j[j]) * p_mat[j][g];
                            }
                        }
                        if q_weights[g] > 0.0 { 1.0 - acc / q_weights[g] } else { 0.0 }
                    }
                } else {
                    let tot: usize = tbl[g].iter().sum();
                    let err = tot - tbl[g][g];
                    if tot > 0 { err as f64 / tot as f64 } else { 0.0 }
                };
                rates.push(rate);
                weighted_err += q_weights[g] * rate;
            }
            rates.push(weighted_err);
            if !quiet {
                println!(
                    "Error rate estimated by {}{}",
                    if which == "loo" { "leave-one-out " } else { "" },
                    if use_pp {
                        if unstrat { "unstratified posterior probability" } else { "stratified posterior probability" }
                    } else {
                        "error count"
                    }
                );
                print!("  {:>16}", fit.group_var);
                for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                println!("  {:>12}", "Total");
                print!("  {:>16}", "Error rate");
                for &r in &rates { print!("  {:>12.4}", r); }
                println!();
            }
            interp.r_matrices.insert("erate_est".into(), to_stata_matrix(1, k + 1, std::slice::from_ref(&rates)));
            Ok(())
        }
        s if s.starts_with("class") => {
            let which = if opt_low.contains("loo") { "loo" } else { "resub" };
            let (keep_idx, _eval_priors, cls_all, _pr_all) = eval_subset_and_priors(interp, which)?;
            let mut tbl = vec![vec![0usize; k]; k];
            for &i in &keep_idx {
                let true_g = fit.group_assign[i];
                if let Some(pred_g) = cls_all.get(i).and_then(|x| *x) {
                    if true_g < k && pred_g < k {
                        tbl[true_g][pred_g] += 1;
                    }
                }
            }
            if !quiet {
                print_classification_table(
                    &fit, &tbl,
                    if which == "loo" { "Leave-one-out classification table" } else { "Classification table" },
                );
            }
            let mat: Mat = tbl.iter().map(|r| r.iter().map(|&v| v as f64).collect()).collect();
            interp.r_matrices.insert("C".into(), to_stata_matrix(k, k, &mat));
            Ok(())
        }
        s if s.starts_with("list") => {
            let use_loo = opt_low.contains("loo");
            let mis_only = opt_low.contains("misclass");
            let show_vars = opt_low.contains("varlist") || opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "var");
            let which = if use_loo { "loo" } else { "resub" };
            let (_keep_idx, eval_priors, cls_all, pr_all) = eval_subset_and_priors(interp, which)?;
            let mut row_to_fit: HashMap<usize, usize> = HashMap::new();
            for (i, &rr) in fit.obs_indices.iter().enumerate() {
                row_to_fit.insert(rr, i);
            }
            // Select dataset rows: respect [if] [in] (including out-of-sample rows!), otherwise estimation sample.
            let ds_opt = interp.dataset.as_ref();
            let target_rows: Vec<usize> = if has_qual {
                let ds = ds_opt.ok_or_else(|| rc_err(2000, "no data in memory"))?;
                let mask = interp.selected_mask(ds, &qualifiers)?;
                (0..ds.row_count()).filter(|&r| mask[r]).collect()
            } else {
                fit.obs_indices.clone()
            };
            // Precompute out-of-sample model artifacts only if needed
            let has_oos = target_rows.iter().any(|r| !row_to_fit.contains_key(r));
            let lda_inv = if has_oos && matches!(fit.kind.as_str(), "lda" | "candisc") {
                Some(inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p)))
            } else {
                None
            };
            let qda_parts = if has_oos && fit.kind == "qda" {
                let inv_c: Vec<Mat> = (0..k).map(|g| inverse(&fit.group_cov[g]).unwrap_or_else(|_| eye(p))).collect();
                let ld: Vec<f64> = (0..k).map(|g| log_det(&fit.group_cov[g])).collect();
                Some((inv_c, ld))
            } else {
                None
            };
            let sample_props: Vec<f64> = if has_oos && fit.kind == "logistic" {
                let tot_w: f64 = fit.obs_weights.iter().sum::<f64>().max(1e-30);
                let mut gc = vec![0.0; k];
                for (i, &g) in fit.train_groups.iter().enumerate() {
                    if g < k { gc[g] += fit.obs_weights.get(i).copied().unwrap_or(1.0); }
                }
                gc.iter().map(|&c| c / tot_w).collect()
            } else {
                Vec::new()
            };
            let grp_col = ds_opt.and_then(|ds| ds.column_index(&fit.group_var).ok());
            if !quiet {
                print!("       Obs");
                if show_vars {
                    for vn in &fit.names {
                        print!("  {:>8}", vn);
                    }
                }
                print!("      True    Class.");
                for g in 0..k { print!("  {:>8}", fit.group_names[g]); }
                println!();
                for rrow in target_rows {
                    let obs = rrow + 1;
                    let (true_opt, pred_opt, probs_row, x_opt): (Option<usize>, Option<usize>, Vec<f64>, Option<Vec<f64>>) =
                        if let Some(&i) = row_to_fit.get(&rrow) {
                            let tg = fit.group_assign.get(i).copied();
                            let pg = cls_all.get(i).and_then(|x| *x);
                            let pr = pr_all.get(i).cloned().unwrap_or_default();
                            let xv = fit.train_rows.get(i).cloned();
                            (tg, pg, pr, xv)
                        } else if let Some(ds) = ds_opt {
                            let tg = grp_col.and_then(|gc| {
                                ds.rows[rrow][gc].as_number().and_then(|v| {
                                    fit.groups.iter().position(|&gv| (gv - v).abs() < 1e-12)
                                })
                            });
                            let xv = eval_terms_row(ds, rrow, &fit.terms);
                            let (pg, pr) = if let Some(ref x) = xv {
                                if use_loo {
                                    (None, vec![f64::NAN; k])
                                } else {
                                    match fit.kind.as_str() {
                                        "lda" | "candisc" => {
                                            let sc = lda_scores(x, &fit.means, lda_inv.as_ref().unwrap(), &eval_priors);
                                            (argmax_with_ties(&sc, &fit.ties, &interp.rng_state), softmax_probs(&sc))
                                        }
                                        "qda" => {
                                            let (ref inv_c, ref ld) = qda_parts.as_ref().unwrap();
                                            let sc = qda_scores(x, &fit.means, inv_c, ld, &eval_priors);
                                            (argmax_with_ties(&sc, &fit.ties, &interp.rng_state), softmax_probs(&sc))
                                        }
                                        "logistic" => {
                                            let (_, pr) = logit_predict_one(x, &fit.logistic_beta, k, &eval_priors, &sample_props);
                                            (argmax_with_ties(&pr, &fit.ties, &interp.rng_state), pr)
                                        }
                                        "knn" => {
                                            let (c_v, p_v) = knn_predict(
                                                &fit.train_rows, &fit.obs_weights, &fit.train_groups, fit.knn_k, k, &eval_priors,
                                                std::slice::from_ref(x), false, &fit.knn_measure, &fit.ties,
                                                fit.knn_whiten.as_ref(), &fit.knn_ranges, &interp.rng_state,
                                            );
                                            (c_v.into_iter().next().unwrap_or(None), p_v.into_iter().next().unwrap_or_else(|| vec![f64::NAN; k]))
                                        }
                                        _ => (None, vec![f64::NAN; k]),
                                    }
                                }
                            } else {
                                (None, vec![f64::NAN; k])
                            };
                            (tg, pg, pr, xv)
                        } else {
                            continue;
                        };
                    let mis = match (true_opt, pred_opt) {
                        (Some(tg), Some(pg)) => tg != pg,
                        (Some(_), None) => true,
                        (None, _) => false,
                    };
                    if mis_only && !mis { continue; }
                    print!("  {:>6}", obs);
                    if show_vars {
                        if let Some(ref x) = x_opt {
                            for &xv in x {
                                print!("  {:>8.4}", xv);
                            }
                        } else {
                            for _ in 0..p {
                                print!("         .");
                            }
                        }
                    }
                    let true_str = true_opt.map(|g| fit.group_names[g].clone()).unwrap_or_else(|| ".".into());
                    let shown = pred_opt.map(|g| fit.group_names[g].clone()).unwrap_or_else(|| ".".into());
                    print!("  {:>9}  {:>9}", true_str, shown);
                    for &pv in &probs_row {
                        if pv.is_finite() {
                            print!("  {:>8.4}", pv);
                        } else {
                            print!("         .");
                        }
                    }
                    println!();
                }
            }
            Ok(())
        }
        s if s.starts_with("load") => {
            // Check "totalstand" BEFORE "stand" so it is not shadowed!
            let want_total = opt_low.contains("totalstand");
            let want_unstd = opt_low.contains("unstand");
            let want_std_only = opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "standardized" || t == "std" || t == "stand");
            let all = opt_low.contains("all");
            let show_std = all || want_std_only || (!want_total && !want_unstd);
            let show_total = all || want_total;
            let show_un = all || want_unstd;
            let r = fit.canon_corr.len();
            let fnames: Vec<String> = (0..r).map(|j| format!("function{}", j + 1)).collect();
            if show_std {
                if !quiet {
                    print_matrix_named("Standardized canonical discriminant function coefficients", &fit.names, &fnames, &fit.loadings_std, 0);
                }
                interp.r_matrices.insert("L_std".into(), to_stata_matrix(p, r, &fit.loadings_std));
            }
            if show_total {
                if !quiet {
                    print_matrix_named("Total-sample standardized canonical discriminant function coefficients", &fit.names, &fnames, &fit.loadings_totalstd, 0);
                }
                interp.r_matrices.insert("L_totalstd".into(), to_stata_matrix(p, r, &fit.loadings_totalstd));
            }
            if show_un {
                if !quiet {
                    print_matrix_named("Canonical discriminant function coefficients", &fit.names, &fnames, &fit.loadings_unstd, 0);
                    print!("  {:>14}", "_cons");
                    for j in 0..r { print!("  {:>12}", fmt_stat_val(fit.canon_const[j])); }
                    println!();
                }
                interp.r_matrices.insert("L_unstd".into(), to_stata_matrix(p, r, &fit.loadings_unstd));
            }
            Ok(())
        }
        s if s.starts_with("struct") => {
            let r = fit.canon_corr.len();
            let fnames: Vec<String> = (0..r).map(|j| format!("function{}", j + 1)).collect();
            if !quiet {
                print_matrix_named("Canonical structure", &fit.names, &fnames, &fit.canon_struct, 0);
            }
            interp.r_matrices.insert("canstruct".into(), to_stata_matrix(p, r, &fit.canon_struct));
            Ok(())
        }
        s if s.starts_with("table") => {
            let tbl = classification_counts(&fit, "resub");
            if !quiet {
                print_classification_table(&fit, &tbl, "Classification table");
            }
            Ok(())
        }
        _ => Err(rc_err(198, format!("estat {main_part} is not valid after discrim"))),
    }
}

fn cov_to_corr(c: &Mat) -> Mat {
    let p = c.len();
    let mut r = zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            let d = (c[i][i] * c[j][j]).sqrt();
            r[i][j] = if d > 0.0 { c[i][j] / d } else { 0.0 };
        }
    }
    r
}
