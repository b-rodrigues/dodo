//! Discriminant analysis commands: discrim lda/qda/logistic/knn, candisc,
//! and their postestimation.

use super::*;
use crate::mv::*;
use crate::output::{print, println};
use crate::regression::{chi2_sf, f_sf};

#[derive(Clone)]
pub(super) struct DiscrimFit {
    pub cmd: String,
    pub kind: String,
    pub names: Vec<String>,
    pub group_var: String,
    pub groups: Vec<f64>,
    pub group_names: Vec<String>,
    pub priors: Vec<f64>,
    pub prior_equal: bool,
    pub n: usize,
    pub counts: Vec<usize>,
    pub means: Vec<Vec<f64>>,
    pub pooled_cov: Mat,
    pub group_cov: Vec<Mat>,
    pub obs_indices: Vec<usize>,
    pub group_assign: Vec<usize>, // true group index per included observation
    pub class_resub: Vec<Option<usize>>,
    pub class_loo: Vec<Option<usize>>,
    pub prob_resub: Vec<Vec<f64>>,
    pub prob_loo: Vec<Vec<f64>>,
    pub canon_eig: Vec<f64>,
    pub canon_corr: Vec<f64>,
    pub canon_coef: Mat, // p x r standardized-ish unstandardized
    pub canon_const: Vec<f64>,
    pub canon_struct: Mat,
    pub canon_means: Mat, // g x r
    pub loadings_unstd: Mat, // p x r
    pub loadings_std: Mat,
    pub knn_k: usize,
    pub sample_mask: Vec<bool>,
    pub ties: String,
    pub logistic_beta: Mat, // k-1 x (p+1)
    pub train_rows: Vec<Vec<f64>>,
    pub train_groups: Vec<usize>,
    pub knn_measure: String,
}

fn parse_paren_any(opt: &str, names: &[&str]) -> Option<String> {
    parse_paren_option(opt, names)
}

fn parse_priors(spec: &str, counts: &[usize], n: usize) -> Result<(Vec<f64>, bool), String> {
    let low = spec.trim().to_ascii_lowercase();
    let k = counts.len();
    if low.is_empty() || low.starts_with("equal") || low == "e" {
        return Ok((vec![1.0 / k as f64; k], true));
    }
    if low.starts_with("prop") || low == "p" {
        return Ok((counts.iter().map(|&c| c as f64 / n as f64).collect(), false));
    }
    let vals: Vec<f64> = low.split_whitespace().filter_map(|x| x.parse::<f64>().ok()).collect();
    if vals.len() == k {
        let s: f64 = vals.iter().sum();
        return Ok((vals.iter().map(|v| v / s).collect(), false));
    }
    Ok((vec![1.0 / k as f64; k], true))
}

fn group_label(ds: &Dataset, var: &str, val: f64) -> String {
    let key = if (val - val.round()).abs() < 1e-9 { format!("{}", val.round() as i64) } else { format!("{}", val) };
    super::coef_table::lookup_value_label(Some(ds), var, &key).unwrap_or(key)
}

fn fit_covariance(rows: &[Vec<f64>], means: &[f64]) -> Mat {
    let p = means.len();
    let n = rows.len();
    let mut c = zeros(p, p);
    for r in rows {
        for i in 0..p {
            let di = r[i] - means[i];
            for j in 0..p {
                c[i][j] += di * (r[j] - means[j]);
            }
        }
    }
    let den = if n > 1 { (n - 1) as f64 } else { 1.0 };
    for i in 0..p { for j in 0..p { c[i][j] /= den; } }
    c
}

fn means_of(rows: &[Vec<f64>], p: usize) -> Vec<f64> {
    let mut m = vec![0.0; p];
    for r in rows { for j in 0..p { m[j] += r[j]; } }
    if !rows.is_empty() { for v in &mut m { *v /= rows.len() as f64; } }
    m
}

fn lda_scores(x: &[f64], means: &[Vec<f64>], inv: &Mat, priors: &[f64]) -> Vec<f64> {
    let k = means.len();
    let p = x.len();
    let mut scores = vec![0.0; k];
    for g in 0..k {
        let mu = &means[g];
        let mut mx = 0.0;
        for i in 0..p {
            let mut v = 0.0;
            for j in 0..p { v += inv[i][j] * mu[j]; }
            mx += x[i] * v;
        }
        let mut mm = 0.0;
        for i in 0..p {
            let mut v = 0.0;
            for j in 0..p { v += inv[i][j] * mu[j]; }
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
            for j in 0..p { q += d[i] * inv_cov[g][i][j] * d[j]; }
        }
        scores[g] = -0.5 * logdet[g] - 0.5 * q + priors[g].max(1e-300).ln();
    }
    scores
}

fn argmax_with_ties(scores: &[f64], ties: &str) -> Option<usize> {
    let mut best = f64::NEG_INFINITY;
    for &s in scores { if s > best { best = s; } }
    if !best.is_finite() { return None; }
    let tied: Vec<usize> = scores.iter().enumerate().filter(|(_, &s)| (s - best).abs() <= 1e-10).map(|(i, _)| i).collect();
    if tied.len() == 1 { Some(tied[0]) }
    else if ties.starts_with("first") { Some(tied[0]) }
    else if ties.starts_with("nearest") || ties.starts_with("random") { Some(tied[0]) }
    else { None }
}

fn softmax_probs(scores: &[f64]) -> Vec<f64> {
    let m = scores.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let ex: Vec<f64> = scores.iter().map(|s| (s - m).exp()).collect();
    let sum: f64 = ex.iter().sum();
    if sum > 0.0 { ex.iter().map(|v| v / sum).collect() } else { vec![1.0 / scores.len() as f64; scores.len()] }
}

fn lda_predict_all(
    rows: &[Vec<f64>],
    means: &[Vec<f64>],
    inv: &Mat,
    priors: &[f64],
    ties: &str,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let mut cls = Vec::new();
    let mut probs = Vec::new();
    for x in rows {
        let sc = lda_scores(x, means, inv, priors);
        cls.push(argmax_with_ties(&sc, ties));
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
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let mut cls = Vec::new();
    let mut probs = Vec::new();
    for x in rows {
        let sc = qda_scores(x, means, inv_cov, logdet, priors);
        cls.push(argmax_with_ties(&sc, ties));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

fn lda_loo_predict(
    rows: &[Vec<f64>],
    groups: &[usize],
    k: usize,
    p: usize,
    priors_kind: &str,
    priors: &[f64],
    ties: &str,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let n = rows.len();
    let mut cls = Vec::with_capacity(n);
    let mut probs = Vec::with_capacity(n);
    for i in 0..n {
        let mut sums = vec![vec![0.0; p]; k];
        let mut counts = vec![0usize; k];
        for t in 0..n {
            if t == i { continue; }
            let g = groups[t];
            counts[g] += 1;
            for j in 0..p { sums[g][j] += rows[t][j]; }
        }
        let means: Vec<Vec<f64>> = (0..k).map(|g| {
            if counts[g] > 0 { sums[g].iter().map(|v| v / counts[g] as f64).collect() } else { vec![0.0; p] }
        }).collect();
        let mut within = zeros(p, p);
        for t in 0..n {
            if t == i { continue; }
            let g = groups[t];
            for a in 0..p {
                let da = rows[t][a] - means[g][a];
                for b in 0..p { within[a][b] += da * (rows[t][b] - means[g][b]); }
            }
        }
        let df = (n as f64 - 1.0 - k as f64).max(1.0);
        for a in 0..p { for b in 0..p { within[a][b] /= df; } }
        let inv = inverse(&within).unwrap_or_else(|_| eye(p));
        let pr: Vec<f64> = if priors_kind == "equal" { vec![1.0 / k as f64; k] }
            else if priors_kind == "proportional" { counts.iter().map(|&c| c as f64 / (n as f64 - 1.0)).collect() }
            else { priors.to_vec() };
        let sc = lda_scores(&rows[i], &means, &inv, &pr);
        cls.push(argmax_with_ties(&sc, ties));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

fn qda_loo_predict(
    rows: &[Vec<f64>],
    groups: &[usize],
    k: usize,
    p: usize,
    priors_kind: &str,
    priors: &[f64],
    ties: &str,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let n = rows.len();
    let mut cls = Vec::with_capacity(n);
    let mut probs = Vec::with_capacity(n);
    for i in 0..n {
        let mut group_rows: Vec<Vec<Vec<f64>>> = vec![Vec::new(); k];
        for t in 0..n {
            if t == i { continue; }
            group_rows[groups[t]].push(rows[t].clone());
        }
        let counts: Vec<usize> = group_rows.iter().map(|v| v.len()).collect();
        let mut means = Vec::new();
        let mut inv_cov = Vec::new();
        let mut logdet = Vec::new();
        for g in 0..k {
            let mu = means_of(&group_rows[g], p);
            let cov = fit_covariance(&group_rows[g], &mu);
            let ld = log_det(&cov);
            means.push(mu);
            inv_cov.push(inverse(&cov).unwrap_or_else(|_| eye(p)));
            logdet.push(ld);
        }
        let pr: Vec<f64> = if priors_kind == "equal" { vec![1.0 / k as f64; k] }
            else if priors_kind == "proportional" { counts.iter().map(|&c| c as f64 / (n as f64 - 1.0)).collect() }
            else { priors.to_vec() };
        let sc = qda_scores(&rows[i], &means, &inv_cov, &logdet, &pr);
        cls.push(argmax_with_ties(&sc, ties));
        probs.push(softmax_probs(&sc));
    }
    (cls, probs)
}

fn knn_distance(a: &[f64], b: &[f64], measure: &str) -> f64 {
    let l = measure.to_ascii_lowercase();
    if l == "l1" || l.starts_with("abs") || l == "manhattan" {
        a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum()
    } else if l.starts_with("corr") || l.starts_with("cos") {
        let ma = a.iter().sum::<f64>() / a.len().max(1) as f64;
        let mb = b.iter().sum::<f64>() / b.len().max(1) as f64;
        let mut sxy = 0.0; let mut sxx = 0.0; let mut syy = 0.0;
        for i in 0..a.len() {
            let x = a[i] - ma; let y = b[i] - mb;
            sxy += x * y; sxx += x * x; syy += y * y;
        }
        if sxx > 0.0 && syy > 0.0 { 1.0 - sxy / (sxx * syy).sqrt() } else { 1.0 }
    } else if l.starts_with("match") || l.starts_with("jacc") || l.starts_with("dice") {
        let mut aa = 0.0; let mut ab = 0.0;
        for i in 0..a.len() {
            let x = a[i] != 0.0; let y = b[i] != 0.0;
            if x && y { aa += 1.0; } else if x != y { ab += 1.0; }
        }
        if l.starts_with("jacc") { if aa + ab > 0.0 { 1.0 - aa / (aa + ab) } else { 1.0 } }
        else if l.starts_with("dice") { if 2.0 * aa + ab > 0.0 { 1.0 - 2.0 * aa / (2.0 * aa + ab) } else { 1.0 } }
        else { if a.len() > 0 { ab / a.len() as f64 } else { 0.0 } }
    } else {
        a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt()
    }
}

fn knn_predict(
    train: &[Vec<f64>],
    train_groups: &[usize],
    k: usize,
    k_groups: usize,
    priors: &[f64],
    test: &[Vec<f64>],
    loo: bool,
    measure: &str,
    ties: &str,
) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let mut cls = Vec::new();
    let mut probs = Vec::new();
    for (ti, x) in test.iter().enumerate() {
        let mut ds: Vec<(f64, usize)> = Vec::new();
        for (j, y) in train.iter().enumerate() {
            if loo && ti == j { continue; }
            ds.push((knn_distance(x, y, measure), j));
        }
        ds.sort_by(|a, b| a.0.total_cmp(&b.0));
        let kk = k.min(ds.len());
        let mut votes = vec![0.0; k_groups];
        let mut min_dist = vec![f64::INFINITY; k_groups];
        for &(d, j) in ds.iter().take(kk) {
            let g = train_groups[j];
            votes[g] += 1.0;
            if d < min_dist[g] { min_dist[g] = d; }
        }
        // Stata's priors weighting for KNN: posterior proportional votes*priors? approximate
        let mut scores: Vec<f64> = (0..k_groups).map(|g| votes[g] * priors[g]).collect();
        let best = scores.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        if best <= 0.0 {
            cls.push(None);
            probs.push(vec![1.0 / k_groups as f64; k_groups]);
            continue;
        }
        let tied: Vec<usize> = (0..k_groups).filter(|&g| (scores[g] - best).abs() < 1e-12).collect();
        let chosen = if tied.len() == 1 { Some(tied[0]) }
            else if ties.starts_with("nearest") {
                let mut bd = f64::INFINITY; let mut bg = None;
                for &g in &tied { if min_dist[g] < bd { bd = min_dist[g]; bg = Some(g); } }
                bg
            }
            else if ties.starts_with("first") || ties.starts_with("random") { Some(tied[0]) }
            else { None };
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
    groups: &[usize],
    k: usize,
    priors: &[f64],
    max_iter: usize,
) -> Mat {
    // k-1 equations against baseline group k-1, with intercept.
    let n = x.len();
    let p = x.first().map_or(0, Vec::len);
    let d = p + 1;
    let nm = k - 1;
    let mut beta = zeros(nm, d);
    if nm == 0 { return beta; }
    for _it in 0..max_iter.min(200) {
        let mut grad = vec![0.0; nm * d];
        let mut hess = vec![vec![0.0; nm * d]; nm * d];
        for i in 0..n {
            let mut z = vec![0.0; k];
            let row: Vec<f64> = std::iter::once(1.0).chain(x[i].iter().copied()).collect();
            for g in 0..nm {
                for j in 0..d { z[g] += beta[g][j] * row[j]; }
            }
            let m = z.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let ex: Vec<f64> = z.iter().map(|v| (v - m).exp()).collect();
            let sum: f64 = ex.iter().sum();
            let pr: Vec<f64> = ex.iter().map(|v| v / sum).collect();
            for g in 0..nm {
                let ind = if groups[i] == g { 1.0 } else { 0.0 };
                let diff = ind - pr[g];
                for j in 0..d { grad[g * d + j] += diff * row[j]; }
                for h in 0..nm {
                    let w = if g == h { pr[g] * (1.0 - pr[g]) } else { -pr[g] * pr[h] };
                    for a in 0..d {
                        for b in 0..d {
                            hess[g * d + a][h * d + b] += w * row[a] * row[b];
                        }
                    }
                }
            }
        }
        // add small ridge and solve
        for i in 0..nm * d { hess[i][i] += 1e-8; }
        let step = match inverse(&hess) {
            Ok(inv) => {
                let mut v = vec![0.0; nm * d];
                for i in 0..nm * d {
                    for j in 0..nm * d { v[i] += inv[i][j] * grad[j]; }
                }
                v
            }
            Err(_) => grad.clone(),
        };
        let mut max_change = 0.0f64;
        for g in 0..nm {
            for j in 0..d {
                let delta = step[g * d + j];
                beta[g][j] += delta;
                if delta.abs() > max_change { max_change = delta.abs(); }
            }
        }
        if max_change < 1e-10 { break; }
    }
    let _ = priors;
    beta
}

fn logit_predict(x: &[Vec<f64>], beta: &Mat, k: usize) -> (Vec<Option<usize>>, Vec<Vec<f64>>) {
    let nm = beta.len();
    let mut cls = Vec::new();
    let mut probs = Vec::new();
    for xi in x {
        let mut z = vec![0.0; k];
        let row: Vec<f64> = std::iter::once(1.0).chain(xi.iter().copied()).collect();
        for g in 0..nm {
            for j in 0..row.len() { z[g] += beta[g][j] * row[j]; }
        }
        let m = z.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let ex: Vec<f64> = z.iter().map(|v| (v - m).exp()).collect();
        let s: f64 = ex.iter().sum();
        let pr: Vec<f64> = ex.iter().map(|v| v / s).collect();
        let mut best = 0; let mut bv = pr[0];
        for g in 1..k { if pr[g] > bv { bv = pr[g]; best = g; } }
        cls.push(Some(best));
        probs.push(pr);
    }
    (cls, probs)
}

fn compute_canonical(
    rows: &[Vec<f64>],
    groups: &[usize],
    k: usize,
    p: usize,
    means: &[Vec<f64>],
    pooled_cov: &Mat,
) -> (Vec<f64>, Vec<f64>, Mat, Vec<f64>, Mat, Mat, Mat) {
    // Within SSCP W and between SSCP B
    let n = rows.len();
    let mut w = zeros(p, p);
    for i in 0..n {
        let g = groups[i];
        for a in 0..p {
            let da = rows[i][a] - means[g][a];
            for b in 0..p { w[a][b] += da * (rows[i][b] - means[g][b]); }
        }
    }
    let gm = means_of(rows, p);
    let mut b = zeros(p, p);
    for g in 0..k {
        let ng = rows.iter().filter(|_| false).count(); // placeholder
        let _ = ng;
        let cnt = groups.iter().filter(|&&x| x == g).count() as f64;
        for a in 0..p {
            for bb in 0..p { b[a][bb] += cnt * (means[g][a] - gm[a]) * (means[g][bb] - gm[bb]); }
        }
    }
    let wcov = scale(&w, 1.0 / (n as f64 - k as f64).max(1.0));
    let (evals, evecs) = generalized_eigen_symmetric(&b, &w);
    let r = p.min(k - 1);
    let eig = evals.iter().take(r).copied().collect::<Vec<_>>();
    let canon_corr: Vec<f64> = eig.iter().map(|&l| (l / (1.0 + l)).sqrt().min(1.0)).collect();
    // canonical coefficients: eigenvectors scaled to within variance 1: v = evecs; w' W? generalized returns v' W v = 1/λ
    let mut coef = zeros(p, r);
    let mut structm = zeros(p, r);
    for j in 0..r {
        let mut v: Vec<f64> = (0..p).map(|i| evecs[i][j]).collect();
        // scale so v' W v = 1 (i.e., v' wcov v = df)
        let mut vw = 0.0;
        for a in 0..p { for bb in 0..p { vw += v[a] * wcov[a][bb] * v[bb]; } }
        let sc = if vw > 0.0 { 1.0 / vw.sqrt() } else { 1.0 };
        for x in &mut v { *x *= sc; }
        for i in 0..p { coef[i][j] = v[i]; }
        // structure: corr(x, canonical score) proportional W v / sqrt? use cov(x, v'x)/sd
        let wv = matvec(&wcov, &v);
        let var: f64 = (0..p).map(|i| v[i] * wv[i]).sum();
        for i in 0..p {
            let cov_i: f64 = (0..p).map(|j| wcov[i][j] * v[j]).sum();
            structm[i][j] = if var > 0.0 { (cov_i / var.sqrt()) / pooled_cov[i][i].max(1e-30).sqrt() } else { 0.0 };
        }
    }
    let mut cmeans = zeros(k, r);
    for g in 0..k {
        for j in 0..r {
            let mut s = 0.0;
            for i in 0..p { s += (means[g][i] - gm[i]) * coef[i][j]; }
            cmeans[g][j] = s;
        }
    }
    let mut stdload = zeros(p, r);
    // standardized by pooled SD? Stata standardized loadings use pooled within-group SDs
    for i in 0..p {
        let sd = pooled_cov[i][i].max(0.0).sqrt();
        for j in 0..r { stdload[i][j] = coef[i][j] * sd; }
    }
    let mut unstd = coef.clone();
    // constant: center canonical function so group means weighted average? canonical discriminant functions are centered at grand mean
    let mut cconst = vec![0.0; r];
    for j in 0..r {
        let mut s = 0.0;
        for i in 0..p { s += gm[i] * unstd[i][j]; }
        cconst[j] = -s;
    }
    // sign convention: make largest loading positive (as Stata)
    for j in 0..r {
        let mi = 0;
        if unstd[mi][j] < 0.0 {
            for i in 0..p { unstd[i][j] = -unstd[i][j]; stdload[i][j] = -stdload[i][j]; structm[i][j] = -structm[i][j]; cconst[j] = -cconst[j]; }
            for g in 0..k { cmeans[g][j] = -cmeans[g][j]; }
        }
    }
    (eig, canon_corr, unstd, cconst, structm, cmeans, stdload)
}

fn print_classification_table(
    ds: &Dataset,
    fit: &DiscrimFit,
    table: &[Vec<usize>],
    title: &str,
) {
    let k = fit.groups.len();
    println!("{title}");
    println!();
    println!("       Key");
    println!();
    println!("       Number");
    println!("       Percent");
    println!();
    println!("                                  Classified");
    print!("  True {:>10}", fit.group_var);
    for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
    println!("  {:>8}", "Total");
    for i in 0..k {
        print!("  {:>15}", fit.group_names[i]);
        let rowsum: usize = table[i].iter().sum();
        for j in 0..k { print!("  {:>12}", table[i][j]); }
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
    print!("  {:>15}", "");
    for j in 0..k {
        let colsum: usize = (0..k).map(|i| table[i][j]).sum();
        print!("  {:>12.2}", if fit.n > 0 { colsum as f64 / fit.n as f64 * 100.0 } else { 0.0 });
    }
    println!("  {:>8.2}", 100.0);
    println!();
    println!("       Priors");
    for g in 0..k { print!("  {:>12.4}", fit.priors[g]); }
    println!();
    let _ = ds;
}

fn classification_counts(fit: &DiscrimFit, which: &str) -> Vec<Vec<usize>> {
    let k = fit.groups.len();
    let mut tbl = vec![vec![0usize; k]; k];
    let classes = if which == "loo" { &fit.class_loo } else { &fit.class_resub };
    for (idx, cl) in classes.iter().enumerate() {
        let trueg = fit.group_assign[idx];
        if trueg < k {
            if let Some(pred) = cl {
                if *pred < k { tbl[trueg][*pred] += 1; }
            }
        }
    }
    tbl
}

fn parse_discrim_common(options: &str) -> (String, String, String, String, bool, bool, bool, usize, String, String, Option<String>) {
    let mut group = String::new();
    let mut priors = "equal".to_string();
    let mut lootable = false;
    let mut ties = "missing".to_string();
    let mut notable = false;
    let mut no_coef = false;
    let mut no_stats = false;
    let mut k = 5usize;
    let mut measure = "L2".to_string();
    let mut priors_spec = String::new();
    let mut ties_spec = String::new();
    let mut _mahal = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_any(&opt, &["group", "gr"]) { group = inner.trim().to_string(); }
        else if let Some(inner) = parse_paren_any(&opt, &["priors", "prior", "pr"]) { priors = inner.trim().to_ascii_lowercase(); priors_spec = inner.trim().to_string(); }
        else if let Some(inner) = parse_paren_any(&opt, &["ties", "tie"]) { ties = inner.trim().to_ascii_lowercase(); ties_spec = inner.trim().to_string(); }
        else if let Some(inner) = parse_paren_any(&opt, &["k"]) { k = inner.trim().parse().unwrap_or(5); }
        else if let Some(inner) = parse_paren_any(&opt, &["measure", "meas"]) { measure = inner.trim().to_ascii_lowercase(); }
        else if low.starts_with("lootable") { lootable = true; }
        else if low.starts_with("notable") { notable = true; }
        else if low.starts_with("nostats") { no_stats = true; }
        else if low.starts_with("nocoef") { no_coef = true; }
        else if low.starts_with("mahalanobis") { _mahal = true; }
        else if low == "nolog" || low == "log" || low.starts_with("s2d") || low.starts_with("nomeans") || low.starts_with("nostruct") || low.starts_with("nopriors") || low.starts_with("priors") {
        }
    }
    (group, priors, priors_spec, ties, lootable, notable, no_coef, k, measure, ties_spec, if no_stats { None } else { Some("".into()) })
}

fn parse_discrim_fit(
    interp: &mut Interpreter,
    kind: &str,
    rest: &str,
    quiet: bool,
) -> Result<DiscrimFit, String> {
    let (main_all, options) = split_comma(rest);
    let (main_nw, weight) = split_weight_clause(main_all)?;
    let (var_part, qualifiers) = split_qualifiers(&main_nw)?;
    let _ = weight;
    let (group_spec, priors_kind, priors_spec, ties, lootable, notable, _no_coef, knn_k, measure, _ties_spec, _no_stats) = parse_discrim_common(options);
    if group_spec.is_empty() {
        return Err(rc_err(198, "option group() is required"));
    }
    let group_var = group_spec.split_whitespace().next().unwrap_or("").to_string();
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    // strip factor prefixes like i.
    let var_part_clean: String = var_part
        .split_whitespace()
        .map(|t| t.split_once('.').map(|x| x.1).unwrap_or(t))
        .collect::<Vec<_>>()
        .join(" ");
    let cols = expand_varlist_columns(ds, &var_part_clean)?;
    if cols.is_empty() { return Err(rc_err(100, "varlist required")); }
    let gcol = ds.column_index(&group_var)?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let mut obs_indices = Vec::new();
    let mut rows = Vec::new();
    let mut raw_groups: Vec<f64> = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] { continue; }
        let gv = match ds.rows[r][gcol].as_number() { Some(v) => v, None => continue };
        let mut vals = Vec::with_capacity(cols.len());
        let mut ok = true;
        for &c in &cols {
            if let Some(v) = ds.rows[r][c].as_number() { vals.push(v); } else { ok = false; break; }
        }
        if ok { obs_indices.push(r); rows.push(vals); raw_groups.push(gv); }
    }
    if rows.len() < 2 { return Err(rc_err(2001, "insufficient observations")); }
    let mut groups_sorted = raw_groups.clone();
    groups_sorted.sort_by(|a, b| a.total_cmp(b));
    groups_sorted.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
    let k = groups_sorted.len();
    if k < 2 { return Err(rc_err(2001, "group variable must have at least 2 groups")); }
    let p = cols.len();
    let n = rows.len();
    let group_assign: Vec<usize> = raw_groups.iter().map(|g| groups_sorted.iter().position(|x| (x - g).abs() < 1e-12).unwrap_or(0)).collect();
    let counts: Vec<usize> = (0..k).map(|g| group_assign.iter().filter(|&&x| x == g).count()).collect();
    let (priors, prior_equal) = parse_priors(&priors_spec, &counts, n)?;
    let group_names: Vec<String> = groups_sorted.iter().map(|&g| group_label(ds, &group_var, g)).collect();
    let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let means: Vec<Vec<f64>> = (0..k).map(|g| {
        let gr: Vec<Vec<f64>> = rows.iter().enumerate().filter(|(i, _)| group_assign[*i] == g).map(|(_, r)| r.clone()).collect();
        means_of(&gr, p)
    }).collect();
    let group_cov: Vec<Mat> = (0..k).map(|g| {
        let gr: Vec<Vec<f64>> = rows.iter().enumerate().filter(|(i, _)| group_assign[*i] == g).map(|(_, r)| r.clone()).collect();
        fit_covariance(&gr, &means[g])
    }).collect();
    // pooled covariance
    let mut pooled = zeros(p, p);
    for g in 0..k {
        let df = counts[g].saturating_sub(1) as f64;
        for a in 0..p { for b in 0..p { pooled[a][b] += df * group_cov[g][a][b]; } }
    }
    let dfw = (n as f64 - k as f64).max(1.0);
    for a in 0..p { for b in 0..p { pooled[a][b] /= dfw; } }
    let mut fit = DiscrimFit {
        cmd: if kind == "candisc" { "candisc".into() } else { "discrim".into() },
        kind: kind.to_string(),
        names,
        group_var: group_var.clone(),
        groups: groups_sorted,
        group_names,
        priors: priors.clone(),
        prior_equal,
        n,
        counts,
        means: means.clone(),
        pooled_cov: pooled.clone(),
        group_cov: group_cov.clone(),
        obs_indices,
        group_assign: group_assign.clone(),
        class_resub: Vec::new(),
        class_loo: Vec::new(),
        prob_resub: Vec::new(),
        prob_loo: Vec::new(),
        canon_eig: Vec::new(),
        canon_corr: Vec::new(),
        canon_coef: zeros(p, 0),
        canon_const: Vec::new(),
        canon_struct: zeros(p, 0),
        canon_means: zeros(k, 0),
        loadings_unstd: zeros(p, 0),
        loadings_std: zeros(p, 0),
        knn_k,
        sample_mask: mask,
        ties: ties.clone(),
        logistic_beta: zeros(k.saturating_sub(1), p + 1),
        train_rows: rows.clone(),
        train_groups: group_assign.clone(),
        knn_measure: measure.clone(),
    };
    match kind {
        "lda" | "candisc" => {
            let inv = inverse(&pooled).unwrap_or_else(|_| eye(p));
            let (cls, probs) = lda_predict_all(&rows, &means, &inv, &priors, &ties);
            fit.class_resub = cls;
            fit.prob_resub = probs;
            let pk = if priors_kind.starts_with("prop") { "proportional" } else if priors_kind.starts_with("equal") { "equal" } else { "given" };
            let (lcls, lprobs) = lda_loo_predict(&rows, &group_assign, k, p, pk, &priors, &ties);
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
            let (eig, ccorr, mut coef, cconst, structm, cmeans, mut stdload) =
                compute_canonical(&rows, &group_assign, k, p, &means, &pooled);
            // align columns to r=min(p,k-1)
            // compute_canonical already returns r columns
            fit.canon_eig = eig;
            fit.canon_corr = ccorr;
            fit.loadings_unstd = coef.clone();
            fit.canon_coef = coef.clone();
            fit.canon_const = cconst;
            fit.canon_struct = structm;
            fit.canon_means = cmeans;
            let _ = &mut stdload;
            fit.loadings_std = stdload.clone();
        }
        "qda" => {
            let inv_cov: Vec<Mat> = (0..k).map(|g| inverse(&group_cov[g]).unwrap_or_else(|_| eye(p))).collect();
            let logdet: Vec<f64> = (0..k).map(|g| log_det(&group_cov[g])).collect();
            let (cls, probs) = qda_predict_all(&rows, &means, &inv_cov, &logdet, &priors, &ties);
            fit.class_resub = cls;
            fit.prob_resub = probs;
            let pk = if priors_kind.starts_with("prop") { "proportional" } else if priors_kind.starts_with("equal") { "equal" } else { "given" };
            let (lcls, lprobs) = qda_loo_predict(&rows, &group_assign, k, p, pk, &priors, &ties);
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
        }
        "logistic" => {
            let beta = multinomial_logit_fit(&rows, &group_assign, k, &priors, 100);
            let (cls, probs) = logit_predict(&rows, &beta, k);
            fit.class_resub = cls.clone();
            fit.class_loo = cls;
            fit.prob_resub = probs.clone();
            fit.prob_loo = probs;
            fit.logistic_beta = beta;
        }
        "knn" => {
            let (cls, probs) = knn_predict(&rows, &group_assign, knn_k, k, &priors, &rows, false, &measure, &ties);
            fit.class_resub = cls;
            fit.prob_resub = probs;
            let (lcls, lprobs) = knn_predict(&rows, &group_assign, knn_k, k, &priors, &rows, true, &measure, &ties);
            fit.class_loo = lcls;
            fit.prob_loo = lprobs;
        }
        _ => return Err(rc_err(198, format!("unknown discrim method {kind}"))),
    }
    // Store e() results
    let mut e = HashMap::new();
    e.insert("cmd".into(), Cell::String(if kind == "candisc" { "candisc".into() } else { "discrim".into() }));
    e.insert("cmdline".into(), Cell::String(format!("discrim {kind} {rest}")));
    e.insert("kind".into(), Cell::String(kind.into()));
    e.insert("N".into(), Cell::Number(n as f64));
    e.insert("ngroups".into(), Cell::Number(k as f64));
    e.insert("prior_eq".into(), Cell::Number(if prior_equal { 1.0 } else { 0.0 }));
    e.insert("predict".into(), Cell::String("discrim_predict".into()));
    e.insert("estat_cmd".into(), Cell::String("discrim_estat".into()));
    interp.e_results = e;
    interp.e_matrices.clear();
    if let Some(_) = Some(()) {
        let mut tbl_mat = zeros(k, k);
        for i in 0..k {
            let cnt = classification_counts(&fit, "resub");
            for j in 0..k { tbl_mat[i][j] = cnt[i][j] as f64; }
        }
        interp.e_matrices.insert("table".into(), to_stata_matrix(k, k, &tbl_mat));
    }
    interp.e_sample = Some(fit.sample_mask.clone());
    interp.mv_state.last_discrim = Some(fit.clone());
    if !quiet {
        if kind != "candisc" {
            println!("{} discriminant analysis", match kind {
                "lda" => "Linear", "qda" => "Quadratic", "logistic" => "Logistic", "knn" => "Kth-nearest-neighbor", _ => "Linear"
            });
            if !notable {
                let tbl = classification_counts(&fit, "resub");
                print_classification_table(ds, &fit, &tbl, "Resubstitution classification summary");
            }
            if lootable {
                let tbl = classification_counts(&fit, "loo");
                print_classification_table(ds, &fit, &tbl, "Leave-one-out classification summary");
            }
        } else {
            print_candisc(&fit, ds);
        }
    }
    Ok(fit)
}

fn print_candisc(fit: &DiscrimFit, ds: &Dataset) {
    let k = fit.groups.len();
    let p = fit.names.len();
    let r = fit.canon_corr.len();
    println!("Canonical linear discriminant analysis");
    println!("                                                   Number of obs     = {:>8}", fit.n);
    println!("                                                   Groups            = {:>8}", k);
    println!("                                                   Variables         = {:>8}", p);
    println!("                                                   Canonical corr.   = {:>8}", r);
    println!();
    println!("Canonical discriminant functions");
    for j in 0..r {
        println!("  Function{}: eigenvalue = {:.6}  canonical corr = {:.6}", j + 1, fit.canon_eig[j], fit.canon_corr[j]);
    }
    println!();
    println!("Standardized canonical discriminant function coefficients");
    print!("{:>16}", "");
    for j in 0..r { print!("{:>12}", format!("function{}", j + 1)); }
    println!();
    for i in 0..p {
        print!("{:>16}", fit.names[i]);
        for j in 0..r { print!("{:>12.6}", fit.loadings_std.get(i).and_then(|row| row.get(j)).copied().unwrap_or(0.0));
        }
        println!();
    }
    println!();
    println!("Canonical structure");
    print!("{:>16}", "");
    for j in 0..r { print!("{:>12}", format!("function{}", j + 1)); }
    println!();
    for i in 0..p {
        print!("{:>16}", fit.names[i]);
        for j in 0..r { print!("{:>12.6}", fit.canon_struct.get(i).and_then(|row| row.get(j)).copied().unwrap_or(0.0)); }
        println!();
    }
    println!();
    println!("Group means on canonical variables");
    print!("{:>16}", "");
    for j in 0..r { print!("{:>12}", format!("function{}", j + 1)); }
    println!();
    for g in 0..k {
        print!("{:>16}", fit.group_names[g]);
        for j in 0..r { print!("{:>12.6}", fit.canon_means.get(g).and_then(|row| row.get(j)).copied().unwrap_or(0.0)); }
        println!();
    }
    let _ = ds;
    let tbl = classification_counts(fit, "resub");
    print_classification_table(ds, fit, &tbl, "Resubstitution classification summary");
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
        if spec.trim().eq_ignore_ascii_case("equal") { return vec![1.0 / fit.groups.len() as f64; fit.groups.len()]; }
        if spec.trim().eq_ignore_ascii_case("proportional") {
            let n: usize = fit.counts.iter().sum();
            return fit.counts.iter().map(|&c| c as f64 / n.max(1) as f64).collect();
        }
        let vals: Vec<f64> = spec.split(|c: char| c == ',' || c.is_whitespace()).filter_map(|s| s.parse().ok()).collect();
        if vals.len() == fit.groups.len() {
            let s: f64 = vals.iter().sum();
            if s > 0.0 { return vals.iter().map(|v| v / s).collect(); }
        }
    }
    fit.priors.clone()
}

fn expand_newvars(spec: &str, n_expand: usize) -> Vec<String> {
    let mut out = Vec::new();
    for tok in spec.split(|c: char| c == ',' || c.is_whitespace()).filter(|t| !t.is_empty()) {
        if tok.contains('*') {
            for i in 1..=n_expand { out.push(tok.replace('*', &i.to_string())); }
        } else { out.push(tok.to_string()); }
    }
    out
}

pub(super) fn exec_discrim_predict(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp.mv_state.last_discrim.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options_comma) = split_comma(rest);
    // Allow options without comma, as in manual `predict clscr*, clscore`.
    let (mut spec, qualifiers) = split_qualifiers(main)?;
    let mut options = options_comma.to_string();
    // pull known statistic tokens out of main if no comma
    let known = ["classification", "class", "looclass", "pr", "loopr", "clscore", "dscore", "mahalanobis", "loomahal"];
    let mut extra_opts: Vec<String> = Vec::new();
    let mut keep: Vec<String> = Vec::new();
    for tok in spec.split_whitespace() {
        let low = tok.to_ascii_lowercase();
        if known.contains(&low.as_str()) || low.starts_with("priors(") || low.starts_with("group(") {
            extra_opts.push(tok.to_string());
        } else { keep.push(tok.to_string()); }
    }
    spec = keep.join(" ");
    if !extra_opts.is_empty() { if !options.is_empty() { options.push(' '); } options.push_str(&extra_opts.join(" ")); }
    let opt_low = options.to_ascii_lowercase();
    if spec.trim().is_empty() { return Err(rc_err(198, "predict requires new variable")); }
    let p = fit.names.len();
    let k = fit.groups.len();
    let r = fit.canon_corr.len();
    let priors = parse_predict_priors(&options, &fit);

    let is_dscore = opt_low.contains("dscore");
    let is_clscore = opt_low.contains("clscore");
    let is_mahal = opt_low.contains("mahalanobis") || opt_low.contains("loomahal");
    let is_loopr = opt_low.contains("loopr");
    let is_looclass = opt_low.contains("looclass");
    let is_prob = !is_dscore && !is_clscore && !is_mahal && (opt_low.contains(" pr") || opt_low.contains(",pr") || opt_low.split(|c: char| !c.is_ascii_alphabetic()).any(|t| t == "pr" || t == "probabilities" || t == "probability" || t == "loopr"));
    let is_class = !is_dscore && !is_clscore && !is_mahal && !is_prob && (opt_low.contains("class") || opt_low.contains("looclass") || !opt_low.contains("pr"));
    let n_expand = if is_dscore { r.max(1) } else if is_clscore || is_mahal || is_prob { k } else { 1 };
    let newvars = expand_newvars(&spec, n_expand);
    if newvars.is_empty() { return Err(rc_err(198, "predict requires new variable")); }

    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let var_cols: Vec<usize> = fit.names.iter().map(|nm| ds.column_index(nm)).collect::<Result<Vec<_>, _>>()?;
    let inv = inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p));
    let qda_inv: Vec<Mat> = (0..k).map(|g| inverse(&fit.group_cov[g]).unwrap_or_else(|_| eye(p))).collect();
    let qda_ld: Vec<f64> = (0..k).map(|g| log_det(&fit.group_cov[g])).collect();
    // Map dataset row -> estimation sample index for LOO outputs.
    let mut row_to_fit: std::collections::HashMap<usize, usize> = std::collections::HashMap::new();
    for (i, &rr) in fit.obs_indices.iter().enumerate() { row_to_fit.insert(rr, i); }

    let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; newvars.len()];
    for rrow in 0..ds.row_count() {
        if !mask[rrow] { continue; }
        let mut x = Vec::with_capacity(p);
        let mut ok = true;
        for &c in &var_cols {
            if let Some(v) = ds.rows[rrow][c].as_number() { x.push(v); } else { ok = false; break; }
        }
        if !ok { continue; }
        let in_est = row_to_fit.get(&rrow).copied();
        // Scores / probs
        let (scores_k, probs_k, cls_k, dsc): (Vec<f64>, Vec<f64>, Option<usize>, Vec<f64>) = match fit.kind.as_str() {
            "lda" | "candisc" => {
                let sc = lda_scores(&x, &fit.means, &inv, &priors);
                let d: Vec<f64> = (0..r).map(|j| {
                    let mut s = fit.canon_const.get(j).copied().unwrap_or(0.0);
                    for i in 0..p { s += x[i] * fit.loadings_unstd.get(i).and_then(|row| row.get(j)).copied().unwrap_or(0.0); }
                    s
                }).collect();
                let cl = if is_looclass { in_est.and_then(|ii| fit.class_loo.get(ii).and_then(|v| *v)) } else { argmax_with_ties(&sc, &fit.ties) };
                let pr = if is_loopr { in_est.and_then(|ii| fit.prob_loo.get(ii).cloned()).unwrap_or_else(|| vec![f64::NAN; k]) } else { softmax_probs(&sc) };
                (sc, pr, cl, d)
            }
            "qda" => {
                let sc = qda_scores(&x, &fit.means, &qda_inv, &qda_ld, &priors);
                let cl = if is_looclass { in_est.and_then(|ii| fit.class_loo.get(ii).and_then(|v| *v)) } else { argmax_with_ties(&sc, &fit.ties) };
                let pr = if is_loopr { in_est.and_then(|ii| fit.prob_loo.get(ii).cloned()).unwrap_or_else(|| vec![f64::NAN; k]) } else { softmax_probs(&sc) };
                (sc, pr, cl, vec![])
            }
            "logistic" => {
                let nm = fit.logistic_beta.len();
                let mut z = vec![0.0; k];
                let row: Vec<f64> = std::iter::once(1.0).chain(x.iter().copied()).collect();
                for g in 0..nm { for j in 0..row.len() { z[g] += fit.logistic_beta[g][j] * row[j]; } }
                let m = z.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                let ex: Vec<f64> = z.iter().map(|v| (v - m).exp()).collect();
                let s: f64 = ex.iter().sum();
                let pr: Vec<f64> = ex.iter().map(|v| v / s).collect();
                let mut best = 0; let mut bv = pr[0];
                for g in 1..k { if pr[g] > bv { bv = pr[g]; best = g; } }
                (z, pr, Some(best), vec![])
            }
            "knn" => {
                let loo_req = is_looclass || is_loopr;
                let (cls_v, pr_v) = if loo_req {
                    if let Some(ii) = in_est {
                        let single = vec![x.clone()];
                        let _ = single;
                        // use stored loo results directly
                        let cl = fit.class_loo.get(ii).and_then(|v| *v);
                        let pr = fit.prob_loo.get(ii).cloned().unwrap_or_else(|| vec![f64::NAN; k]);
                        (cl, pr)
                    } else { (None, vec![f64::NAN; k]) }
                } else {
                    let (cls_all, pr_all) = knn_predict(&fit.train_rows, &fit.train_groups, fit.knn_k, k, &priors, std::slice::from_ref(&x), false, &fit.knn_measure, &fit.ties);
                    (cls_all.into_iter().next().unwrap_or(None), pr_all.into_iter().next().unwrap_or(vec![f64::NAN; k]))
                };
                (vec![0.0; k], pr_v, cls_v, vec![])
            }
            _ => (vec![0.0; k], vec![1.0 / k as f64; k], None, vec![]),
        };
        if is_dscore {
            for j in 0..newvars.len() {
                let v = dsc.get(j).copied().unwrap_or(f64::NAN);
                if v.is_finite() { cols[j][rrow] = Cell::Number(v); }
            }
        } else if is_clscore {
            for j in 0..newvars.len() {
                let v = scores_k.get(j).copied().unwrap_or(f64::NAN);
                if v.is_finite() { cols[j][rrow] = Cell::Number(v); }
            }
        } else if is_mahal {
            for j in 0..newvars.len() {
                let g = j.min(k - 1);
                let d: Vec<f64> = (0..p).map(|t| x[t] - fit.means[g][t]).collect();
                let mut q = 0.0;
                for a in 0..p { for b in 0..p { q += d[a] * inv[a][b] * d[b]; } }
                cols[j][rrow] = Cell::Number(q);
            }
        } else if is_prob {
            for j in 0..newvars.len() {
                let v = probs_k.get(j).copied().unwrap_or(f64::NAN);
                if v.is_finite() { cols[j][rrow] = Cell::Number(v); }
            }
        } else {
            if let Some(cidx) = cls_k {
                cols[0][rrow] = Cell::Number(fit.groups[cidx]);
            }
        }
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    for (j, nv) in newvars.iter().enumerate() {
        ds.add_variable(nv.clone(), VariableType::Float, cols[j].clone())?;
    }
    Ok(())
}

fn fmt_stat_val(v: f64) -> String {
    if !v.is_finite() { ".".to_string() }
    else if v == v.round() && v.abs() < 1e12 { format!("{}", v as i64) }
    else {
        let s = format!("{:.7}", v);
        let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
        s
    }
}

fn print_matrix_named(title: &str, row_names: &[String], col_names: &[String], mat: &Mat, digits: usize) {
    println!("{title}");
    print!("{:>16}", "");
    for c in col_names { print!("  {:>12}", c); }
    println!();
    for (i, rn) in row_names.iter().enumerate() {
        print!("{:>16}", rn);
        for j in 0..col_names.len() {
            let v = mat.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
            if digits == 0 { print!("  {:>12}", fmt_stat_val(v)); }
            else { print!("  {:>12.*}", digits, v); }
        }
        println!();
    }
}

pub(super) fn exec_discrim_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp.mv_state.last_discrim.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let low = main.trim().to_ascii_lowercase();
    let opt_low = options.to_ascii_lowercase();
    let dsopt = interp.dataset.as_ref().cloned();
    let p = fit.names.len();
    let k = fit.groups.len();
    match low.as_str() {
        s if s.starts_with("summar") => {
            if !quiet {
                println!("Estimation sample {}", fit.cmd);
                println!("{:>60}Number of obs = {:>8}", "", fit.n);
                println!();
                println!("    Variable              Mean           Std. dev.            Min             Max");
                println!();
                println!("groupvar");
                if let Some(ds) = &dsopt {
                    if let Ok(gc) = ds.column_index(&fit.group_var) {
                        let mut vals = Vec::new();
                        for &r in &fit.obs_indices {
                            if let Some(v) = ds.rows[r][gc].as_number() { vals.push(v); }
                        }
                        if !vals.is_empty() {
                            let n = vals.len() as f64;
                            let mean = vals.iter().sum::<f64>() / n;
                            let sd = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
                            let mn = vals.iter().cloned().fold(f64::INFINITY, f64::min);
                            let mx = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                            println!("  {:>24} {:>12} {:>17} {:>15} {:>15}", fit.group_var, fmt_stat_val(mean), fmt_stat_val(sd), fmt_stat_val(mn), fmt_stat_val(mx));
                        }
                    }
                }
                println!();
                println!("variables");
                for j in 0..p {
                    let mut vals = Vec::new();
                    for i in 0..fit.n { vals.push(fit.means[fit.group_assign[i]][j] + 0.0); }
                    // reconstruct original observations is unnecessary: use group means? store values via dataset
                    if let Some(ds) = &dsopt {
                        if let Ok(c) = ds.column_index(&fit.names[j]) {
                            vals.clear();
                            for &r in &fit.obs_indices {
                                if let Some(v) = ds.rows[r][c].as_number() { vals.push(v); }
                            }
                        }
                    }
                    if vals.is_empty() { continue; }
                    let n = vals.len() as f64;
                    let mean = vals.iter().sum::<f64>() / n;
                    let sd = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
                    let mn = vals.iter().cloned().fold(f64::INFINITY, f64::min);
                    let mx = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    println!("  {:>24} {:>12} {:>17} {:>15} {:>15}", fit.names[j], fmt_stat_val(mean), fmt_stat_val(sd), fmt_stat_val(mn), fmt_stat_val(mx));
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
            if !quiet {
                println!("Estimation sample {}", fit.cmd);
                println!("Summarized by {}", fit.group_var);
                if let Some(ds) = &dsopt {
                    // build per-group matrices
                    let mut stats: Vec<(String, Vec<Vec<f64>>, Vec<f64>)> = Vec::new();
                    // rows: variables; cols: groups + total
                    let compute = |var: &str, mask: &dyn Fn(usize) -> bool| -> Vec<f64> {
                        let mut vals = Vec::new();
                        if let Ok(c) = ds.column_index(var) {
                            for &r in &fit.obs_indices {
                                if mask(r) { if let Some(v) = ds.rows[r][c].as_number() { vals.push(v); } }
                            }
                        }
                        vals
                    };
                    let mut min_m = vec![vec![f64::INFINITY; k + 1]; p];
                    let mut max_m = vec![vec![f64::NEG_INFINITY; k + 1]; p];
                    let mut mean_m = vec![vec![0.0; k + 1]; p];
                    let mut sd_m = vec![vec![0.0; k + 1]; p];
                    for j in 0..p {
                        for g in 0..=k {
                            let vals: Vec<f64> = if g < k {
                                let allow: std::collections::HashSet<usize> = fit.obs_indices.iter().zip(fit.group_assign.iter().filter(|&&gg| gg == g)).map(|(&r, _)| r).collect();
                                // simpler: iterate with index
                                let mut vv = Vec::new();
                                if let Ok(c) = ds.column_index(&fit.names[j]) {
                                    for (ii, &r) in fit.obs_indices.iter().enumerate() {
                                        if fit.group_assign[ii] == g {
                                            if let Some(v) = ds.rows[r][c].as_number() { vv.push(v); }
                                        }
                                    }
                                }
                                let _ = allow;
                                vv
                            } else {
                                let mut vv = Vec::new();
                                if let Ok(c) = ds.column_index(&fit.names[j]) {
                                    for &r in &fit.obs_indices {
                                        if let Some(v) = ds.rows[r][c].as_number() { vv.push(v); }
                                    }
                                }
                                let _ = compute; vv
                            };
                            if !vals.is_empty() {
                                let n = vals.len() as f64;
                                mean_m[j][g] = vals.iter().sum::<f64>() / n;
                                let mn = vals.iter().cloned().fold(f64::INFINITY, f64::min);
                                let mx = vals.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                                min_m[j][g] = mn;
                                max_m[j][g] = mx;
                                let var: f64 = vals.iter().map(|v| (v - mean_m[j][g]).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
                                sd_m[j][g] = var.sqrt();
                            }
                        }
                    }
                    stats.clear();
                    if transpose {
                        let mut cols = vec!["N".to_string()];
                        for st in [("Mean", want_mean), ("Min", want_min), ("Max", want_max), ("Std. dev.", want_sd)] {
                            if st.1 { cols.push(st.0.to_string()); }
                        }
                        print!("{:>16}", "");
                        for j in 0..p { for c in &cols { print!("  {:>12}", format!("{}_{}", fit.names[j], c)); } }
                        println!();
                        for g in 0..=k {
                            let rn = if g < k { fit.group_names[g].clone() } else { "Total".into() };
                            print!("{:>16}", rn);
                            for j in 0..p {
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
                            for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                            println!("  {:>12}", "Total");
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
            }
            Ok(())
        }
        s if s.starts_with("grmean") => {
            let all = opt_low.contains("all");
            let raw = all || (!opt_low.contains("totalstd") && !opt_low.contains("withinstd") && !opt_low.contains("canonical"));
            if !quiet {
                if raw {
                    println!("Group means");
                    print!("{:>16}", "");
                    for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                    println!();
                    for j in 0..p {
                        print!("{:>16}", fit.names[j]);
                        for g in 0..k { print!("  {:>12}", fmt_stat_val(fit.means[g][j])); }
                        println!();
                    }
                }
                let gm: Vec<f64> = { let m = means_of(&[] , p); let _ = m; (0..p).map(|j| fit.means.iter().map(|mg| mg[j]).zip(fit.counts.iter()).map(|(v, &c)| v * c as f64).sum::<f64>() / fit.n as f64).collect() };
                if all || opt_low.contains("totalstd") {
                    println!("Total-sample standardized group means");
                    print!("{:>16}", "");
                    for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                    println!();
                    let mut tot_cov = zeros(p, p);
                    if let Some(ds) = &dsopt {
                        let mut allrows = Vec::new();
                        for &r in &fit.obs_indices {
                            let mut x = Vec::new();
                            for j in 0..p {
                                if let Ok(c) = ds.column_index(&fit.names[j]) {
                                    x.push(ds.rows[r][c].as_number().unwrap_or(f64::NAN));
                                } else { x.push(f64::NAN); }
                            }
                            allrows.push(x);
                        }
                        tot_cov = fit_covariance(&allrows, &gm);
                    }
                    for j in 0..p {
                        let sd = tot_cov[j][j].sqrt();
                        print!("{:>16}", fit.names[j]);
                        for g in 0..k {
                            print!("  {:>12}", fmt_stat_val(if sd > 0.0 { (fit.means[g][j] - gm[j]) / sd } else { 0.0 }));
                        }
                        println!();
                    }
                }
                if all || opt_low.contains("withinstd") {
                    println!("Pooled within-group standardized group means");
                    print!("{:>16}", "");
                    for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                    println!();
                    for j in 0..p {
                        let sd = fit.pooled_cov[j][j].sqrt();
                        print!("{:>16}", fit.names[j]);
                        for g in 0..k {
                            print!("  {:>12}", fmt_stat_val(if sd > 0.0 { (fit.means[g][j] - gm[j]) / sd } else { 0.0 }));
                        }
                        println!();
                    }
                }
                if all || opt_low.contains("canonical") {
                    println!("Group means on canonical variables");
                    print!("{:>16}", "");
                    for j in 0..fit.canon_corr.len() { print!("  {:>12}", format!("function{}", j + 1)); }
                    println!();
                    for g in 0..k {
                        print!("{:>16}", fit.group_names[g]);
                        for j in 0..fit.canon_means[g].len() { print!("  {:>12}", fmt_stat_val(fit.canon_means[g][j])); }
                        println!();
                    }
                }
            }
            Ok(())
        }
        s if s.starts_with("grdistance") => {
            let inv = inverse(&fit.pooled_cov).unwrap_or_else(|_| eye(p));
            let mut dist = zeros(k, k);
            for i in 0..k {
                for j in 0..k {
                    let d: Vec<f64> = (0..p).map(|t| fit.means[i][t] - fit.means[j][t]).collect();
                    let mut q = 0.0;
                    for a in 0..p { for b in 0..p { q += d[a] * inv[a][b] * d[b]; } }
                    dist[i][j] = q;
                }
            }
            let generalized = opt_low.contains("generalized");
            if generalized {
                let (priors, _) = if opt_low.contains("priors(") {
                    let spec = opt_low.split("priors(").nth(1).unwrap_or("").split(')').next().unwrap_or("");
                    parse_priors(spec, &fit.counts, fit.n)?
                } else { (fit.priors.clone(), fit.prior_equal) };
                for i in 0..k {
                    for j in 0..k {
                        if i != j && priors[j] > 0.0 && priors[i] > 0.0 {
                            dist[i][j] += -2.0 * (priors[j] / priors[i]).ln();
                        }
                    }
                }
            }
            if !quiet {
                println!("{}Mahalanobis squared distances between groups", if generalized { "Generalized " } else { "" });
                print!("{:>16}", fit.group_var);
                for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                println!();
                for i in 0..k {
                    print!("{:>16}", fit.group_names[i]);
                    for j in 0..k { print!("  {:>12}", fmt_stat_val(dist[i][j])); }
                    println!();
                }
            }
            interp.e_matrices.insert("D".into(), to_stata_matrix(k, k, &dist));
            Ok(())
        }
        s if s.starts_with("covariance") || s.starts_with("correlations") || s.starts_with("corr") => {
            let is_corr = s.starts_with("corr");
            let within = opt_low.contains("within") || (!opt_low.contains("total") && !opt_low.contains("between") && !opt_low.contains("groups"));
            let total = opt_low.contains("total");
            let between = opt_low.contains("between");
            let groups = opt_low.contains("groups");
            if !quiet {
                if within {
                    let mut m = fit.pooled_cov.clone();
                    if is_corr { m = cov_to_corr(&m); }
                    print_matrix_named(if is_corr { "Pooled within-group correlations" } else { "Pooled within-group covariance matrix" }, &fit.names, &fit.names, &m, 6);
                }
                if total {
                    if let Some(ds) = &dsopt {
                        let gm: Vec<f64> = (0..p).map(|j| fit.means.iter().map(|mg| mg[j]).zip(fit.counts.iter()).map(|(v, &c)| v * c as f64).sum::<f64>() / fit.n as f64).collect();
                        let mut rows = Vec::new();
                        for (ii, &r) in fit.obs_indices.iter().enumerate() {
                            let _ = ii;
                            let mut x = Vec::new();
                            for j in 0..p {
                                if let Ok(c) = ds.column_index(&fit.names[j]) { x.push(ds.rows[r][c].as_number().unwrap_or(f64::NAN)); } else { x.push(f64::NAN); }
                            }
                            rows.push(x);
                        }
                        let mut m = fit_covariance(&rows, &gm);
                        if is_corr { m = cov_to_corr(&m); }
                        print_matrix_named(if is_corr { "Total-sample correlations" } else { "Total-sample covariance matrix" }, &fit.names, &fit.names, &m, 6);
                    }
                }
                if between {
                    let gm: Vec<f64> = (0..p).map(|j| fit.means.iter().map(|mg| mg[j]).zip(fit.counts.iter()).map(|(v, &c)| v * c as f64).sum::<f64>() / fit.n as f64).collect();
                    let mut rows = Vec::new();
                    for g in 0..k {
                        for _ in 0..fit.counts[g] { rows.push(fit.means[g].clone()); }
                    }
                    let mut m = fit_covariance(&rows, &gm);
                    let _ = &gm;
                    if is_corr { m = cov_to_corr(&m); }
                    print_matrix_named(if is_corr { "Between-groups correlations" } else { "Between-groups covariance matrix" }, &fit.names, &fit.names, &m, 6);
                }
                if groups {
                    for g in 0..k {
                        let mut m = fit.group_cov[g].clone();
                        if is_corr { m = cov_to_corr(&m); }
                        print_matrix_named(&format!("{} {} {}", fit.group_names[g], if is_corr { "correlations" } else { "covariance" }, ""), &fit.names, &fit.names, &m, 6);
                    }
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
                    let mut v = 0.0;
                    for j in 0..p { v += fit.means[g][j] * inv[j][i]; }
                    m[i][g] = v;
                }
                let mut mu_inv_mu = 0.0;
                for i in 0..p {
                    for j in 0..p { mu_inv_mu += fit.means[g][i] * inv[i][j] * fit.means[g][j]; }
                }
                let mut c = -0.5 * mu_inv_mu;
                if unequal || adjustequal { c += fit.priors[g].max(1e-300).ln(); }
                m[p][g] = c;
            }
            let mut rnames: Vec<String> = fit.names.clone();
            rnames.push("_cons".into());
            if !quiet {
                print_matrix_named("Classification functions", &rnames, &fit.group_names, &m, 6);
                if !opt_low.contains("nopriors") {
                    print!("{:>16}", "priors");
                    for g in 0..k { print!("  {:>12}", fmt_stat_val(fit.priors[g])); }
                    println!();
                }
            }
            interp.e_matrices.insert("classfunctions".into(), to_stata_matrix(p + 1, k, &m));
            Ok(())
        }
        s if s.starts_with("manova") => {
            // MANOVA table from canonical eigenvalues: Wilks lambda = prod 1/(1+lambda)
            if !quiet {
                let df1 = p * (k - 1);
                let df2 = (fit.n as f64 - k as f64) - (p as f64 + k as f64) / 2.0 + 1.0;
                let mut wilks = 1.0;
                let mut pillai = 0.0;
                let mut hotelling = 0.0;
                for &l in &fit.canon_eig { wilks *= 1.0 / (1.0 + l); pillai += l / (1.0 + l); hotelling += l; }
                println!("Multivariate analysis of variance");
                println!("  Number of obs = {}", fit.n);
                println!("  Wilks' lambda = {:.7}", wilks);
                println!("  Pillai's trace = {:.7}", pillai);
                println!("  Lawley-Hotelling trace = {:.7}", hotelling);
                let _ = (df1, df2);
            }
            Ok(())
        }
        s if s.starts_with("anova") => {
            if !quiet {
                println!("Univariate ANOVA");
                println!("{:>16} {:>12} {:>12} {:>12}", "Variable", "F", "df1", "df2");
                let df1 = k - 1;
                let df2 = fit.n - k;
                for j in 0..p {
                    let total_ss: f64 = fit.pooled_cov[j][j] * (fit.n - k) as f64;
                    let gm: f64 = fit.means.iter().map(|m| m[j]).zip(fit.counts.iter()).map(|(v, &c)| v * c as f64).sum::<f64>() / fit.n as f64;
                    let between_ss: f64 = (0..k).map(|g| fit.counts[g] as f64 * (fit.means[g][j] - gm).powi(2)).sum();
                    let within_ss = (total_ss - between_ss).max(1e-12);
                    let f = (between_ss / df1 as f64) / (within_ss / df2 as f64);
                    println!("{:>16} {:>12.4} {:>12} {:>12}", fit.names[j], f, df1, df2);
                }
            }
            Ok(())
        }
        s if s.starts_with("canontest") => {
            if !quiet {
                println!("Canonical discriminant analysis tests");
                println!("  Eigenvalue   Canon. corr.   Wilks' lambda   chi2   df   Prob>chi2");
                let r = fit.canon_eig.len();
                for (j, &l) in fit.canon_eig.iter().enumerate() {
                    let mut lambda = 1.0;
                    for m in j..r { lambda *= 1.0 / (1.0 + fit.canon_eig[m]); }
                    let df = (p - j) * (k - 1 - j);
                    let chi2 = -(fit.n as f64 - 1.0 - (p as f64 + k as f64) / 2.0) * lambda.ln();
                    let pv = chi2_sf(chi2.max(0.0), df as f64);
                    println!("  {:>10.6} {:>12.6} {:>14.6} {:>10.4} {:>4} {:>10.4}", l, fit.canon_corr[j], lambda, chi2, df, pv);
                }
            }
            Ok(())
        }
        s if s.starts_with("error") || s.starts_with("err") => {
            let which = if opt_low.contains("loo") { "loo" } else { "resub" };
            let tbl = classification_counts(&fit, which);
            if !quiet {
                println!("Error rate estimated by {}", if which == "loo" { "leave-one-out error count" } else { "error count" });
                print!("  {:>16}", fit.group_var);
                for g in 0..k { print!("  {:>12}", fit.group_names[g]); }
                println!("  {:>12}", "Total");
                let mut tot_err = 0usize;
                let mut rates = Vec::new();
                print!("  {}", "Error rate");
                for g in 0..k {
                    let tot: usize = tbl[g].iter().sum();
                    let err = tot - tbl[g][g];
                    tot_err += err;
                    let rate = if tot > 0 { err as f64 / tot as f64 } else { 0.0 };
                    rates.push(rate);
                    print!("  {:>12.4}", rate);
                }
                let rate_all = if fit.n > 0 { tot_err as f64 / fit.n as f64 } else { 0.0 };
                println!("  {:>12.4}", rate_all);
                let _ = rates;
            }
            Ok(())
        }
        s if s.starts_with("class") => {
            let which = if opt_low.contains("loo") { "loo" } else { "resub" };
            let tbl = classification_counts(&fit, which);
            if !quiet {
                if let Some(ds) = &dsopt {
                    print_classification_table(ds, &fit, &tbl, if which == "loo" { "Leave-one-out classification table" } else { "Classification table" });
                }
            }
            let mut mat = zeros(k, k);
            for i in 0..k { for j in 0..k { mat[i][j] = tbl[i][j] as f64; } }
            interp.e_matrices.insert("table".into(), to_stata_matrix(k, k, &mat));
            Ok(())
        }
        s if s.starts_with("list") => {
            if !quiet {
                println!("       Obs      True    Class.");
                for i in 0..fit.n {
                    let obs = fit.obs_indices.get(i).copied().unwrap_or(i) + 1;
                    let trueg = fit.group_assign[i];
                    let cl = fit.class_resub.get(i).and_then(|x| *x).map(|g| fit.group_names[g].clone()).unwrap_or_else(|| ".".into());
                    let loo = fit.class_loo.get(i).and_then(|x| *x).map(|g| fit.group_names[g].clone()).unwrap_or_else(|| ".".into());
                    let shown = if opt_low.contains("loo") { &loo } else { &cl };
                    let mis = fit.class_resub.get(i).and_then(|x| *x).map(|g| g != trueg).unwrap_or(true);
                    if opt_low.contains("misclass") && !mis { continue; }
                    print!("  {:>6}  {:>9}  {:>9}", obs, fit.group_names[trueg], shown);
                    if let Some(pr) = fit.prob_resub.get(i) {
                        for pv in pr.iter().take(2) { print!("  {:>9.4}", pv); }
                    }
                    println!();
                }
            }
            Ok(())
        }
        s if s.starts_with("load") => {
            let standardized = opt_low.contains("stand") || (!opt_low.contains("unstand") && !opt_low.contains("totalstand"));
            let totalstandardized = opt_low.contains("totalstand");
            let all = opt_low.contains("all");
            let show_std = all || standardized && !opt_low.contains("unstand");
            let show_un = all || opt_low.contains("unstand");
            if !quiet {
                if show_std {
                    println!("Standardized canonical discriminant function coefficients");
                    print!("  {:>16}", "");
                    for j in 0..fit.canon_corr.len() { print!("  {:>12}", format!("function{}", j + 1)); }
                    println!();
                    for i in 0..p {
                        print!("  {:>16}", fit.names[i]);
                        for j in 0..fit.canon_corr.len() { print!("  {:>12}", fmt_stat_val(fit.loadings_std.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0))); }
                        println!();
                    }
                }
                if totalstandardized {
                    let _ = p;
                    println!("Total-sample standardized canonical discriminant function coefficients");
                }
                if show_un {
                    println!("Canonical discriminant function coefficients");
                    print!("  {:>16}", "");
                    for j in 0..fit.canon_corr.len() { print!("  {:>12}", format!("function{}", j + 1)); }
                    println!();
                    for i in 0..p {
                        print!("  {:>16}", fit.names[i]);
                        for j in 0..fit.canon_corr.len() { print!("  {:>12}", fmt_stat_val(fit.loadings_unstd.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0))); }
                        println!();
                    }
                    print!("  {:>16}", "_cons");
                    for j in 0..fit.canon_corr.len() { print!("  {:>12}", fmt_stat_val(fit.canon_const.get(j).copied().unwrap_or(0.0))); }
                    println!();
                }
            }
            let r = fit.canon_corr.len();
            if show_std { interp.e_matrices.insert("L_std".into(), to_stata_matrix(p, r, &fit.loadings_std)); }
            if show_un { interp.e_matrices.insert("L_unstd".into(), to_stata_matrix(p, r, &fit.loadings_unstd)); }
            Ok(())
        }
        s if s.starts_with("struct") => {
            if !quiet {
                println!("Canonical structure");
                print!("  {:>16}", "");
                for j in 0..fit.canon_corr.len() { print!("  {:>12}", format!("function{}", j + 1)); }
                println!();
                for i in 0..p {
                    print!("  {:>16}", fit.names[i]);
                    for j in 0..fit.canon_corr.len() { print!("  {:>12}", fmt_stat_val(fit.canon_struct.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0))); }
                    println!();
                }
            }
            Ok(())
        }
        s if s.starts_with("table") || s.starts_with("summar") => {
            if !quiet {
                println!("Summary of discriminant analysis");
            }
            Ok(())
        }
        _ => Err(format!("estat {main} is not valid after discrim")),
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
