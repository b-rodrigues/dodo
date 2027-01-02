#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]
//! Cluster analysis commands from the Stata [MV] manual: cluster linkage
//! methods, kmeans/kmedians, dendrogram utilities, stopping rules, and clustermat.
//!
//! Reference:
//! - <https://www.stata.com/manuals/mvclusterlinkage.pdf>
//! - <https://www.stata.com/manuals/mvclusterkmeansandkmedians.pdf>
//! - <https://www.stata.com/manuals/mvclustermat.pdf>
//! - <https://www.stata.com/manuals/mvclusterstop.pdf>
//! - <https://www.stata.com/manuals/mvclustergenerate.pdf>
//! - <https://www.stata.com/manuals/mvclusterutility.pdf>
//! - <https://www.stata.com/manuals/mvclusternotes.pdf>
//! - <https://www.stata.com/manuals/mvclusterprogrammingutilities.pdf>

use super::*;
use super::mv_cmds::parse_matrix_arg;
use crate::mv::*;
use crate::output::{print, println};
use std::collections::BTreeMap;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct ClusterAnalysis {
    pub name: String,
    pub method: String,
    pub measure: String,
    pub similarity: bool,
    pub n: usize,
    pub obs_indices: Vec<usize>,
    pub assign: Vec<usize>,
    pub k: usize,
    pub merges: Vec<(usize, usize, f64, usize)>, // (cluster_id_a, cluster_id_b, height, size)
    pub tree_height: Vec<f64>,
    pub varlist: Vec<String>,
    pub data_rows: Vec<Vec<f64>>,
    pub dist: Mat,
    pub labelvar: Option<String>,
    pub notes: Vec<String>,
    pub sse: f64,
    #[serde(default)]
    pub custom_type: Option<String>,
    #[serde(default)]
    pub tags: BTreeMap<String, String>,
    #[serde(default)]
    pub gen_vars: Vec<String>,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub(super) struct ClusterStore {
    pub analyses: BTreeMap<String, ClusterAnalysis>,
    pub last: Option<String>,
    pub order: Vec<String>,
}

fn normalize_measure(m: &str) -> String {
    let l = m.trim().to_ascii_lowercase();
    if l.is_empty() || l == "l2" || l == "euclidean" || l == "euclid" || l == "euc" || l == "e" {
        "L2".into()
    } else if l == "l2squared" || l == "l2sq" || l == "euclidean2" {
        "L2squared".into()
    } else if l == "l1" || l == "abs" || l == "absolute" || l == "manhattan" {
        "L1".into()
    } else if l == "linf" || l == "linfinity" || l == "max" || l == "chebyshev" {
        "Linf".into()
    } else if let Some(inner) = l.strip_prefix("l(").and_then(|s| s.strip_suffix(')')) {
        if let Ok(p) = inner.trim().parse::<f64>() {
            if p > 0.0 && p.is_finite() {
                return format!("L({p})");
            }
        }
        m.trim().to_string()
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
    } else if l.starts_with("gower") {
        "Gower".into()
    } else {
        m.trim().to_string()
    }
}

fn is_similarity_measure(measure: &str) -> bool {
    matches!(measure, "correlation" | "cosine" | "matching" | "Jaccard" | "Dice")
}

fn is_binary_measure(measure: &str) -> bool {
    matches!(measure, "matching" | "Jaccard" | "Dice" | "Russel" | "Rogers" | "Sneath" | "Kulczynski" | "Ochiai" | "Yule" | "Anderberg" | "Hamann" | "Pearson" | "Gower2")
}

fn try_parse_bare_measure(opt: &str) -> Option<String> {
    let t = opt.trim();
    let l = t.to_ascii_lowercase();
    if l.starts_with("l(") && l.ends_with(')') {
        let inner = &l[2..l.len() - 1];
        if inner.trim().parse::<f64>().is_ok() {
            return Some(normalize_measure(t));
        }
    }
    if l.starts_with("lpower(") && l.ends_with(')') {
        let inner = &l[7..l.len() - 1];
        if inner.trim().parse::<f64>().is_ok() {
            return Some(format!("L({})", inner.trim()));
        }
    }
    match l.as_str() {
        "l1" | "abs" | "absolute" | "manhattan"
        | "l2" | "euclidean" | "euclid" | "euc"
        | "l2squared" | "l2sq" | "euclidean2"
        | "linf" | "linfinity" | "max" | "maximum" | "chebyshev"
        | "canberra" | "gower" | "gower2"
        | "correlation" | "corr" | "angular" | "cosine" | "cos"
        | "jaccard" | "jacc" | "dice" | "matching" | "match"
        | "russel" | "rogers" | "sneath" | "kulczynski" | "ochiai"
        | "yule" | "anderberg" | "hamann" | "pearson" => Some(normalize_measure(t)),
        _ => None,
    }
}

fn cluster_glob_match(pat: &str, name: &str) -> bool {
    let p: Vec<char> = pat.chars().collect();
    let s: Vec<char> = name.chars().collect();
    let (mut pi, mut si) = (0usize, 0usize);
    let (mut star_p, mut star_s) = (None, 0usize);
    while si < s.len() {
        if pi < p.len() && (p[pi] == '?' || p[pi].eq_ignore_ascii_case(&s[si])) {
            pi += 1; si += 1;
        } else if pi < p.len() && p[pi] == '*' {
            star_p = Some(pi); pi += 1; star_s = si;
        } else if let Some(sp) = star_p {
            pi = sp + 1; star_s += 1; si = star_s;
        } else {
            return false;
        }
    }
    while pi < p.len() && p[pi] == '*' { pi += 1; }
    pi == p.len()
}

fn parse_minkowski_p(measure: &str) -> Option<f64> {
    let inner = measure.strip_prefix("L(")?.strip_suffix(')')?;
    let p = inner.trim().parse::<f64>().ok()?;
    if p > 0.0 && p.is_finite() { Some(p) } else { None }
}

fn compute_ranges(rows: &[Vec<f64>]) -> Vec<f64> {
    let p = rows.first().map_or(0, Vec::len);
    (0..p)
        .map(|j| {
            let mut mn = f64::INFINITY;
            let mut mx = f64::NEG_INFINITY;
            for r in rows {
                if r[j].is_finite() {
                    if r[j] < mn { mn = r[j]; }
                    if r[j] > mx { mx = r[j]; }
                }
            }
            if mx > mn { mx - mn } else { 0.0 }
        })
        .collect()
}

fn pair_dist(a: &[f64], b: &[f64], measure: &str, ranges: &[f64]) -> f64 {
    let p = a.len();
    if let Some(mp) = parse_minkowski_p(measure) {
        let s: f64 = a.iter().zip(b).map(|(x, y)| (x - y).abs().powf(mp)).sum();
        return s.powf(1.0 / mp);
    }
    match measure {
        "L2squared" => a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum(),
        "L1" => a.iter().zip(b).map(|(x, y)| (x - y).abs()).sum(),
        "Linf" => a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max),
        "Gower" => {
            let mut num = 0.0;
            let mut den = 0.0;
            for i in 0..p {
                let rng = ranges.get(i).copied().unwrap_or(0.0);
                if rng > 0.0 && a[i].is_finite() && b[i].is_finite() {
                    num += (a[i] - b[i]).abs() / rng;
                    den += 1.0;
                }
            }
            if den > 0.0 { num / den } else { 0.0 }
        }
        "correlation" => {
            let ma = a.iter().sum::<f64>() / p.max(1) as f64;
            let mb = b.iter().sum::<f64>() / p.max(1) as f64;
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
            let r = if sxx > 0.0 && syy > 0.0 { sxy / (sxx * syy).sqrt() } else { 0.0 };
            1.0 - r
        }
        "cosine" => {
            let dot: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
            let na: f64 = a.iter().map(|x| x * x).sum::<f64>().sqrt();
            let nb: f64 = b.iter().map(|x| x * x).sum::<f64>().sqrt();
            if na > 0.0 && nb > 0.0 { 1.0 - dot / (na * nb) } else { 1.0 }
        }
        "matching" | "Jaccard" | "Dice" => {
            // Continuous contingency counts for proportions in [0, 1] (reduces identically
            // to binary counts on {0, 1} inputs; avoids binarizing kmeans centroids or propcompare).
            let mut aa = 0.0;
            let mut bc = 0.0;
            for i in 0..p {
                let px = if a[i] == 0.0 {
                    0.0
                } else if (0.0..=1.0).contains(&a[i]) {
                    a[i]
                } else {
                    1.0
                };
                let py = if b[i] == 0.0 {
                    0.0
                } else if (0.0..=1.0).contains(&b[i]) {
                    b[i]
                } else {
                    1.0
                };
                aa += px * py;
                bc += px * (1.0 - py) + (1.0 - px) * py;
            }
            if measure == "Jaccard" {
                if aa + bc > 0.0 { 1.0 - aa / (aa + bc) } else { 0.0 }
            } else if measure == "Dice" {
                if 2.0 * aa + bc > 0.0 { 1.0 - 2.0 * aa / (2.0 * aa + bc) } else { 0.0 }
            } else if p > 0 {
                bc / p as f64
            } else {
                0.0
            }
        }
        "canberra" => a
            .iter()
            .zip(b)
            .map(|(x, y)| {
                let den = x.abs() + y.abs();
                if den > 0.0 { (x - y).abs() / den } else { 0.0 }
            })
            .sum(),
        _ => a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt(),
    }
}

fn extract_rows(
    interp: &Interpreter,
    var_part: &str,
    qualifiers: &Qualifiers,
) -> Result<(Vec<String>, Vec<usize>, Vec<Vec<f64>>), String> {
    let ds = interp
        .dataset
        .as_ref()
        .ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let cols = expand_varlist_columns(ds, var_part.trim())?;
    if cols.is_empty() {
        return Err(rc_err(100, "varlist required"));
    }
    let mask = interp.selected_mask(ds, qualifiers)?;
    let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let mut obs = Vec::new();
    let mut rows = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut v = Vec::with_capacity(cols.len());
        let mut ok = true;
        for &c in &cols {
            if let Some(x) = ds.rows[r][c].as_number() {
                v.push(x);
            } else {
                ok = false;
                break;
            }
        }
        if ok {
            obs.push(r);
            rows.push(v);
        }
    }
    if rows.is_empty() {
        return Err(rc_err(2000, "no observations"));
    }
    Ok((names, obs, rows))
}

fn normalize_linkage_method(method: &str) -> String {
    let m = method.trim().to_ascii_lowercase();
    // Check "ward" BEFORE "wa" so "ward"/"wardslinkage" is never misrouted to "waverage"!
    if m.starts_with("ward") || m == "w" {
        "ward".to_string()
    } else if m.starts_with("wa") {
        "waverage".to_string()
    } else if m.starts_with("s") {
        "single".to_string()
    } else if m.starts_with("cent") {
        "centroid".to_string()
    } else if m.starts_with("med") || m == "m" {
        "median".to_string()
    } else if m.starts_with("comp") || m == "c" || m == "clink" {
        "complete".to_string()
    } else {
        "average".to_string()
    }
}

/// Unified Lance-Williams agglomerative clustering on a dissimilarity matrix `dist`.
///
/// For `ward`, `centroid`, and `median`, the Lance-Williams recurrence operates
/// on **squared** dissimilarities internally; when `already_squared` is false,
/// distances are squared on entry and merge heights are square-rooted on output.
fn linkage_from_dist(dist: &Mat, method: &str, already_squared: bool) -> Vec<(usize, usize, f64, usize)> {
    let n = dist.len();
    if n <= 1 {
        return Vec::new();
    }
    let use_sq = matches!(method, "ward" | "centroid" | "median");
    let need_sq = use_sq && !already_squared;
    let mut cd = zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            let v = dist[i][j];
            cd[i][j] = if need_sq { v * v } else { v };
        }
    }
    let mut sizes: Vec<usize> = vec![1; n];
    let mut ids: Vec<usize> = (0..n).collect();
    let mut merges = Vec::with_capacity(n - 1);
    let mut next_id = n;

    while ids.len() > 1 {
        let m = ids.len();
        let mut best = (0usize, 1usize, f64::INFINITY);
        for i in 0..m {
            for j in (i + 1)..m {
                let d = cd[i][j];
                if d < best.2 {
                    best = (i, j, d);
                }
            }
        }
        let (i, j, h_raw) = best;
        let height = if need_sq { h_raw.max(0.0).sqrt() } else { h_raw };
        let ni = sizes[i] as f64;
        let nj = sizes[j] as f64;
        let new_size = sizes[i] + sizes[j];
        merges.push((ids[i], ids[j], height, new_size));

        let mut new_dist = vec![0.0; m];
        let dij = cd[i][j];
        for k in 0..m {
            if k == i || k == j {
                continue;
            }
            let dik = cd[i][k];
            let djk = cd[j][k];
            let nk = sizes[k] as f64;
            let d = match method {
                "single" => dik.min(djk),
                "complete" => dik.max(djk),
                "ward" => (((ni + nk) * dik + (nj + nk) * djk - nk * dij) / (ni + nj + nk)).max(0.0),
                "centroid" => {
                    let tot = ni + nj;
                    ((ni * dik + nj * djk) / tot - (ni * nj / (tot * tot)) * dij).max(0.0)
                }
                "median" => (0.5 * dik + 0.5 * djk - 0.25 * dij).max(0.0),
                // WPGMA (weighted average): equal weights 0.5, 0.5 regardless of cluster size.
                "waverage" => 0.5 * dik + 0.5 * djk,
                // UPGMA (average): weighted by cluster sizes.
                _ => (ni * dik + nj * djk) / (ni + nj),
            };
            new_dist[k] = d;
        }

        let mut old_idx = Vec::with_capacity(m - 2);
        let mut new_sizes = Vec::with_capacity(m - 1);
        let mut new_ids = Vec::with_capacity(m - 1);
        for k in 0..m {
            if k == i || k == j {
                continue;
            }
            old_idx.push(k);
            new_sizes.push(sizes[k]);
            new_ids.push(ids[k]);
        }
        let nm = m - 1;
        let mut ncd = zeros(nm, nm);
        for (a, &oa) in old_idx.iter().enumerate() {
            for (b, &ob) in old_idx.iter().enumerate() {
                ncd[a][b] = cd[oa][ob];
            }
            ncd[a][nm - 1] = new_dist[oa];
            ncd[nm - 1][a] = new_dist[oa];
        }
        new_sizes.push(new_size);
        new_ids.push(next_id);
        next_id += 1;
        sizes = new_sizes;
        ids = new_ids;
        cd = ncd;
    }
    merges
}

/// Compute cluster assignments for `k` groups tracking merged cluster IDs `>= n`.
fn assignments_at_k(n: usize, merges: &[(usize, usize, f64, usize)], k: usize) -> Vec<usize> {
    let target = k.max(1).min(n.max(1));
    let mut active: BTreeMap<usize, Vec<usize>> = (0..n).map(|i| (i, vec![i])).collect();
    for (next_id, &(a, b, _h, _sz)) in (n..).zip(merges.iter()) {
        if active.len() <= target {
            break;
        }
        if let (Some(mut ma), Some(mb)) = (active.remove(&a), active.remove(&b)) {
            ma.extend(mb);
            active.insert(next_id, ma);
        }
    }
    let mut assign = vec![0usize; n];
    for (idx, members) in active.values().enumerate() {
        for &o in members {
            if o < n {
                assign[o] = idx + 1;
            }
        }
    }
    assign
}

fn parse_name_opt(options: &str) -> (Option<String>, Option<String>, Option<String>, Vec<String>, bool, bool) {
    let mut name = None;
    let mut gen = None;
    let mut labelvar = None;
    let mut stop_after = Vec::new();
    let mut add = false;
    let mut clear = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["name"]) {
            name = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
            gen = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["labelvar", "labelvariable", "label"]) {
            labelvar = Some(inner.trim().to_string());
        } else if low == "add" {
            add = true;
        } else if low == "clear" {
            clear = true;
        } else {
            stop_after.push(opt);
        }
    }
    (name, gen, labelvar, stop_after, add, clear)
}

fn store_analysis(interp: &mut Interpreter, ana: ClusterAnalysis) {
    let name = ana.name.clone();
    let st = &mut interp.mv_state.cluster;
    if !st.analyses.contains_key(&name) {
        st.order.push(name.clone());
    }
    st.analyses.insert(name.clone(), ana);
    st.last = Some(name);
}

fn exec_linkage(interp: &mut Interpreter, method: &str, after: &str, _quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(after.trim());
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let (names, obs, rows) = extract_rows(interp, &var_part, &qualifiers)?;
    let (name, gen, labelvar, rest_opts, _add, _clear) = parse_name_opt(options);
    let mut measure = "L2".to_string();
    let mut similarity = false;
    let mut name_opt = name;
    let mut gen_opt = gen;
    for opt in rest_opts {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["measure", "meas", "m"]) {
            measure = normalize_measure(&inner);
            similarity = is_similarity_measure(&measure);
        } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
            name_opt = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
            gen_opt = Some(inner.trim().to_string());
        } else if low == "similarity" || low == "sim" {
            similarity = true;
        } else if low == "dissimilarity" || low == "dissim" {
            similarity = false;
        } else if let Some(bm) = try_parse_bare_measure(&opt) {
            measure = bm;
            similarity = is_similarity_measure(&measure);
        }
    }
    let lname = normalize_linkage_method(method);
    let ranges = compute_ranges(&rows);
    let n = rows.len();
    let mut dist = zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            let d = pair_dist(&rows[i], &rows[j], &measure, &ranges);
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }
    let already_sq = measure == "L2squared";
    let merges = linkage_from_dist(&dist, &lname, already_sq);
    let assign = assignments_at_k(n, &merges, 2);
    let sse = sse_for(&rows, &assign);
    let stored_name = name_opt
        .clone()
        .unwrap_or_else(|| format!("_clus_{}", interp.mv_state.cluster.analyses.len() + 1));
    let ana = ClusterAnalysis {
        name: stored_name.clone(),
        method: lname,
        measure,
        similarity,
        n,
        obs_indices: obs,
        assign,
        k: 2,
        merges: merges.clone(),
        tree_height: merges.iter().map(|m| m.2).collect(),
        varlist: names,
        data_rows: rows,
        dist,
        labelvar,
        notes: Vec::new(),
        sse,
        custom_type: None,
        tags: BTreeMap::new(),
        gen_vars: Vec::new(),
    };
    store_analysis(interp, ana);
    if let Some(gv) = gen_opt {
        let a = interp.mv_state.cluster.analyses.get(&stored_name).cloned().unwrap();
        write_assign_var(interp, &gv, &a)?;
        if let Some(ana_mut) = interp.mv_state.cluster.analyses.get_mut(&stored_name) {
            if !ana_mut.gen_vars.contains(&gv) {
                ana_mut.gen_vars.push(gv);
            }
        }
    }
    Ok(())
}

fn sse_subset(rows: &[Vec<f64>], idxs: &[usize]) -> f64 {
    if idxs.len() <= 1 || rows.is_empty() {
        return 0.0;
    }
    let p = rows[0].len();
    let nf = idxs.len() as f64;
    let mut mean = vec![0.0; p];
    for &i in idxs {
        for j in 0..p {
            mean[j] += rows[i][j];
        }
    }
    for v in &mut mean {
        *v /= nf;
    }
    let mut s = 0.0;
    for &i in idxs {
        for j in 0..p {
            let d = rows[i][j] - mean[j];
            s += d * d;
        }
    }
    s
}

fn sse_for(rows: &[Vec<f64>], assign: &[usize]) -> f64 {
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, &g) in assign.iter().enumerate() {
        groups.entry(g).or_default().push(i);
    }
    groups.values().map(|idxs| sse_subset(rows, idxs)).sum()
}

fn calinski_harabasz(rows: &[Vec<f64>], assign: &[usize], g: usize) -> f64 {
    let n = rows.len();
    if g <= 1 || g >= n || n == 0 {
        return f64::NAN;
    }
    let all_idx: Vec<usize> = (0..n).collect();
    let tss = sse_subset(rows, &all_idx);
    let wss = sse_for(rows, assign);
    let bss = (tss - wss).max(0.0);
    if wss <= 1e-30 {
        return f64::NAN;
    }
    (bss / (g - 1) as f64) / (wss / (n - g) as f64)
}

/// Duda-Hart Je(2)/Je(1) and pseudo-T^2 when splitting from `g` groups into `g+1`.
fn duda_hart(rows: &[Vec<f64>], merges: &[(usize, usize, f64, usize)], n: usize, g: usize) -> (f64, f64) {
    if g == 0 || g >= n || merges.len() < g {
        return (f64::NAN, f64::NAN);
    }
    // Reconstruct active clusters down to g+1 groups (stop right before the g-to-g+1 merge)
    let target_merge_idx = merges.len() - g;
    let mut active: BTreeMap<usize, Vec<usize>> = (0..n).map(|i| (i, vec![i])).collect();
    for (next_id, (idx, &(a, b, _h, _sz))) in (n..).zip(merges.iter().enumerate()) {
        if idx == target_merge_idx {
            let ma = active.get(&a).cloned().unwrap_or_default();
            let mb = active.get(&b).cloned().unwrap_or_default();
            if ma.is_empty() || mb.is_empty() {
                return (f64::NAN, f64::NAN);
            }
            let mut merged = ma.clone();
            merged.extend(&mb);
            let je1 = sse_subset(rows, &merged);
            let je2 = sse_subset(rows, &ma) + sse_subset(rows, &mb);
            if je1 <= 1e-30 {
                return (f64::NAN, f64::NAN);
            }
            let ratio = je2 / je1;
            let n12 = (ma.len() + mb.len()) as f64;
            let t2 = if ratio > 1e-30 && n12 > 2.0 {
                (1.0 / ratio - 1.0) * (n12 - 2.0)
            } else {
                f64::NAN
            };
            return (ratio, t2);
        }
        if let (Some(mut ma), Some(mb)) = (active.remove(&a), active.remove(&b)) {
            ma.extend(mb);
            active.insert(next_id, ma);
        }
    }
    (f64::NAN, f64::NAN)
}

fn write_assign_var(interp: &mut Interpreter, varname: &str, ana: &ClusterAnalysis) -> Result<(), String> {
    let nrows = interp.dataset.as_ref().map_or(0, |d| d.row_count());
    let mut vals = vec![Cell::Missing; nrows];
    for (i, &row) in ana.obs_indices.iter().enumerate() {
        if row < nrows {
            vals[row] = Cell::Number(ana.assign[i] as f64);
        }
    }
    interp
        .dataset
        .as_mut()
        .ok_or_else(|| rc_err(2000, "no data in memory"))?
        .add_variable(varname.to_string(), VariableType::Long, vals)?;
    Ok(())
}

fn exec_kmeans(interp: &mut Interpreter, after: &str, medians: bool, _quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(after.trim());
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let (names, obs, rows) = extract_rows(interp, &var_part, &qualifiers)?;
    let n = rows.len();
    let p = rows.first().map_or(0, Vec::len);
    let (mut name_opt, mut gen_opt, labelvar, rest, _add, _clear) = parse_name_opt(options);
    let mut k: Option<usize> = None;
    let mut measure = "L2".to_string();
    let mut seed: Option<u64> = None;
    let mut start_firstk = false;
    let mut start_lastk = false;
    let mut start_random = false;
    let mut max_iter = 10_000usize;
    let mut keepcen = false;
    for opt in rest {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["k"]) {
            k = inner.trim().parse::<usize>().ok();
        } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
            name_opt = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
            gen_opt = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["measure", "meas", "m"]) {
            measure = normalize_measure(&inner);
        } else if let Some(inner) = parse_paren_option(&opt, &["start", "st"]) {
            let il = inner.trim().to_ascii_lowercase();
            if il.starts_with("firstk") {
                start_firstk = true;
            } else if il.starts_with("lastk") {
                start_lastk = true;
            } else if il.starts_with("random") || il.starts_with("krandom") || il.starts_with("kr") || il.starts_with("r") {
                start_random = true;
                if let Some(s) = il.split('(').nth(1).and_then(|x| x.split(')').next()) {
                    seed = s.trim().parse::<u64>().ok();
                }
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
            max_iter = inner.trim().parse::<usize>().unwrap_or(10_000);
        } else if low.starts_with("keepcen") {
            keepcen = true;
        } else if let Some(bm) = try_parse_bare_measure(&opt) {
            measure = bm;
        }
    }
    let k = k.ok_or_else(|| rc_err(198, "option k() required"))?;
    if n < k {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let mut centroids: Vec<Vec<f64>> = Vec::new();
    if start_lastk {
        if let Some(prev) = interp.mv_state.cluster.analyses.values().next_back() {
            if !prev.assign.is_empty() && prev.assign.iter().max().copied().unwrap_or(0) >= k {
                let mut sums = vec![vec![0.0; p]; k];
                let mut cnt = vec![0usize; k];
                for (i, &g) in prev.assign.iter().enumerate() {
                    if g >= 1 && g <= k && i < rows.len() {
                        cnt[g - 1] += 1;
                        for j in 0..p {
                            sums[g - 1][j] += rows[i][j];
                        }
                    }
                }
                for g in 0..k {
                    if cnt[g] > 0 {
                        centroids.push(sums[g].iter().map(|v| v / cnt[g] as f64).collect());
                    }
                }
            }
        }
        while centroids.len() < k {
            centroids.push(rows[centroids.len()].clone());
        }
    } else if start_firstk {
        for g in 0..k {
            centroids.push(rows[g].clone());
        }
    } else if start_random || seed.is_some() {
        if let Some(s) = seed {
            interp.rng_state.borrow_mut().reseed(s);
        }
        let mut pool: Vec<usize> = (0..n).collect();
        for c in 0..k {
            let rem = n - c;
            let pick = c + (interp.rng_state.borrow_mut().next_u64() as usize) % rem;
            pool.swap(c, pick);
            centroids.push(rows[pool[c]].clone());
        }
    } else {
        for c in 0..k {
            centroids.push(rows[c].clone());
        }
    }
    let use_l1 = medians || measure == "L1";
    let use_l2_fast = !medians && (measure == "L2" || measure == "L2squared");
    let ranges = compute_ranges(&rows);
    let mut assign = vec![0usize; n];
    let mut centers = centroids;
    for _it in 0..max_iter {
        let mut changed = false;
        for i in 0..n {
            let mut best_c = 0usize;
            let mut best_d = f64::INFINITY;
            for (c, cent) in centers.iter().enumerate() {
                let d: f64 = if use_l1 {
                    rows[i].iter().zip(cent).map(|(a, b)| (a - b).abs()).sum()
                } else if use_l2_fast {
                    rows[i].iter().zip(cent).map(|(a, b)| (a - b).powi(2)).sum()
                } else {
                    pair_dist(&rows[i], cent, &measure, &ranges)
                };
                if d < best_d {
                    best_d = d;
                    best_c = c;
                }
            }
            if assign[i] != best_c {
                assign[i] = best_c;
                changed = true;
            }
        }
        if !changed {
            break;
        }
        let mut sums = vec![vec![0.0; p]; k];
        let mut counts = vec![0usize; k];
        for i in 0..n {
            let c = assign[i];
            counts[c] += 1;
            for j in 0..p {
                sums[c][j] += rows[i][j];
            }
        }
        for c in 0..k {
            if counts[c] == 0 {
                continue;
            }
            for j in 0..p {
                if medians {
                    let mut vals: Vec<f64> = (0..n)
                        .filter(|&i| assign[i] == c)
                        .map(|i| rows[i][j])
                        .collect();
                    vals.sort_by(|a, b| a.total_cmp(b));
                    centers[c][j] = if vals.len() % 2 == 1 {
                        vals[vals.len() / 2]
                    } else {
                        (vals[vals.len() / 2 - 1] + vals[vals.len() / 2]) / 2.0
                    };
                } else {
                    centers[c][j] = sums[c][j] / counts[c] as f64;
                }
            }
        }
    }
    let assign1: Vec<usize> = assign.iter().map(|&c| c + 1).collect();
    let sse = sse_for(&rows, &assign1);
    let had_name = name_opt.is_some();
    let stored_name = name_opt.unwrap_or_else(|| format!("_clus_{}", interp.mv_state.cluster.analyses.len() + 1));
    let ana = ClusterAnalysis {
        name: stored_name.clone(),
        method: if medians { "kmedians".into() } else { "kmeans".into() },
        measure: if medians { "L1".into() } else { measure },
        similarity: false,
        n,
        obs_indices: obs,
        assign: assign1,
        k,
        merges: Vec::new(),
        tree_height: Vec::new(),
        varlist: names.clone(),
        data_rows: rows,
        dist: Vec::new(),
        labelvar,
        notes: Vec::new(),
        sse,
        custom_type: None,
        tags: BTreeMap::new(),
        gen_vars: Vec::new(),
    };
    store_analysis(interp, ana);
    let gv_final = gen_opt.or_else(|| if had_name { Some(stored_name.clone()) } else { None });
    if let Some(gv) = gv_final {
        let a = interp.mv_state.cluster.analyses.get(&stored_name).cloned().unwrap();
        write_assign_var(interp, &gv, &a)?;
        if let Some(ana_mut) = interp.mv_state.cluster.analyses.get_mut(&stored_name) {
            if !ana_mut.gen_vars.contains(&gv) {
                ana_mut.gen_vars.push(gv);
            }
        }
    }
    if keepcen {
        let col_idx: Vec<Option<usize>> = names
            .iter()
            .map(|nm| interp.dataset.as_ref().and_then(|d| d.column_index(nm).ok()))
            .collect();
        if let Some(ds) = interp.dataset.as_mut() {
            let ncols = ds.variables.len();
            for cent in &centers {
                let mut row: Vec<Cell> = vec![Cell::Missing; ncols];
                for (j, ci) in col_idx.iter().enumerate() {
                    if let Some(ci) = ci {
                        if let Some(v) = cent.get(j) {
                            row[*ci] = Cell::Number(*v);
                        }
                    }
                }
                ds.rows.push(row);
            }
        }
        interp.data_changed = true;
    }
    Ok(())
}

fn parse_groups_spec(spec: &str) -> Vec<usize> {
    let mut out = Vec::new();
    for part in spec.split_whitespace().flat_map(|s| s.split(',')) {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        if let Some((a, b)) = p.split_once('/') {
            let lo: usize = a.trim().parse().unwrap_or(1);
            let hi: usize = b.trim().parse().unwrap_or(lo);
            for k in lo..=hi {
                out.push(k);
            }
        } else if let Some((a, b)) = p.split_once('-') {
            let lo: usize = a.trim().parse().unwrap_or(1);
            let hi: usize = b.trim().parse().unwrap_or(lo);
            for k in lo..=hi {
                out.push(k);
            }
        } else if let Ok(k) = p.parse::<usize>() {
            out.push(k);
        }
    }
    out
}

fn exec_generate(interp: &mut Interpreter, after: &str, _quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(after.trim());
    let (lhs, rhs) = main
        .split_once('=')
        .ok_or_else(|| rc_err(198, "cluster generate requires newvarlist = group(#)"))?;
    let newvars = split_names(lhs.trim());
    let rhs_trim = rhs.trim();
    let (func, arg) = if let Some(rest) = rhs_trim.strip_prefix("group(") {
        ("group", rest.trim_end_matches(')').to_string())
    } else if let Some(rest) = rhs_trim.strip_prefix("gr(") {
        ("groups", rest.trim_end_matches(')').to_string())
    } else if let Some(rest) = rhs_trim.strip_prefix("groups(") {
        ("groups", rest.trim_end_matches(')').to_string())
    } else if let Some(rest) = rhs_trim.strip_prefix("cut(") {
        ("cut", rest.trim_end_matches(')').to_string())
    } else {
        return Err(rc_err(198, "cluster generate: unsupported expression"));
    };
    let mut name_opt = None;
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["name"]) {
            name_opt = Some(inner.trim().to_string());
        }
    }
    let ana_name = name_opt
        .or_else(|| interp.mv_state.cluster.last.clone())
        .ok_or_else(|| rc_err(301, "last cluster analysis not found"))?;
    let ana = interp
        .mv_state
        .cluster
        .analyses
        .get(&ana_name)
        .cloned()
        .ok_or_else(|| rc_err(301, format!("cluster analysis {ana_name} not found")))?;
    let values: Vec<(String, Vec<usize>)> = if func == "group" {
        let ks = parse_groups_spec(&arg);
        let k = ks.first().copied().unwrap_or(2);
        vec![(newvars.first().cloned().unwrap_or_else(|| "g".into()), assignments_at_k(ana.n, &ana.merges, k))]
    } else if func == "groups" {
        let ks = parse_groups_spec(&arg);
        let base = newvars.first().cloned().unwrap_or_else(|| "g".into());
        ks.into_iter()
            .map(|k| (format!("{base}{k}"), assignments_at_k(ana.n, &ana.merges, k)))
            .collect()
    } else {
        // cut(#): track merged cluster IDs >= n properly!
        let cut: f64 = arg.trim().parse().unwrap_or(0.0);
        let mut active: BTreeMap<usize, Vec<usize>> = (0..ana.n).map(|i| (i, vec![i])).collect();
        for (next_id, &(a, b, h, _)) in (ana.n..).zip(ana.merges.iter()) {
            let merge_ok = if ana.similarity { (1.0 - h) >= cut } else { h <= cut };
            if !merge_ok {
                break;
            }
            if let (Some(mut ma), Some(mb)) = (active.remove(&a), active.remove(&b)) {
                ma.extend(mb);
                active.insert(next_id, ma);
            }
        }
        let mut assign = vec![0usize; ana.n];
        for (idx, members) in active.values().enumerate() {
            for &o in members {
                if o < ana.n {
                    assign[o] = idx + 1;
                }
            }
        }
        vec![(newvars.first().cloned().unwrap_or_else(|| "g".into()), assign)]
    };
    for (vname, assign) in values {
        let nrows = interp.dataset.as_ref().map_or(0, |d| d.row_count());
        let mut vals = vec![Cell::Missing; nrows];
        for (i, &row) in ana.obs_indices.iter().enumerate() {
            if row < nrows {
                if let Some(&g) = assign.get(i) {
                    vals[row] = Cell::Number(g as f64);
                }
            }
        }
        interp
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(2000, "no data in memory"))?
            .add_variable(vname.clone(), VariableType::Long, vals)?;
        if let Some(ana_mut) = interp.mv_state.cluster.analyses.get_mut(&ana_name) {
            if !ana_mut.gen_vars.contains(&vname) {
                ana_mut.gen_vars.push(vname);
            }
        }
    }
    Ok(())
}

fn exec_stop(interp: &mut Interpreter, after: &str, quiet: bool) -> Result<(), String> {
    let (main_raw, options_comma) = split_comma(after.trim());
    let mut name_toks = Vec::new();
    let mut extra_opts = Vec::new();
    for tok in split_option_tokens(main_raw) {
        let low = tok.to_ascii_lowercase();
        if low.starts_with("variables(") || low.starts_with("vars(") || low.starts_with("var(")
            || low.starts_with("rule(") || low.starts_with("groups(") || low.starts_with("group(")
        {
            extra_opts.push(tok);
        } else {
            name_toks.push(tok);
        }
    }
    let name = name_toks.first().cloned().unwrap_or_default();
    let mut rule = "calinski".to_string();
    let mut groups_spec: Option<String> = None;
    let mut vars_opt: Option<String> = None;
    let mut all_opts = extra_opts;
    all_opts.extend(split_option_tokens(options_comma));
    for opt in all_opts {
        if let Some(inner) = parse_paren_option(&opt, &["rule"]) {
            rule = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["groups", "group"]) {
            groups_spec = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["variables", "vars", "var"]) {
            vars_opt = Some(inner.trim().to_string());
        }
    }
    let names: Vec<String> = if !name.is_empty() {
        vec![name]
    } else if rule.starts_with("dud") {
        interp
            .mv_state
            .cluster
            .last
            .clone()
            .map(|n| vec![n])
            .unwrap_or_default()
    } else {
        let mut last_opt = interp.mv_state.cluster.last.clone().map(|n| vec![n]).unwrap_or_default();
        if last_opt.is_empty() {
            last_opt = interp.mv_state.cluster.order.clone();
        }
        last_opt
    };
    if names.is_empty() {
        return Err(rc_err(301, "last cluster analysis not found"));
    }

    let mut r_map = HashMap::new();
    let is_duda = rule.starts_with("dud");

    for nm in names {
        let ana = interp
            .mv_state
            .cluster
            .analyses
            .get(&nm)
            .cloned()
            .ok_or_else(|| rc_err(301, format!("cluster analysis {nm} not found")))?;
        let data_rows = if let Some(ref vp) = vars_opt {
            let (_, _, r) = extract_rows(interp, vp, &Qualifiers::default())?;
            r
        } else {
            ana.data_rows.clone()
        };

        if is_duda {
            if ana.merges.is_empty() {
                return Err(rc_err(198, "Duda-Hart stopping rule requires hierarchical cluster analysis"));
            }
            let ks: Vec<usize> = groups_spec
                .as_deref()
                .map(parse_groups_spec)
                .unwrap_or_else(|| (1..=15.min(ana.n.saturating_sub(1))).collect());
            if !quiet {
                println!("Duda/Hart stopping rule for {nm}");
                println!("  Number of       Je(2)/Je(1)     pseudo");
                println!("  clusters        index           T-squared");
            }
            for k in ks {
                if k == 0 || k >= ana.n || data_rows.len() != ana.n {
                    continue;
                }
                let (dh, t2) = duda_hart(&data_rows, &ana.merges, ana.n, k);
                if dh.is_finite() {
                    r_map.insert(format!("duda_{k}"), Cell::Number(dh));
                }
                if t2.is_finite() {
                    r_map.insert(format!("dudat2_{k}"), Cell::Number(t2));
                }
                if !quiet {
                    let s_dh = if dh.is_finite() { format!("{dh:>10.4}") } else { format!("{:>10}", ".") };
                    let s_t2 = if t2.is_finite() { format!("{t2:>10.2}") } else { format!("{:>10}", ".") };
                    println!("  {:>8}        {}     {}", k, s_dh, s_t2);
                }
            }
            r_map.insert("rule".into(), Cell::String("duda".into()));
            r_map.insert("label".into(), Cell::String("D-H Je(2)/Je(1)".into()));
            r_map.insert("longlabel".into(), Cell::String("Duda & Hart Je(2)/Je(1)".into()));
            r_map.insert("label2".into(), Cell::String("D-H pseudo-T-squared".into()));
            r_map.insert("longlabel2".into(), Cell::String("Duda & Hart pseudo-T-squared".into()));
        } else {
            // Calinski-Harabasz pseudo-F
            let ks: Vec<usize> = groups_spec
                .as_deref()
                .map(parse_groups_spec)
                .unwrap_or_else(|| {
                    if ana.merges.is_empty() {
                        vec![ana.k]
                    } else {
                        (2..=15.min(ana.n.saturating_sub(1))).collect()
                    }
                });
            if !quiet {
                println!("Calinski-Harabasz stopping rule for {nm}");
                println!("  Number of       Calinski/");
                println!("  clusters        Harabasz pseudo-F");
            }
            for k in ks {
                if k <= 1 || k >= ana.n || data_rows.len() != ana.n {
                    continue;
                }
                let assign = if ana.merges.is_empty() {
                    ana.assign.clone()
                } else {
                    assignments_at_k(ana.n, &ana.merges, k)
                };
                let ch = calinski_harabasz(&data_rows, &assign, k);
                if ch.is_finite() {
                    r_map.insert(format!("calinski_{k}"), Cell::Number(ch));
                }
                if !quiet {
                    let s_ch = if ch.is_finite() { format!("{ch:>12.2}") } else { format!("{:>12}", ".") };
                    println!("  {:>8}        {}", k, s_ch);
                }
            }
            r_map.insert("rule".into(), Cell::String("calinski".into()));
            r_map.insert("label".into(), Cell::String("C-H pseudo-F".into()));
            r_map.insert("longlabel".into(), Cell::String("Calinski & Harabasz pseudo-F".into()));
        }
    }
    interp.r_results = r_map;
    Ok(())
}

fn exec_list(interp: &Interpreter, after: &str, quiet: bool) {
    let (main, options) = split_comma(after.trim());
    let toks: Vec<String> = main.split_whitespace().map(|s| s.to_string()).collect();
    let names: Vec<String> = if toks.is_empty() {
        interp.mv_state.cluster.order.clone()
    } else {
        toks.iter()
            .flat_map(|t| {
                let mut out = Vec::new();
                for nm in &interp.mv_state.cluster.order {
                    if t.contains('*') {
                        let pat = t.replace('*', "");
                        if nm.starts_with(&pat) || nm.ends_with(&pat) || nm.contains(&pat) {
                            out.push(nm.clone());
                        }
                    } else if nm == t {
                        out.push(nm.clone());
                    }
                }
                out
            })
            .collect()
    };
    let opt_low = options.to_ascii_lowercase();
    let show_type = opt_low.contains("type") || opt_low.contains("method");
    let show_dissim = opt_low.contains("dissim");
    let show_var = opt_low.contains("var");
    let show_notes = opt_low.contains("note");
    for nm in names {
        if let Some(a) = interp.mv_state.cluster.analyses.get(&nm) {
            if !quiet {
                print!("{}", a.name);
                if show_type {
                    print!("  method: {}  measure: {}", a.method, a.measure);
                }
                if show_dissim {
                    print!("  {}", if a.similarity { "similarity" } else { "dissimilarity" });
                }
                if show_var && !a.varlist.is_empty() {
                    print!("  vars: {}", a.varlist.join(" "));
                }
                println!();
                if show_notes {
                    for (i, nt) in a.notes.iter().enumerate() {
                        println!("  {}. {nt}", i + 1);
                    }
                }
            }
        }
    }
}

fn exec_dir(interp: &Interpreter, quiet: bool) {
    if !quiet {
        for nm in &interp.mv_state.cluster.order {
            if let Some(a) = interp.mv_state.cluster.analyses.get(nm) {
                println!("{:20} {:12} {}", a.name, a.method, a.measure);
            }
        }
    }
}

pub(super) fn exec_clustermat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (sub, after) = split_word(rest.trim());
    let low = sub.trim_end_matches(',').to_ascii_lowercase();
    if low == "stop" || low == "st" {
        return exec_stop(interp, after, quiet);
    }
    let (main, options) = split_comma(after.trim());
    let toks: Vec<&str> = main.split_whitespace().collect();
    if toks.is_empty() {
        return Err(rc_err(198, "clustermat requires a matrix name"));
    }
    let matname = toks[toks.len() - 1].to_string();
    let raw = parse_matrix_arg(interp, &matname)?;
    let (name_opt, _gen, labelvar, rest_opts, _add, _clear) = parse_name_opt(options);
    let mut shape = "full".to_string();
    for opt in rest_opts {
        if let Some(inner) = parse_paren_option(&opt, &["shape"]) {
            shape = inner.trim().to_ascii_lowercase();
        }
    }
    let r_raw = raw.len();
    let c_raw = raw.first().map_or(0, Vec::len);
    let strict = shape == "llower" || shape == "uupper";
    let (n, d) = if shape == "full" || (r_raw == c_raw && (shape == "lower" || shape == "upper")) {
        if r_raw != c_raw {
            return Err(rc_err(503, "matrix must be square"));
        }
        let mut mat = zeros(r_raw, r_raw);
        for i in 0..r_raw {
            for j in 0..r_raw {
                mat[i][j] = if shape == "lower" {
                    if j <= i { raw[i][j] } else { raw[j][i] }
                } else if shape == "upper" {
                    if j >= i { raw[i][j] } else { raw[j][i] }
                } else {
                    raw[i][j]
                };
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
    if n == 0 {
        return Err(rc_err(503, "empty matrix"));
    }
    let lname = normalize_linkage_method(&low);
    let merges = linkage_from_dist(&d, &lname, false);
    let stored_name = name_opt.unwrap_or_else(|| "clustermat".to_string());
    let assign = assignments_at_k(n, &merges, 2);
    let ana = ClusterAnalysis {
        name: stored_name.clone(),
        method: lname,
        measure: "matrix".into(),
        similarity: false,
        n,
        obs_indices: (0..n).collect(),
        assign,
        k: 2,
        merges: merges.clone(),
        tree_height: merges.iter().map(|m| m.2).collect(),
        varlist: Vec::new(),
        data_rows: Vec::new(),
        dist: d,
        labelvar,
        notes: Vec::new(),
        sse: 0.0,
        custom_type: None,
        tags: BTreeMap::new(),
        gen_vars: Vec::new(),
    };
    store_analysis(interp, ana);
    if !quiet {
        println!("Cluster analysis: {stored_name}");
    }
    Ok(())
}

fn exec_tree(interp: &mut Interpreter, after: &str, quiet: bool) -> Result<(), String> {
    let (main_raw, options) = split_comma(after.trim());
    let (main, _qualifiers) = split_qualifiers(main_raw)?;
    let name = main.split_whitespace().next().unwrap_or("").to_string();
    let ana_name = if name.is_empty() {
        interp.mv_state.cluster.last.clone()
    } else {
        Some(name)
    }
    .ok_or_else(|| rc_err(301, "last cluster analysis not found"))?;
    let a = interp
        .mv_state
        .cluster
        .analyses
        .get(&ana_name)
        .cloned()
        .ok_or_else(|| rc_err(301, format!("cluster analysis {ana_name} not found")))?;
    if a.merges.is_empty() {
        return Err(rc_err(198, "dendrogram requires hierarchical cluster analysis"));
    }
    let opt_low = options.to_ascii_lowercase();
    let horizontal = opt_low.contains("horiz");
    let mut cut_val: Option<f64> = None;
    let mut label_var: Option<String> = a.labelvar.clone();
    for opt in split_option_tokens(options) {
        if let Some(cv) = parse_paren_option(&opt, &["cutvalue", "cutval"]) {
            cut_val = cv.trim().parse::<f64>().ok().map(|v| {
                if a.similarity { 1.0 - v } else { v }
            });
        } else if let Some(cn) = parse_paren_option(&opt, &["cutnumber", "cutnum"]) {
            if let Ok(k) = cn.trim().parse::<usize>() {
                if k >= 1 && k <= a.n && !a.merges.is_empty() {
                    let idx = a.n.saturating_sub(k).min(a.merges.len() - 1);
                    cut_val = Some(a.merges[idx].2);
                }
            }
        } else if let Some(lv) = parse_paren_option(&opt, &["labels", "label"]) {
            label_var = Some(lv.trim().to_string());
        }
    }
    let leaf_labels: Vec<String> = if let (Some(ds), Some(lv)) = (interp.dataset.as_ref(), label_var.as_deref()) {
        if let Ok(col) = ds.column_index(lv) {
            a.obs_indices
                .iter()
                .map(|&r| match ds.rows.get(r).and_then(|row| row.get(col)) {
                    Some(Cell::String(s)) => s.trim().to_string(),
                    Some(Cell::Number(v)) => format!("{v}"),
                    _ => format!("{}", r + 1),
                })
                .collect()
        } else {
            (1..=a.n).map(|i| format!("{i}")).collect()
        }
    } else {
        (1..=a.n).map(|i| format!("{i}")).collect()
    };
    if !quiet {
        println!("Dendrogram for {} cluster analysis ({}, {})", a.name, a.method, a.measure);
    }
    let svg = crate::mv_plots::render_dendrogram(
        &format!("Dendrogram for {} cluster analysis", a.name),
        &format!("{} linkage, {} dissimilarity", a.method, a.measure),
        a.n,
        &a.merges,
        &leaf_labels,
        horizontal,
        cut_val,
    );
    super::mv_cmds::save_mv_svg(interp, svg, options, quiet)
}

pub(super) fn exec_cluster(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (sub, after) = split_word(rest.trim());
    let had_comma = sub.ends_with(',');
    let sub = sub.trim_end_matches(',');
    let after_owned = if had_comma { format!(",{after}") } else { after.to_string() };
    let after = after_owned.as_str();
    let low = sub.to_ascii_lowercase();
    match low.as_str() {
        "kmeans" | "kmean" | "k" => exec_kmeans(interp, after, false, quiet),
        "kmedians" | "kmedian" | "kmed" => exec_kmeans(interp, after, true, quiet),
        "generate" | "gen" | "g" => exec_generate(interp, after, quiet),
        "stop" | "st" => exec_stop(interp, after, quiet),
        "list" | "li" | "l" => {
            exec_list(interp, after, quiet);
            Ok(())
        }
        "dir" | "directory" => {
            exec_dir(interp, quiet);
            Ok(())
        }
        "tree" | "tr" | "dendrogram" | "dend" => {
            exec_tree(interp, after, quiet)
        }
        "drop" => {
            let (main, _opts) = split_comma(after.trim());
            for nm in main.split_whitespace() {
                if nm == "_all" {
                    interp.mv_state.cluster.analyses.clear();
                    interp.mv_state.cluster.order.clear();
                    interp.mv_state.cluster.last = None;
                } else {
                    interp.mv_state.cluster.analyses.remove(nm);
                    interp.mv_state.cluster.order.retain(|x| x != nm);
                    if interp.mv_state.cluster.last.as_deref() == Some(nm) {
                        interp.mv_state.cluster.last = interp.mv_state.cluster.order.last().cloned();
                    }
                }
            }
            Ok(())
        }
        "delete" => {
            let (main, opts) = split_comma(after.trim());
            let nm = main.trim_end_matches(',').trim();
            if opts.trim().is_empty() {
                for tok in main.split_whitespace() {
                    if tok == "_all" {
                        interp.mv_state.cluster.analyses.clear();
                        interp.mv_state.cluster.order.clear();
                        interp.mv_state.cluster.last = None;
                    } else {
                        interp.mv_state.cluster.analyses.remove(tok);
                        interp.mv_state.cluster.order.retain(|x| x != tok);
                        if interp.mv_state.cluster.last.as_deref() == Some(tok) {
                            interp.mv_state.cluster.last = interp.mv_state.cluster.order.last().cloned();
                        }
                    }
                }
                return Ok(());
            }
            let opt_toks = split_option_tokens(opts);
            let mut drop_whole = false;
            for ot in &opt_toks {
                let ol = ot.to_ascii_lowercase();
                if ol == "zap" || ol == "delname" {
                    drop_whole = true;
                }
            }
            if drop_whole {
                interp.mv_state.cluster.analyses.remove(nm);
                interp.mv_state.cluster.order.retain(|x| x != nm);
                if interp.mv_state.cluster.last.as_deref() == Some(nm) {
                    interp.mv_state.cluster.last = interp.mv_state.cluster.order.last().cloned();
                }
                return Ok(());
            }
            if let Some(ana) = interp.mv_state.cluster.analyses.get_mut(nm) {
                for ot in opt_toks {
                    let ol = ot.to_ascii_lowercase();
                    if ol == "method" {
                        ana.method.clear();
                    } else if ol == "type" {
                        ana.custom_type = None;
                    } else if ol == "similarity" || ol == "dissimilarity" {
                        ana.measure.clear();
                    } else if ol == "allnotes" {
                        ana.notes.clear();
                    } else if let Some(inner) = parse_paren_option(&ot, &["notes", "note"]) {
                        let idxs = parse_groups_spec(&inner);
                        let mut keep = Vec::new();
                        for (i, nt) in ana.notes.iter().enumerate() {
                            if !idxs.contains(&(i + 1)) {
                                keep.push(nt.clone());
                            }
                        }
                        ana.notes = keep;
                    } else if ol == "allvars" || ol == "allvarzap" {
                        ana.varlist.clear();
                    } else if ol == "allothers" {
                        ana.tags.retain(|k, _| !k.starts_with("other:"));
                    } else if let Some(tag) = parse_paren_option(&ot, &["other"]) {
                        ana.tags.remove(&format!("other:{}", tag.trim()));
                    } else if ol == "allchars" {
                        ana.tags.retain(|k, _| !k.starts_with("char:"));
                    } else if let Some(tag) = parse_paren_option(&ot, &["char"]) {
                        ana.tags.remove(&format!("char:{}", tag.trim()));
                    }
                }
            }
            Ok(())
        }
        "use" => {
            let nm = after.split_whitespace().next().unwrap_or("");
            if interp.mv_state.cluster.analyses.contains_key(nm) {
                interp.mv_state.cluster.last = Some(nm.to_string());
                Ok(())
            } else {
                Err(rc_err(111, format!("cluster analysis {nm} not found")))
            }
        }
        "ren" | "rename" => {
            let toks: Vec<&str> = after.split_whitespace().collect();
            if toks.len() < 2 {
                return Err(rc_err(198, "cluster rename requires oldname newname"));
            }
            let (old_pat, new_name) = (toks[0].to_string(), toks[1].to_string());
            if old_pat.contains('*') || old_pat.contains('?') {
                let matched: Vec<String> = interp
                    .mv_state
                    .cluster
                    .order
                    .iter()
                    .filter(|n| cluster_glob_match(&old_pat, n))
                    .cloned()
                    .collect();
                if matched.is_empty() {
                    return Err(rc_err(111, format!("cluster analysis {old_pat} not found")));
                }
                let prefix = old_pat.trim_end_matches('*').trim_end_matches('?');
                let multi_match = matched.len() > 1;
                for old in matched {
                    let target = if old_pat.contains('*') && !prefix.is_empty() && old.len() > prefix.len() && multi_match {
                        format!("{new_name}{}", &old[prefix.len()..])
                    } else {
                        new_name.clone()
                    };
                    if let Some(mut ana) = interp.mv_state.cluster.analyses.remove(&old) {
                        ana.name = target.clone();
                        interp.mv_state.cluster.analyses.insert(target.clone(), ana);
                        for slot in &mut interp.mv_state.cluster.order {
                            if slot == &old {
                                *slot = target.clone();
                            }
                        }
                        if interp.mv_state.cluster.last.as_deref() == Some(old.as_str()) {
                            interp.mv_state.cluster.last = Some(target);
                        }
                    }
                }
                return Ok(());
            }
            let mut ana = interp
                .mv_state
                .cluster
                .analyses
                .remove(&old_pat)
                .ok_or_else(|| rc_err(111, format!("cluster analysis {old_pat} not found")))?;
            ana.name = new_name.clone();
            interp.mv_state.cluster.analyses.insert(new_name.clone(), ana);
            for slot in &mut interp.mv_state.cluster.order {
                if slot == &old_pat {
                    *slot = new_name.clone();
                }
            }
            if interp.mv_state.cluster.last.as_deref() == Some(old_pat.as_str()) {
                interp.mv_state.cluster.last = Some(new_name);
            }
            Ok(())
        }
        "renamevar" => {
            let (main, options) = split_comma(after.trim());
            let toks: Vec<&str> = main.split_whitespace().collect();
            if toks.len() < 2 {
                return Err(rc_err(198, "cluster renamevar requires oldvar newvar"));
            }
            let (old, new) = (toks[0], toks[1]);
            let mut name_pat: Option<String> = None;
            let mut prefix_mode = false;
            for opt in split_option_tokens(options) {
                let ol = opt.to_ascii_lowercase();
                if ol == "prefix" || ol == "pref" || ol == "pre" {
                    prefix_mode = true;
                } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
                    name_pat = Some(inner.trim().to_string());
                }
            }
            let target_names: Vec<String> = match name_pat {
                Some(ref pat) => interp
                    .mv_state
                    .cluster
                    .order
                    .iter()
                    .filter(|n| cluster_glob_match(pat, n))
                    .cloned()
                    .collect(),
                None => interp.mv_state.cluster.order.clone(),
            };
            let mut rename_pairs: Vec<(String, String)> = Vec::new();
            for tn in target_names {
                if let Some(ana) = interp.mv_state.cluster.analyses.get_mut(&tn) {
                    if prefix_mode {
                        for gv in &mut ana.gen_vars {
                            if let Some(rest_v) = gv.strip_prefix(old) {
                                let target = format!("{new}{rest_v}");
                                let pair = (gv.clone(), target.clone());
                                if !rename_pairs.contains(&pair) {
                                    rename_pairs.push(pair);
                                }
                                *gv = target;
                            }
                        }
                        for k in ana.tags.keys().cloned().collect::<Vec<_>>() {
                            if !k.starts_with("var:") {
                                continue;
                            }
                            if let Some(val) = ana.tags.get_mut(&k) {
                                if let Some(rest_v) = val.strip_prefix(old) {
                                    let target = format!("{new}{rest_v}");
                                    let pair = (val.clone(), target.clone());
                                    if !rename_pairs.contains(&pair) {
                                        rename_pairs.push(pair);
                                    }
                                    *val = target;
                                }
                            }
                        }
                    } else {
                        for gv in &mut ana.gen_vars {
                            if gv == old {
                                let pair = (gv.clone(), new.to_string());
                                if !rename_pairs.contains(&pair) {
                                    rename_pairs.push(pair);
                                }
                                *gv = new.to_string();
                            }
                        }
                        for k in ana.tags.keys().cloned().collect::<Vec<_>>() {
                            if !k.starts_with("var:") {
                                continue;
                            }
                            if let Some(val) = ana.tags.get_mut(&k) {
                                if val == old {
                                    let pair = (val.clone(), new.to_string());
                                    if !rename_pairs.contains(&pair) {
                                        rename_pairs.push(pair);
                                    }
                                    *val = new.to_string();
                                }
                            }
                        }
                    }
                }
            }
            if let Some(ds) = interp.dataset.as_mut() {
                for (src, dst) in rename_pairs {
                    if let Ok(ci) = ds.column_index(&src) {
                        if ds.column_index(&dst).is_err() {
                            ds.variables[ci].name = dst;
                        }
                    }
                }
            }
            Ok(())
        }
        "note" | "notes" => {
            let trimmed = after.trim();
            if let Some(rest_drop) = trimmed.strip_prefix("drop ") {
                let (nm_part, qualifiers) = split_qualifiers(rest_drop)?;
                let nm = nm_part.split_whitespace().next().unwrap_or("");
                if let Some(ana) = interp.mv_state.cluster.analyses.get_mut(nm) {
                    if let Some(in_spec) = qualifiers.in_range.as_deref() {
                        let s = in_spec.trim().to_ascii_lowercase();
                        let n_notes = ana.notes.len();
                        let (lo, hi) = if let Some((a, b)) = s.split_once('/') {
                            let lo_v = if a.trim() == "f" { 1 } else { a.trim().parse::<usize>().unwrap_or(1) };
                            let hi_v = if b.trim() == "l" { n_notes } else { b.trim().parse::<usize>().unwrap_or(lo_v) };
                            (lo_v, hi_v)
                        } else if s == "f" {
                            (1, 1)
                        } else if s == "l" {
                            (n_notes, n_notes)
                        } else {
                            let v = s.parse::<usize>().unwrap_or(0);
                            (v, v)
                        };
                        let mut kept = Vec::new();
                        for (i, nt) in ana.notes.iter().enumerate() {
                            let idx1 = i + 1;
                            if idx1 < lo || idx1 > hi {
                                kept.push(nt.clone());
                            }
                        }
                        ana.notes = kept;
                    } else {
                        ana.notes.clear();
                    }
                }
                return Ok(());
            }
            if let Some((nm_pat, body)) = trimmed.split_once(':') {
                let nm_pat = nm_pat.trim();
                let body = body.trim();
                let matched: Vec<String> = interp
                    .mv_state
                    .cluster
                    .order
                    .iter()
                    .filter(|n| cluster_glob_match(nm_pat, n))
                    .cloned()
                    .collect();
                if matched.is_empty() {
                    return Err(rc_err(111, format!("cluster analysis {nm_pat} not found")));
                }
                if !body.is_empty() {
                    for nm in matched {
                        if let Some(ana) = interp.mv_state.cluster.analyses.get_mut(&nm) {
                            ana.notes.push(body.to_string());
                        }
                    }
                }
            } else if !trimmed.is_empty() {
                for pat in trimmed.split_whitespace() {
                    let matched: Vec<String> = interp
                        .mv_state
                        .cluster
                        .order
                        .iter()
                        .filter(|n| cluster_glob_match(pat, n))
                        .cloned()
                        .collect();
                    for nm in matched {
                        if let Some(ana) = interp.mv_state.cluster.analyses.get(&nm) {
                            if !quiet {
                                println!("{}:", ana.name);
                                for (i, nt) in ana.notes.iter().enumerate() {
                                    println!("  {}. {nt}", i + 1);
                                }
                            }
                        }
                    }
                }
            }
            Ok(())
        }
        "set" => {
            let (main, options) = split_comma(after.trim());
            let mut clname = main.trim_end_matches(',').trim().to_string();
            let opt_toks = split_option_tokens(options);
            let mut addname = false;
            for ot in &opt_toks {
                if ot.eq_ignore_ascii_case("addname") || ot.eq_ignore_ascii_case("add") {
                    addname = true;
                }
            }
            if clname.is_empty() && addname {
                let mut idx = interp.mv_state.cluster.analyses.len() + 1;
                while interp.mv_state.cluster.analyses.contains_key(&format!("_clus_{idx}")) {
                    idx += 1;
                }
                clname = format!("_clus_{idx}");
            }
            if addname && !clname.is_empty() && !interp.mv_state.cluster.analyses.contains_key(&clname) {
                let ana = ClusterAnalysis {
                    name: clname.clone(),
                    method: String::new(),
                    measure: String::new(),
                    similarity: false,
                    n: 0,
                    obs_indices: Vec::new(),
                    assign: Vec::new(),
                    k: 0,
                    merges: Vec::new(),
                    tree_height: Vec::new(),
                    varlist: Vec::new(),
                    data_rows: Vec::new(),
                    dist: Vec::new(),
                    labelvar: None,
                    notes: Vec::new(),
                    sse: 0.0,
                    custom_type: None,
                    tags: BTreeMap::new(),
                    gen_vars: Vec::new(),
                };
                store_analysis(interp, ana);
            }
            if let Some(ana) = interp.mv_state.cluster.analyses.get_mut(&clname) {
                for ot in opt_toks {
                    if let Some(inner) = parse_paren_option(&ot, &["method", "meth"]) {
                        ana.method = inner.trim().to_string();
                    } else if let Some(inner) = parse_paren_option(&ot, &["type"]) {
                        ana.custom_type = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&ot, &["similarity", "sim"]) {
                        ana.measure = normalize_measure(&inner);
                        ana.similarity = true;
                    } else if let Some(inner) = parse_paren_option(&ot, &["dissimilarity", "dissim", "measure", "meas"]) {
                        ana.measure = normalize_measure(&inner);
                        ana.similarity = false;
                    } else if let Some(inner) = parse_paren_option(&ot, &["note"]) {
                        ana.notes.push(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&ot, &["var"]) {
                        let mut parts = inner.split_whitespace();
                        if let Some(tag) = parts.next() {
                            let val = parts.collect::<Vec<_>>().join(" ");
                            ana.tags.insert(format!("var:{tag}"), val.clone());
                            if !val.is_empty() && !ana.varlist.contains(&val) {
                                ana.varlist.push(val.clone());
                            }
                            if !val.is_empty() && !ana.gen_vars.contains(&val) {
                                ana.gen_vars.push(val);
                            }
                        }
                    } else if let Some(inner) = parse_paren_option(&ot, &["char"]) {
                        let mut parts = inner.split_whitespace();
                        if let Some(tag) = parts.next() {
                            let val = parts.collect::<Vec<_>>().join(" ");
                            ana.tags.insert(format!("char:{tag}"), val);
                        }
                    } else if let Some(inner) = parse_paren_option(&ot, &["other"]) {
                        let mut parts = inner.split_whitespace();
                        if let Some(tag) = parts.next() {
                            let val = parts.collect::<Vec<_>>().join(" ");
                            ana.tags.insert(format!("other:{tag}"), val);
                        }
                    }
                }
            }
            if !clname.is_empty() {
                interp.r_results.insert("name".into(), Cell::String(clname));
            }
            Ok(())
        }
        "query" => {
            let qname = after.split_whitespace().next().unwrap_or("");
            let mut r_map = HashMap::new();
            let names: Vec<String> = interp.mv_state.cluster.order.clone();
            if let Some(last) = &interp.mv_state.cluster.last {
                r_map.insert("last".into(), Cell::String(last.clone()));
            }
            if !names.is_empty() {
                r_map.insert("names".into(), Cell::String(names.join(" ")));
            }
            let target = if !qname.is_empty() {
                Some(qname.to_string())
            } else {
                interp.mv_state.cluster.last.clone()
            };
            if let Some(tn) = target {
                if let Some(ana) = interp.mv_state.cluster.analyses.get(&tn) {
                    r_map.insert("name".into(), Cell::String(ana.name.clone()));
                    r_map.insert("method".into(), Cell::String(ana.method.clone()));
                    r_map.insert("measure".into(), Cell::String(ana.measure.clone()));
                    if ana.similarity {
                        r_map.insert("similarity".into(), Cell::String(ana.measure.clone()));
                    } else if !ana.measure.is_empty() {
                        r_map.insert("dissimilarity".into(), Cell::String(ana.measure.clone()));
                    }
                    let ty = ana.custom_type.clone().unwrap_or_else(|| {
                        if ana.merges.is_empty() { "partition" } else { "hierarchical" }.into()
                    });
                    r_map.insert("type".into(), Cell::String(ty));
                    r_map.insert("varlist".into(), Cell::String(ana.varlist.join(" ")));
                    for (i, nt) in ana.notes.iter().enumerate() {
                        r_map.insert(format!("note{}", i + 1), Cell::String(nt.clone()));
                    }
                    if !quiet {
                        println!("  {}  method={}  measure={}", ana.name, ana.method, ana.measure);
                    }
                }
            }
            interp.r_results = r_map;
            Ok(())
        }
        "parsedistance" => {
            let unab = after.trim().to_string();
            let norm = normalize_measure(&unab);
            let darg = parse_minkowski_p(&norm).map(|p| format!("{p}"));
            let dist_name = if darg.is_some() { "L".to_string() } else { norm.clone() };
            let is_sim = is_similarity_measure(&norm);
            let dtype = if is_sim { "similarity" } else { "dissimilarity" };
            let drange = if is_sim { "1 0" } else { "0 ." };
            interp.s_results.clear();
            interp.s_results.insert("dist".into(), Cell::String(dist_name.clone()));
            interp.s_results.insert("unab".into(), Cell::String(unab));
            interp.s_results.insert("dtype".into(), Cell::String(dtype.into()));
            interp.s_results.insert("drange".into(), Cell::String(drange.into()));
            if let Some(arg) = darg {
                interp.s_results.insert("darg".into(), Cell::String(arg));
            }
            if is_binary_measure(&norm) {
                interp.s_results.insert("binary".into(), Cell::String("binary".into()));
            }
            // Clear r() so callers observe Stata's s() contract.
            interp.r_results.clear();
            Ok(())
        }
        "measures" => exec_measures(interp, after, quiet),
        "ward" | "wards" | "wardslink" | "wardslinkage" | "wardlink" | "wardlinkage" | "w" => {
            exec_linkage(interp, "ward", after, quiet)
        }
        "wa" | "waverage" | "waveragelink" | "waveragelinkage" => {
            exec_linkage(interp, "waverage", after, quiet)
        }
        "s" | "single" | "singlelink" | "singlelinkage" | "slink" => {
            exec_linkage(interp, "single", after, quiet)
        }
        "c" | "complete" | "completelink" | "completelinkage" | "clink" => {
            exec_linkage(interp, "complete", after, quiet)
        }
        "a" | "average" | "averagelink" | "averagelinkage" | "alink" => {
            exec_linkage(interp, "average", after, quiet)
        }
        "centroid" | "centroidlink" | "centroidlinkage" => {
            exec_linkage(interp, "centroid", after, quiet)
        }
        "median" | "medianlink" | "medianlinkage" | "m" => {
            exec_linkage(interp, "median", after, quiet)
        }
        other => Err(subcommand_err("cluster", other)),
    }
}

fn exec_measures(interp: &mut Interpreter, after: &str, _quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(after.trim());
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let (names, obs, rows) = extract_rows(interp, &var_part, &qualifiers)?;
    let n = rows.len();
    let ranges = compute_ranges(&rows);
    let mut gen_names: Vec<String> = Vec::new();
    let mut compare_idx: Vec<usize> = Vec::new();
    let mut measure = "L2".to_string();
    let mut force_dissim = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["gen", "generate"]) {
            gen_names = inner.split_whitespace().map(|s| s.to_string()).collect();
        } else if let Some(inner) = parse_paren_option(&opt, &["compare", "comp"]) {
            for tok in inner.split_whitespace() {
                if let Some((a, b)) = tok.split_once('/') {
                    let lo: usize = a.trim().parse().unwrap_or(1);
                    let hi: usize = b.trim().parse().unwrap_or(lo);
                    for v in lo..=hi {
                        if v >= 1 {
                            compare_idx.push(v - 1);
                        }
                    }
                } else if let Ok(v) = tok.trim().parse::<usize>() {
                    if v >= 1 {
                        compare_idx.push(v - 1);
                    }
                }
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["measure", "meas"]) {
            measure = normalize_measure(&inner);
        } else if low == "dissimilarity" || low == "dissim" {
            force_dissim = true;
        } else if low == "propcompare" || low == "propcomp" || low == "allbinary" || low == "allbin" || low == "similarity" || low == "sim" {
            // propcompare is handled continuously by pair_dist for [0,1] values
        } else if low.contains("matching") || low == "match" {
            measure = "matching".to_string();
        } else if low == "l1" || low == "abs" || low == "absolute" {
            measure = "L1".to_string();
        } else if low.starts_with("jacc") {
            measure = "Jaccard".to_string();
        } else if low.starts_with("dice") {
            measure = "Dice".to_string();
        } else if low.starts_with("gower") {
            measure = "Gower".to_string();
        } else if let Some(bm) = try_parse_bare_measure(&opt) {
            measure = bm;
        }
    }
    let ds_ref = interp
        .dataset
        .as_ref()
        .ok_or_else(|| rc_err(2000, "no data in memory"))?;
    let nrows = ds_ref.row_count();
    let col_idx: Vec<usize> = names
        .iter()
        .map(|nm| ds_ref.column_index(nm))
        .collect::<Result<_, _>>()?;
    // Extract compare rows from the full dataset by 1-based obs index (compare() can reference obs outside if/in).
    let cmp_rows: Vec<Option<Vec<f64>>> = compare_idx
        .iter()
        .map(|&ci| {
            if ci < nrows {
                let mut v = Vec::with_capacity(col_idx.len());
                for &c in &col_idx {
                    if let Some(x) = ds_ref.rows[ci][c].as_number() {
                        v.push(x);
                    } else {
                        return None;
                    }
                }
                Some(v)
            } else {
                None
            }
        })
        .collect();
    let return_sim = is_similarity_measure(&measure) && !force_dissim;
    for (gi, gv) in gen_names.iter().enumerate() {
        let mut vals = vec![Cell::Missing; nrows];
        if let Some(Some(ref cmp_row)) = cmp_rows.get(gi) {
            for i in 0..n {
                let d = pair_dist(&rows[i], cmp_row, &measure, &ranges);
                let out_v = if return_sim { 1.0 - d } else { d };
                let orig = obs.get(i).copied().unwrap_or(i);
                if orig < nrows {
                    vals[orig] = Cell::Number(out_v);
                }
            }
        }
        let ds_mut = interp.dataset.as_mut().unwrap();
        if let Ok(c) = ds_mut.column_index(gv) {
            for r in 0..nrows {
                ds_mut.rows[r][c] = vals[r].clone();
            }
        } else {
            ds_mut.add_variable(gv.clone(), VariableType::Float, vals)?;
        }
    }
    Ok(())
}
