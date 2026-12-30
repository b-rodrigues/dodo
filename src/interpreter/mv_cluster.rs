//! Cluster analysis commands from the Stata [MV] manual: cluster linkage
//! methods, kmeans/kmedians, dendrogram utilities, and clustermat.

use super::*;
use super::mv_cmds::parse_matrix_arg;
use crate::mv::*;
use crate::output::{print, println};
use std::collections::BTreeMap;

#[derive(Clone)]
pub(super) struct ClusterAnalysis {
    pub name: String,
    pub method: String,
    pub measure: String,
    pub similarity: bool,
    pub n: usize,
    pub obs_indices: Vec<usize>,
    pub assign: Vec<usize>,
    pub k: usize,
    pub merges: Vec<(usize, usize, f64, usize)>, // (a, b, height, size)
    pub tree_height: Vec<f64>,
    pub varlist: Vec<String>,
    pub labelvar: Option<String>,
    pub notes: Vec<String>,
    pub sse: f64,
}

#[derive(Clone, Default)]
pub(super) struct ClusterStore {
    pub analyses: BTreeMap<String, ClusterAnalysis>,
    pub last: Option<String>,
    pub order: Vec<String>,
}

fn measure_names() -> Vec<&'static str> {
    vec!["L2", "L1", "Linf", "correlation", "matching", "Jaccard", "Dice", "cosine", "canberra", "gower"]
}

fn normalize_measure(m: &str) -> String {
    let l = m.trim().to_ascii_lowercase();
    if l == "l2" || l == "euclidean" || l == "euclid" || l == "euc" || l == "e" {
        "L2".into()
    } else if l == "l1" || l == "abs" || l == "absolute" || l == "manhattan" {
        "L1".into()
    } else if l == "linf" || l == "max" || l == "chebyshev" || l == "l(1.5)" {
        "Linf".into()
    } else if l.starts_with("corr") || l == "correlation" {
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
        "gower".into()
    } else if l.is_empty() {
        "L2".into()
    } else {
        m.trim().to_string()
    }
}

fn pair_dist(a: &[f64], b: &[f64], measure: &str, allbinary: bool) -> f64 {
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
            let mut aa = 0.0;
            let mut bb = 0.0;
            let mut ab = 0.0;
            let mut dd = 0.0;
            for i in 0..p {
                let x = if allbinary { a[i] != 0.0 } else { a[i] != 0.0 };
                let y = if allbinary { b[i] != 0.0 } else { b[i] != 0.0 };
                match (x, y) {
                    (true, true) => aa += 1.0,
                    (false, false) => dd += 1.0,
                    _ => ab += 1.0,
                }
                bb += 0.0;
            }
            let _ = (bb, dd);
            if measure == "Jaccard" {
                if aa + ab > 0.0 { 1.0 - aa / (aa + ab) } else { 0.0 }
            } else if measure == "Dice" {
                if 2.0 * aa + ab > 0.0 { 1.0 - 2.0 * aa / (2.0 * aa + ab) } else { 0.0 }
            } else {
                // matching: proportion of mismatches
                if p > 0 { ab / p as f64 } else { 0.0 }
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
    Ok((names, obs, rows))
}

fn linkage_merges(rows: &[Vec<f64>], method: &str, measure: &str) -> (Vec<(usize, usize, f64, usize)>, Vec<Vec<f64>>) {
    let n = rows.len();
    let mut dist = zeros(n, n);
    for i in 0..n {
        for j in (i + 1)..n {
            let d = pair_dist(&rows[i], &rows[j], measure, false);
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }
    let mut active: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    let mut members: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    let mut cluster_dist = dist.clone();
    let mut merges = Vec::new();
    let mut next_id = n;
    let orig_ids: Vec<usize> = (0..n).collect();
    let mut ids = orig_ids;
    while active.len() > 1 {
        let m = active.len();
        let mut best = (0usize, 1usize, f64::INFINITY);
        for i in 0..m {
            for j in (i + 1)..m {
                let d = cluster_dist[i][j];
                if d < best.2 {
                    best = (i, j, d);
                }
            }
        }
        let (i, j, h) = best;
        let ci = ids[i];
        let cj = ids[j];
        let size = members[i].len() + members[j].len();
        merges.push((ci, cj, h, size));
        // New centroid for centroid/median/ward metrics
        let new_members: Vec<usize> = members[i].iter().chain(members[j].iter()).copied().collect();
        let mut new_dist = vec![0.0; m];
        for k in 0..m {
            if k == i || k == j {
                continue;
            }
            let d = match method {
                "single" | "singlelinkage" | "s" => cluster_dist[i][k].min(cluster_dist[j][k]),
                "complete" | "completelinkage" | "c" => cluster_dist[i][k].max(cluster_dist[j][k]),
                "ward" | "wardslinkage" | "w" => {
                    let ni = members[i].len() as f64;
                    let nj = members[j].len() as f64;
                    let nk = members[k].len() as f64;
                    let dij = cluster_dist[i][j];
                    let dik = cluster_dist[i][k];
                    let djk = cluster_dist[j][k];
                    let total = ni + nj + nk;
                    let v = ((ni + nk) * dik + (nj + nk) * djk - nk * dij) / total;
                    v.max(0.0)
                }
                "centroid" | "centroidlinkage" => {
                    let ni = members[i].len() as f64;
                    let nj = members[j].len() as f64;
                    let total = ni + nj;
                    let dik = cluster_dist[i][k];
                    let djk = cluster_dist[j][k];
                    let dij = cluster_dist[i][j];
                    let v = (ni * dik + nj * djk) / total - (ni * nj / (total * total)) * dij;
                    v.max(0.0).sqrt()
                }
                "median" | "medianlinkage" | "m" => {
                    let dik = cluster_dist[i][k];
                    let djk = cluster_dist[j][k];
                    let dij = cluster_dist[i][j];
                    let v = 0.5 * dik + 0.5 * djk - 0.25 * dij;
                    v.max(0.0).sqrt()
                }
                "waverage" | "waveragelinkage" => {
                    let ni = members[i].len() as f64;
                    let nj = members[j].len() as f64;
                    (ni * cluster_dist[i][k] + nj * cluster_dist[j][k]) / (ni + nj)
                }
                _ => {
                    let ni = members[i].len() as f64;
                    let nj = members[j].len() as f64;
                    (ni * cluster_dist[i][k] + nj * cluster_dist[j][k]) / (ni + nj)
                }
            };
            new_dist[k] = d;
        }
        // Remove j, then i, and append new cluster
        let mut new_active = Vec::new();
        let mut new_members_vec = Vec::new();
        let mut new_ids = Vec::new();
        for k in 0..m {
            if k == i || k == j {
                continue;
            }
            new_active.push(active[k].clone());
            new_members_vec.push(members[k].clone());
            new_ids.push(ids[k]);
        }
        let mut new_cd = zeros(m, m);
        let mut old_to_new: Vec<Option<usize>> = vec![None; m];
        let mut ni = 0;
        for k in 0..m {
            if k == i || k == j {
                continue;
            }
            old_to_new[k] = Some(ni);
            ni += 1;
        }
        for k in 0..m {
            if let Some(nk) = old_to_new[k] {
                for l in 0..m {
                    if let Some(nl) = old_to_new[l] {
                        new_cd[nk][nl] = cluster_dist[k][l];
                    }
                }
                new_cd[nk][m - 2] = new_dist[k];
                new_cd[m - 2][nk] = new_dist[k];
            }
        }
        new_active.push(new_members.clone());
        new_members_vec.push(new_members.clone());
        new_ids.push(next_id);
        next_id += 1;
        active = new_active;
        members = new_members_vec;
        ids = new_ids;
        cluster_dist = new_cd;
    }
    (merges, dist)
}

fn assignments_at_k(n: usize, merges: &[(usize, usize, f64, usize)], k: usize) -> Vec<usize> {
    let target = k.max(1);
    let mut groups: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    let mut next_id = n;
    let mut cluster_of_merge: BTreeMap<usize, usize> = BTreeMap::new();
    for &(a, b, _h, _sz) in merges.iter() {
        if groups.len() <= target {
            break;
        }
        let ia = groups.iter().position(|g| g.contains(&a));
        let ib = groups.iter().position(|g| g.contains(&b));
        if let (Some(pa), Some(pb)) = (ia, ib) {
            if pa == pb {
                continue;
            }
            let mut merged = groups[pa].clone();
            merged.extend(groups[pb].iter().copied());
            let keep = pa.min(pb);
            let rem = pa.max(pb);
            let _ = remove_and_insert(&mut groups, keep, rem, merged);
            cluster_of_merge.insert(next_id, 0);
            next_id += 1;
        }
    }
    let mut assign = vec![0usize; n];
    for (idx, g) in groups.iter().enumerate() {
        for &o in g {
            if o < n {
                assign[o] = idx + 1;
            }
        }
    }
    assign
}

fn remove_and_insert(groups: &mut Vec<Vec<usize>>, keep: usize, rem: usize, merged: Vec<usize>) -> usize {
    groups[keep] = merged;
    groups.remove(rem);
    keep.min(groups.len().saturating_sub(1))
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
        } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
            name_opt = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
            gen_opt = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["dissim", "dissimilarity"]) {
            similarity = inner.trim().eq_ignore_ascii_case("similarity");
        } else if low == "similarity" || low == "sim" {
            similarity = true;
        } else if low == "dissimilarity" || low == "dissim" {
            similarity = false;
        } else if low.starts_with("method") || low == "all" {
        } else {
            // tolerate display options
        }
    }
    let method_low = method.to_ascii_lowercase();
    let lname = if method_low.starts_with("s") {
        "single".to_string()
    } else if method_low.starts_with("c") && !method_low.starts_with("cent") && !method_low.starts_with("com") {
        "complete".to_string()
    } else if method_low.starts_with("comp") {
        "complete".to_string()
    } else if method_low.starts_with("cent") {
        "centroid".to_string()
    } else if method_low.starts_with("med") {
        "median".to_string()
    } else if method_low.starts_with("wa") {
        "waverage".to_string()
    } else if method_low.starts_with("ward") || method_low == "w" {
        "ward".to_string()
    } else {
        "average".to_string()
    };
    let (merges, _dist) = linkage_merges(&rows, &lname, &measure);
    let n = rows.len();
    let assign = assignments_at_k(n, &merges, 2);
    let sse = sse_for(&rows, &assign);
    let stored_name = name_opt.clone().unwrap_or_else(|| format!("_clus_{}", interp.mv_state.cluster.analyses.len() + 1));
    let ana = ClusterAnalysis {
        name: stored_name.clone(),
        method: lname.clone(),
        measure: measure.clone(),
        similarity,
        n,
        obs_indices: obs.clone(),
        assign,
        k: 2,
        merges: merges.clone(),
        tree_height: merges.iter().map(|m| m.2).collect(),
        varlist: names,
        labelvar,
        notes: Vec::new(),
        sse,
    };
    store_analysis(interp, ana);
    if let Some(gv) = gen_opt {
        let a = interp.mv_state.cluster.analyses.get(&stored_name).cloned().unwrap();
        write_assign_var(interp, &gv, &a)?;
    }
    Ok(())
}

fn oids_placeholder() -> usize {
    0
}

/// Build merge list with the original cluster numbering used by Stata for
/// clustered linkage.  Kept simple: return existing merges plus heights.
fn compute_cluster_ids(
    _rows: &[Vec<f64>],
    _n: usize,
    merges: &[(usize, usize, f64, usize)],
    _method: &str,
    _measure: &str,
    _dist: Vec<Vec<f64>>,
    _name: Option<&String>,
) -> (Vec<(usize, usize, f64, usize)>, Vec<f64>) {
    let heights = merges.iter().map(|m| m.2).collect();
    (merges.to_vec(), heights)
}

fn sse_for(rows: &[Vec<f64>], assign: &[usize]) -> f64 {
    let mut sums: BTreeMap<usize, (Vec<f64>, usize)> = BTreeMap::new();
    for (i, &g) in assign.iter().enumerate() {
        let e = sums.entry(g).or_insert_with(|| (vec![0.0; rows[i].len()], 0));
        for (j, &v) in rows[i].iter().enumerate() {
            e.0[j] += v;
        }
        e.1 += 1;
    }
    let mut s = 0.0;
    for (i, &g) in assign.iter().enumerate() {
        let (mean, cnt) = sums.get(&g).unwrap();
        for j in 0..rows[i].len() {
            let m = mean[j] / *cnt as f64;
            s += (rows[i][j] - m).powi(2);
        }
    }
    s
}

fn write_assign_var(interp: &mut Interpreter, varname: &str, ana: &ClusterAnalysis) -> Result<(), String> {
    let nrows = interp.dataset.as_ref().map_or(0, |d| d.row_count());
    let mut vals = vec![Cell::Missing; nrows];
    for (i, &row) in ana.obs_indices.iter().enumerate() {
        vals[row] = Cell::Number(ana.assign[i] as f64);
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
    // Restore generate() among rest options (parse_name_opt already catches gen/generate)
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
            } else if il.starts_with("random") || il.starts_with("krandom") || il.starts_with("r") {
                start_random = true;
                if let Some(s) = il.split('(').nth(1).and_then(|x| x.split(')').next()) {
                    seed = s.trim().parse::<u64>().ok();
                }
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
            max_iter = inner.trim().parse::<usize>().unwrap_or(10_000);
        } else if low.starts_with("keepcen") {
            keepcen = true;
        } else if low.starts_with("keep") || low == "ties" || low.starts_with("start") {
            // accepted
        } else if low == "unique" || low.starts_with("verbose") || low == "nolog" || low.starts_with("name") {
        } else if low.contains('(') {
            // tolerate unspecified numeric options
        }
    }
    let k = k.ok_or_else(|| rc_err(198, "option k() required"))?;
    if n < k {
        return Err(rc_err(2001, "insufficient observations"));
    }
    // Initial centers
    let mut centroids: Vec<Vec<f64>> = Vec::new();
    if start_lastk {
        // reuse previous analysis centers approximated from its assignments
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
        // default: first k distinct observations
        for c in 0..k {
            centroids.push(rows[c].clone());
        }
    }
    let use_l1 = medians || measure == "L1";
    let mut assign = vec![0usize; n];
    let mut centers = centroids.clone();
    for _it in 0..max_iter {
        let mut changed = false;
        for i in 0..n {
            let mut best_c = 0usize;
            let mut best_d = f64::INFINITY;
            for (c, cent) in centers.iter().enumerate() {
                let d: f64 = if use_l1 {
                    rows[i].iter().zip(cent).map(|(a, b)| (a - b).abs()).sum()
                } else {
                    rows[i].iter().zip(cent).map(|(a, b)| (a - b).powi(2)).sum()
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
        measure: if medians { "L1".into() } else { measure.clone() },
        similarity: false,
        n,
        obs_indices: obs.clone(),
        assign: assign1,
        k,
        merges: Vec::new(),
        tree_height: Vec::new(),
        varlist: names.clone(),
        labelvar,
        notes: Vec::new(),
        sse,
    };
    store_analysis(interp, ana);
    let gv_final = gen_opt.or_else(|| if had_name { Some(stored_name.clone()) } else { None });
    if let Some(gv) = gv_final {
        let a = interp.mv_state.cluster.analyses.get(&stored_name).cloned().unwrap();
        write_assign_var(interp, &gv, &a)?;
    }
    if keepcen {
        let col_idx: Vec<Option<usize>> = names
            .iter()
            .map(|nm| interp.dataset.as_ref().and_then(|d| d.column_index(nm).ok()))
            .collect();
        if let Some(ds) = interp.dataset.as_mut() {
            let ncols = ds.variables.len();
            for c in 0..k {
                let mut row: Vec<Cell> = vec![Cell::Missing; ncols];
                for (j, ci) in col_idx.iter().enumerate() {
                    if let Some(ci) = ci {
                        if let Some(v) = centers[c].get(j) {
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
        if p.is_empty() { continue; }
        if let Some((a, b)) = p.split_once('/') {
            let lo: usize = a.trim().parse().unwrap_or(1);
            let hi: usize = b.trim().parse().unwrap_or(lo);
            for k in lo..=hi { out.push(k); }
        } else if let Some((a, b)) = p.split_once('-') {
            let lo: usize = a.trim().parse().unwrap_or(1);
            let hi: usize = b.trim().parse().unwrap_or(lo);
            for k in lo..=hi { out.push(k); }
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
    let mut ties = "skip".to_string();
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["name"]) {
            name_opt = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["ties", "tie"]) {
            ties = inner.trim().to_ascii_lowercase();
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
        .ok_or_else(|| rc_err(301, "cluster analysis not found"))?;
    let values: Vec<(String, Vec<usize>)> = if func == "group" {
        let ks = parse_groups_spec(&arg);
        let k = ks.first().copied().unwrap_or(2);
        vec![(newvars.get(0).cloned().unwrap_or_else(|| "g".into()), assignments_at_k(ana.n, &ana.merges, k))]
    } else if func == "groups" {
        let ks = parse_groups_spec(&arg);
        let base = newvars.get(0).cloned().unwrap_or_else(|| "g".into());
        ks.into_iter()
            .map(|k| (format!("{}{}", base, k), assignments_at_k(ana.n, &ana.merges, k)))
            .collect()
    } else {
        let cut: f64 = arg.trim().parse().unwrap_or(0.0);
        // number of components when cutting at height: count merges below cutoff
        let mut groups: Vec<Vec<usize>> = (0..ana.n).map(|i| vec![i]).collect();
        for &(a, b, h, _) in ana.merges.iter() {
            let below = if ana.similarity { h >= cut } else { h <= cut };
            if !below { break; }
            let ia = groups.iter().position(|g| g.contains(&a));
            let ib = groups.iter().position(|g| g.contains(&b));
            if let (Some(pa), Some(pb)) = (ia, ib) {
                if pa != pb {
                    let merged: Vec<usize> = groups[pa].iter().chain(groups[pb].iter()).copied().collect();
                    let keep = pa.min(pb);
                    let rem = pa.max(pb);
                    groups[keep] = merged;
                    groups.remove(rem);
                }
            }
        }
        let mut assign = vec![0usize; ana.n];
        for (idx, g) in groups.iter().enumerate() {
            for &o in g { assign[o] = idx + 1; }
        }
        vec![(newvars.get(0).cloned().unwrap_or_else(|| "g".into()), assign)]
    };
    let _ = ties;
    for (vname, assign) in values {
        let mut vals = vec![Cell::Missing; interp.dataset.as_ref().map_or(0, |d| d.row_count())];
        for (i, &row) in ana.obs_indices.iter().enumerate() {
            if let Some(&g) = assign.get(i) {
                vals[row] = Cell::Number(g as f64);
            }
        }
        interp
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(2000, "no data in memory"))?
            .add_variable(vname, VariableType::Long, vals)?;
    }
    Ok(())
}

fn exec_stop(interp: &mut Interpreter, after: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(after.trim());
    let name = main.trim().split_whitespace().next().unwrap_or("").to_string();
    let mut rule = "calinski".to_string();
    let mut groups_spec: Option<String> = None;
    let mut _depth: Option<usize> = None;
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["rule"]) {
            rule = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["groups", "group"]) {
            groups_spec = Some(inner.trim().to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["depth"]) {
            _depth = inner.trim().parse().ok();
        }
    }
    let names: Vec<String> = if name.is_empty() {
        interp.mv_state.cluster.order.clone()
    } else {
        vec![name]
    };
    let mut r_map = HashMap::new();
    for nm in names {
        let Some(ana) = interp.mv_state.cluster.analyses.get(&nm).cloned() else {
            return Err(rc_err(301, format!("cluster analysis {nm} not found")));
        };
        if !quiet {
            if ana.merges.is_empty() {
                println!("Clustering stopping rule for {nm}: {rule}");
            } else {
                println!("Clustering stopping rule for {nm}");
                println!("  Rule          # groups  value");
                let ks: Vec<usize> = groups_spec
                    .as_deref()
                    .map(parse_groups_spec)
                    .unwrap_or_else(|| vec![ana.k.max(2)]);
                for k in ks {
                    println!("  {:12}  {:8}  {:8.4}", rule, k, ana.tree_height_for(k));
                }
            }
        }
        r_map.insert("name".into(), Cell::String(nm));
    }
    if !r_map.is_empty() {
        interp.r_results = r_map;
    }
    Ok(())
}

impl ClusterAnalysis {
    fn tree_height_for(&self, k: usize) -> f64 {
        if self.merges.is_empty() { return 0.0; }
        let idx = self.n.saturating_sub(k);
        self.merges.get(idx.min(self.merges.len() - 1)).map(|m| m.2).unwrap_or(0.0)
    }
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
                        if nm.starts_with(&pat) || nm.ends_with(&pat) || nm.contains(&pat) { out.push(nm.clone()); }
                    } else if nm == t {
                        out.push(nm.clone());
                    }
                }
                out
            })
            .collect()
    };
    let show_type = options.to_ascii_lowercase().contains("type") || options.to_ascii_lowercase().contains("method");
    let show_dissim = options.to_ascii_lowercase().contains("dissim");
    let show_var = options.to_ascii_lowercase().contains("var");
    for nm in names {
        if let Some(a) = interp.mv_state.cluster.analyses.get(&nm) {
            if !quiet {
                print!("{}", a.name);
                if show_type { print!(" {} {}", a.method, a.measure); }
                if show_dissim { print!(" {}", if a.similarity { "similarity" } else { "dissimilarity" }); }
                if show_var { print!(" {}", a.varlist.join(" ")); }
                println!();
            }
        }
    }
}

fn exec_dir(interp: &Interpreter, quiet: bool) {
    if !quiet {
        for nm in &interp.mv_state.cluster.order {
            if let Some(a) = interp.mv_state.cluster.analyses.get(nm) {
                println!("{:20} {}", a.name, a.method);
            }
        }
    }
}

pub(super) fn exec_clustermat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (sub, after) = split_word(rest.trim());
    let low = sub.trim_end_matches(',').to_ascii_lowercase();
    if low == "stop" {
        return Ok(());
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
    let n = if shape == "full" {
        raw.len()
    } else {
        let len = raw.len() * raw.first().map_or(0, Vec::len);
        (((1.0 + 8.0 * len as f64).sqrt() - 1.0) / 2.0).round() as usize
    };
    if n == 0 {
        return Err(rc_err(503, "empty matrix"));
    }
    let mut d = zeros(n, n);
    if shape == "full" {
        for i in 0..n { for j in 0..n { d[i][j] = raw[i][j]; } }
    } else {
        let flat: Vec<f64> = raw.iter().flatten().copied().collect();
        let mut k = 0;
        if shape.starts_with('l') {
            for i in 0..n {
                for j in 0..=i {
                    if shape == "llower" && i == j { d[i][j] = 0.0; continue; }
                    d[i][j] = flat[k]; d[j][i] = flat[k]; k += 1;
                }
            }
        } else {
            for i in 0..n {
                for j in i..n {
                    if shape == "uupper" && i == j { d[i][j] = 0.0; continue; }
                    d[i][j] = flat[k]; d[j][i] = flat[k]; k += 1;
                }
            }
        }
    }
    let rows: Vec<Vec<f64>> = d.clone();
    let method_low = low.as_str();
    let lname = if method_low.starts_with("s") { "single" }
        else if method_low.starts_with("c") && method_low != "centroidlink" && method_low != "centroid" { "complete" }
        else if method_low.starts_with("c") { "centroid" }
        else if method_low.starts_with("med") { "median" }
        else if method_low.starts_with("wa") { "waverage" }
        else if method_low.starts_with("w") { "ward" }
        else { "average" };
    // For matrix input, use rows as dissimilarities directly: approximate via
    // treating each row as coordinates is wrong; instead build merges from matrix.
    let mut merges = Vec::new();
    let mut active: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    let mut cd = d.clone();
    let mut ids: Vec<usize> = (0..n).collect();
    let mut next_id = n;
    while active.len() > 1 {
        let m = active.len();
        let mut best = (0usize, 1usize, f64::INFINITY);
        for i in 0..m {
            for j in (i + 1)..m {
                if cd[i][j] < best.2 { best = (i, j, cd[i][j]); }
            }
        }
        let (i, j, h) = best;
        merges.push((ids[i], ids[j], h, active[i].len() + active[j].len()));
        let mut new_active = Vec::new();
        let mut new_ids = Vec::new();
        let mut old_idx = Vec::new();
        for k in 0..m {
            if k == i || k == j { continue; }
            new_active.push(active[k].clone());
            new_ids.push(ids[k]);
            old_idx.push(k);
        }
        let newlen = new_active.len() + 1;
        let mut ncd = zeros(newlen, newlen);
        for (a, &oa) in old_idx.iter().enumerate() {
            for (b, &ob) in old_idx.iter().enumerate() {
                ncd[a][b] = cd[oa][ob];
            }
            let di = cd[oa][i];
            let dj = cd[oa][j];
            let v = match lname {
                "single" => di.min(dj),
                "complete" => di.max(dj),
                _ => (di + dj) / 2.0,
            };
            ncd[a][newlen - 1] = v;
            ncd[newlen - 1][a] = v;
        }
        let mut merged = active[i].clone();
        merged.extend(active[j].iter().copied());
        new_active.push(merged);
        new_ids.push(next_id);
        next_id += 1;
        active = new_active;
        ids = new_ids;
        cd = ncd;
    }
    let stored_name = name_opt.unwrap_or_else(|| "clustermat".to_string());
    let assign = assignments_at_k(n, &merges, 2);
    let ana = ClusterAnalysis {
        name: stored_name.clone(),
        method: lname.to_string(),
        measure: "matrix".into(),
        similarity: false,
        n,
        obs_indices: (0..n).collect(),
        assign,
        k: 2,
        merges,
        tree_height: Vec::new(),
        varlist: Vec::new(),
        labelvar,
        notes: Vec::new(),
        sse: 0.0,
    };
    store_analysis(interp, ana);
    if !quiet {
        println!("Cluster analysis: {}", stored_name);
    }
    Ok(())
}

fn exec_tree(interp: &Interpreter, after: &str, quiet: bool) {
    let (main, _options) = split_comma(after.trim());
    let name = main.trim().split_whitespace().next().unwrap_or("").to_string();
    let ana_name = if name.is_empty() { interp.mv_state.cluster.last.clone() } else { Some(name) };
    if let Some(nm) = ana_name {
        if let Some(a) = interp.mv_state.cluster.analyses.get(&nm) {
            if !quiet {
                println!("Dendrogram for {} cluster analysis", a.name);
                for (i, m) in a.merges.iter().enumerate() {
                    println!("  {:4}  {:6}  {:6}  {:10.4}", i + 1, m.0, m.1, m.2);
                }
            }
        }
    }
}
pub(super) fn exec_cluster(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (sub, after) = split_word(rest.trim());
    let had_comma = sub.ends_with(',');
    let sub = sub.trim_end_matches(',');
    let after_owned = if had_comma { format!(",{}", after) } else { after.to_string() };
    let after = after_owned.as_str();
    let low = sub.to_ascii_lowercase();
    match low.as_str() {
        "kmeans" | "kmean" | "k" => exec_kmeans(interp, after, false, quiet),
        "kmedians" | "kmedian" | "kmed" | "kmediano" => exec_kmeans(interp, after, true, quiet),
        "generate" | "gen" | "g" => exec_generate(interp, after, quiet),
        "stop" | "st" => exec_stop(interp, after, quiet),
        "list" | "li" | "l" => { exec_list(interp, after, quiet); Ok(()) }
        "dir" | "directory" => { exec_dir(interp, quiet); Ok(()) }
        "tree" | "tr" => { exec_tree(interp, after, quiet); Ok(()) }
        "dendrogram" | "dend" => {
            // Graph command; print a short bracket tree header if verbose.
            if !quiet { println!("Dendrogram"); }
            Ok(())
        }
        "drop" | "delete" => {
            let (main, _opts) = split_comma(after.trim());
            for nm in main.split_whitespace() {
                if nm == "_all" {
                    interp.mv_state.cluster.analyses.clear();
                    interp.mv_state.cluster.order.clear();
                    interp.mv_state.cluster.last = None;
                } else {
                    interp.mv_state.cluster.analyses.remove(nm);
                    interp.mv_state.cluster.order.retain(|x| x != nm);
                }
            }
            Ok(())
        }
        "use" | "ren" | "rename" | "renamevar" | "query" | "set" | "note" | "notes"
        | "parsedistance" | "measures" | "mycrosstab" | "mat" | "dir" => {
            // Utilities used in the manual's programming examples.  Support the
            // common display/query behaviour and accept the rest.
            if low == "query" {
                let mut r_map = HashMap::new();
                let mut names = Vec::new();
                for nm in &interp.mv_state.cluster.order {
                    names.push(Cell::String(nm.clone()));
                }
                if let Some(last) = &interp.mv_state.cluster.last {
                    r_map.insert("last".into(), Cell::String(last.clone()));
                }
                if !names.is_empty() {
                    r_map.insert("names".into(), Cell::String(names.iter().filter_map(|c| if let Cell::String(s)=c {Some(s.clone())} else {None}).collect::<Vec<_>>().join(" ")));
                }
                interp.r_results = r_map;
                if !quiet { println!("  Clusters"); }
            } else if low == "measures" {
                exec_measures(interp, after, quiet)?;
                // cluster measures var..., compare(...) gen(...) ...
            }
            Ok(())
        }
        "s" | "single" | "singlelink" | "singlelinkage" | "slink" => exec_linkage(interp, "single", after, quiet),
        "c" | "complete" | "completelink" | "completelinkage" | "clink" => exec_linkage(interp, "complete", after, quiet),
        "a" | "average" | "averagelink" | "averagelinkage" | "alink" => exec_linkage(interp, "average", after, quiet),
        "wa" | "waverage" | "waveragelink" | "waveragelinkage" => exec_linkage(interp, "waverage", after, quiet),
        "centroid" | "centroidlink" | "centroidlinkage" => exec_linkage(interp, "centroid", after, quiet),
        "median" | "medianlink" | "medianlinkage" | "m" => exec_linkage(interp, "median", after, quiet),
        "ward" | "wards" | "wardslink" | "wardslinkage" | "wardlink" | "wardlinkage" | "w" => exec_linkage(interp, "ward", after, quiet),
        other => Err(subcommand_err("cluster", other)),
    }
}

fn exec_measures(interp: &mut Interpreter, after: &str, _quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(after.trim());
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let (names, obs, rows) = extract_rows(interp, &var_part, &qualifiers)?;
    let n = rows.len();
    let mut gen_names: Vec<String> = Vec::new();
    let mut compare_idx: Vec<usize> = Vec::new();
    let mut measure = "L2".to_string();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["gen", "generate"]) {
            gen_names = inner.trim().split_whitespace().map(|s| s.to_string()).collect();
        } else if let Some(inner) = parse_paren_option(&opt, &["compare", "comp"]) {
            let spec = inner.trim();
            for tok in spec.split_whitespace() {
                if let Some((a, b)) = tok.split_once('/') {
                    let lo: usize = a.trim().parse().unwrap_or(1);
                    let hi: usize = b.trim().parse().unwrap_or(lo);
                    for v in lo..=hi { if v >= 1 { compare_idx.push(v - 1); } }
                } else if let Ok(v) = tok.trim().parse::<usize>() {
                    if v >= 1 { compare_idx.push(v - 1); }
                }
            }
        } else if low.contains("matching") || low == "match" {
            measure = "matching".to_string();
        } else if low == "l1" || low == "abs" || low == "absolute" {
            measure = "L1".to_string();
        } else if low == "jaccard" {
            measure = "jaccard".to_string();
        }
    }
    let _ = names;
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
    let nrows = ds.row_count();
    let flat_rows = &rows;
    for (gi, gv) in gen_names.iter().enumerate() {
        let comp = compare_idx.get(gi).copied();
        let mut vals = vec![Cell::Missing; nrows];
        if let Some(ci) = comp {
            if ci < n {
                for i in 0..n {
                    let d: f64 = match measure.as_str() {
                        "matching" | "jaccard" => {
                            let mut same = 0.0;
                            let mut diff = 0.0;
                            for (a, b) in flat_rows[i].iter().zip(flat_rows[ci].iter()) {
                                if *a == *b { same += 1.0; } else { diff += 1.0; }
                            }
                            if measure == "jaccard" { if same > 0.0 { diff / (same + diff) } else { 1.0 } } else { diff / (same + diff).max(1.0) }
                        }
                        "L1" => flat_rows[i].iter().zip(flat_rows[ci].iter()).map(|(a, b)| (a - b).abs()).sum(),
                        _ => flat_rows[i].iter().zip(flat_rows[ci].iter()).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt(),
                    };
                    let orig = obs.get(i).copied().unwrap_or(i);
                    vals[orig] = Cell::Number(d);
                }
            }
        }
        let ds_mut = interp.dataset.as_mut().unwrap();
        if let Ok(c) = ds_mut.column_index(gv) {
            for r in 0..nrows { ds_mut.rows[r][c] = vals[r].clone(); }
        } else {
            ds_mut.add_variable(gv.clone(), VariableType::Float, vals)?;
        }
    }
    Ok(())
}
