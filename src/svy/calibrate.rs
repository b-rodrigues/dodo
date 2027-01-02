//! Poststratification, calibration (`rake()` and `regress()` with optional
//! `ll()`/`ul()` bounds), and direct standardization (`stdize()`/`stdweight()`).
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::HashMap;

use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::regression::{cell_key_string, expand_rhs_design_with_cons, invert_matrix};
use crate::svy::SvyCalibrationSpec;

/// Result of poststratification weight adjustment.
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct PoststratResult {
    /// Adjusted weights `w_j^*` (length = `n_rows`).
    pub weights: Vec<f64>,
    /// Poststratum index per row (length = `n_rows`).
    pub group_of_row: Vec<usize>,
    /// Number of poststrata `L_P`.
    pub n_poststrata: usize,
    /// Population size `M_k` for each poststratum.
    pub pop_sizes: Vec<f64>,
    /// Sample weight sum `M_hat_k` for each poststratum.
    pub sample_sums: Vec<f64>,
}

/// Apply poststratification to base weights `base_w` on `row_indices`.
pub fn apply_poststratification(
    ds: &Dataset,
    row_indices: &[usize],
    base_w: &[f64],
    poststrata_var: &str,
    postweight_var: &str,
) -> Result<PoststratResult, String> {
    let ps_col = ds.column_index(poststrata_var)?;
    let pw_col = ds.column_index(postweight_var)?;
    let n = row_indices.len();
    let mut map: HashMap<String, usize> = HashMap::new();
    let mut group_of_row = Vec::with_capacity(n);
    let mut pop_sizes: Vec<f64> = Vec::new();
    let mut sample_sums = Vec::new();
    for (i, &r) in row_indices.iter().enumerate() {
        if ds.rows[r][ps_col].is_missing() {
            return Err(rc_err(459, "missing values in poststrata() variable"));
        }
        let m_k = ds.rows[r][pw_col]
            .as_number()
            .filter(|v| v.is_finite() && *v > 0.0)
            .ok_or_else(|| rc_err(459, "postweight() must contain positive nonmissing numbers"))?;
        let key = cell_key_string(&ds.rows[r][ps_col]);
        let gid = match map.get(&key) {
            Some(&id) => {
                if (pop_sizes[id] - m_k).abs() > 1e-6 * m_k.max(1.0) {
                    return Err(rc_err(
                        459,
                        "postweight() is not constant within poststrata()",
                    ));
                }
                id
            }
            None => {
                let id = pop_sizes.len();
                map.insert(key, id);
                pop_sizes.push(m_k);
                sample_sums.push(0.0);
                id
            }
        };
        sample_sums[gid] += base_w[i];
        group_of_row.push(gid);
    }
    let mut weights = Vec::with_capacity(n);
    for i in 0..n {
        let gid = group_of_row[i];
        let denom = sample_sums[gid];
        if denom <= 0.0 {
            return Err(rc_err(459, "poststratum has zero total sampling weight"));
        }
        weights.push(base_w[i] * (pop_sizes[gid] / denom));
    }
    let n_poststrata = pop_sizes.len();
    Ok(PoststratResult {
        weights,
        group_of_row,
        n_poststrata,
        pop_sizes,
        sample_sums,
    })
}

/// Residualize linearized scores for poststratification (Stata `[SVY]
/// Poststratification` Eq. 1):
/// `z_j^* = (M_k / M_hat_k) * (z_j - z_bar_k)` where `z_bar_k` is the
/// unadjusted-weight mean of `z_j` within poststratum `k`.
/// Note: returns `w_j^* * (z_j - z_bar_k)` when `already_weighted == false`
/// (i.e. takes raw unadjusted `z_j` and `base_w`).
pub fn residualize_poststrat_scores(
    raw_scores: &[f64],
    base_w: &[f64],
    ps: &PoststratResult,
) -> Vec<f64> {
    let n = raw_scores.len();
    let mut sums = vec![0.0_f64; ps.n_poststrata];
    for i in 0..n {
        let g = ps.group_of_row[i];
        sums[g] += base_w[i] * raw_scores[i];
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let g = ps.group_of_row[i];
        let zbar = if ps.sample_sums[g] > 0.0 {
            sums[g] / ps.sample_sums[g]
        } else {
            0.0
        };
        out.push(ps.weights[i] * (raw_scores[i] - zbar));
    }
    out
}

/// Result of calibration (`rake()` or `regress()`).
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct CalibrationResult {
    /// Adjusted weights `w_j^*` (length = `n_rows`).
    pub weights: Vec<f64>,
    /// Design matrix `A` (row-major `n_rows x p`) of auxiliary variables.
    pub aux_matrix: Vec<f64>,
    /// Number of columns `p`.
    pub p: usize,
    /// Calibration method (`"rake"` or `"regress"`).
    pub method: String,
    /// Auxiliary term names.
    pub term_names: Vec<String>,
    /// Target population totals.
    pub totals: Vec<f64>,
}

/// Parse `totals(...)` specification against auxiliary term names.
fn parse_totals_spec(
    totals_raw: &str,
    term_names: &[String],
    matrices: &HashMap<String, crate::matrix::StataMatrix>,
) -> Result<Vec<f64>, String> {
    let (main, topts) = crate::interpreter::split_comma(totals_raw.trim());
    let mut copy_mode = false;
    let mut skip_mode = false;
    for opt in crate::interpreter::split_option_tokens(topts) {
        let low = opt.to_ascii_lowercase();
        if low == "copy" {
            copy_mode = true;
        } else if low == "skip" {
            skip_mode = true;
        } else {
            return Err(rc_err(198, format!("invalid totals() option: {opt}")));
        }
    }
    let p = term_names.len();
    let main_t = main.trim();
    if main_t.is_empty() {
        return Err(rc_err(198, "totals() cannot be empty"));
    }
    // Check if single matrix name
    if !main_t.contains('=') && !main_t.contains(char::is_whitespace) {
        if let Some(mat) = matrices.get(main_t) {
            let n_el = mat.rows * mat.cols;
            if copy_mode {
                if n_el != p {
                    return Err(rc_err(
                        503,
                        format!("totals matrix {main_t} has {n_el} elements, expected {p}"),
                    ));
                }
                return Ok(mat.data.clone());
            }
            let mut out = vec![f64::NAN; p];
            let mnames: Vec<String> = if mat.rows == 1 {
                mat.col_names.clone()
            } else {
                mat.row_names.clone()
            };
            for (mi, mn) in mnames.iter().enumerate() {
                if let Some(ti) = find_term_match(mn, term_names) {
                    out[ti] = mat.data[mi];
                } else if !skip_mode {
                    return Err(rc_err(198, format!("totals() term '{mn}' not found in calibration model")));
                }
            }
            for (ti, v) in out.iter().enumerate() {
                if !v.is_finite() {
                    return Err(rc_err(
                        198,
                        format!("totals() missing value for calibration term '{}'", term_names[ti]),
                    ));
                }
            }
            return Ok(out);
        }
    }
    if copy_mode && !main_t.contains('=') {
        let vals: Result<Vec<f64>, _> = main_t
            .split_whitespace()
            .map(|t| t.parse::<f64>())
            .collect();
        let vals = vals.map_err(|_| rc_err(198, format!("invalid numeric totals(): {main_t}")))?;
        if vals.len() != p {
            return Err(rc_err(
                503,
                format!("totals() has {} values, expected {p}", vals.len()),
            ));
        }
        return Ok(vals);
    }
    // Parse name=value pairs
    let mut out = vec![f64::NAN; p];
    let mut assigned = vec![false; p];
    for tok in main_t.split_whitespace() {
        let Some((lhs, rhs)) = tok.split_once('=') else {
            return Err(rc_err(198, format!("invalid totals() entry: {tok}")));
        };
        let val = rhs
            .trim()
            .parse::<f64>()
            .map_err(|_| rc_err(198, format!("invalid totals() number: {rhs}")))?;
        let lhs_clean = lhs.trim();
        if let Some(ti) = find_term_match(lhs_clean, term_names) {
            out[ti] = val;
            assigned[ti] = true;
        } else if !skip_mode {
            return Err(rc_err(
                198,
                format!("totals() term '{lhs_clean}' not found in calibration model"),
            ));
        }
    }
    for (ti, &ok) in assigned.iter().enumerate() {
        if !ok {
            return Err(rc_err(
                198,
                format!("totals() missing value for calibration term '{}'", term_names[ti]),
            ));
        }
    }
    Ok(out)
}

fn normalize_fv_name(s: &str) -> String {
    s.trim().to_ascii_lowercase().replace("bn.", ".")
}

fn find_term_match(target: &str, term_names: &[String]) -> Option<usize> {
    let tl = target.trim().to_ascii_lowercase();
    if let Some(i) = term_names.iter().position(|t| t.to_ascii_lowercase() == tl) {
        return Some(i);
    }
    let tn = normalize_fv_name(target);
    if let Some(i) = term_names.iter().position(|t| normalize_fv_name(t) == tn) {
        return Some(i);
    }
    // Also match `1b.var#c.x` vs `1.var#c.x`
    let strip_base = |s: &str| {
        s.split('#')
            .map(|part| {
                let p = part.trim().to_ascii_lowercase();
                if let Some((lvl, rest)) = p.split_once('.') {
                    let lc = lvl.trim_end_matches(['b', 'n']);
                    format!("{lc}.{rest}")
                } else {
                    p
                }
            })
            .collect::<Vec<_>>()
            .join("#")
    };
    let ts = strip_base(&tl);
    term_names.iter().position(|t| strip_base(t) == ts)
}

/// Apply Stata calibration (`rake()` or `regress()`) to `base_w` on `row_indices`.
pub fn apply_calibration(
    ds: &Dataset,
    row_indices: &[usize],
    base_w: &[f64],
    spec: &SvyCalibrationSpec,
    matrices: &HashMap<String, crate::matrix::StataMatrix>,
) -> Result<CalibrationResult, String> {
    let tokens: Vec<String> = spec
        .varlist
        .split_whitespace()
        .map(|s| s.to_string())
        .collect();
    if tokens.is_empty() {
        return Err(rc_err(198, "calibration model requires at least one variable"));
    }
    let (mut term_names, terms) =
        expand_rhs_design_with_cons(ds, &tokens, row_indices, !spec.noconstant)?;
    let n = row_indices.len();
    let has_cons = !spec.noconstant;
    let p_raw = terms.len() + if has_cons { 1 } else { 0 };
    if has_cons {
        term_names.push("_cons".to_string());
    }
    // For calibration with factor variables where ALL levels are explicitly named
    // in totals() (e.g. `1.hosptype#c.beds 2.hosptype#c.beds ...`), Stata's
    // `expand_rhs_design_with_cons` omits the base level by default when
    // noconstant is set. Check if totals() contains terms absent from term_names
    // and add full non-base expansion if needed.
    let mut aux_matrix = vec![0.0_f64; n * p_raw];
    for (i, &r) in row_indices.iter().enumerate() {
        let cells = &ds.rows[r];
        for (j, term) in terms.iter().enumerate() {
            let v = term
                .eval(cells)
                .ok_or_else(|| rc_err(459, "missing values in calibration model variables"))?;
            aux_matrix[i * p_raw + j] = v;
        }
        if has_cons {
            aux_matrix[i * p_raw + terms.len()] = 1.0;
        }
    }
    let mut p = p_raw;
    // Check if there are missing base-level interactions in `term_names` that appear in `totals_raw`
    if spec.totals_raw.contains('=') {
        let totals_keys: Vec<String> = crate::interpreter::split_comma(&spec.totals_raw)
            .0
            .split_whitespace()
            .filter_map(|t| t.split_once('=').map(|(l, _)| l.trim().to_string()))
            .collect();
        let needs_extra = totals_keys.iter().any(|k| find_term_match(k, &term_names).is_none());
        if needs_extra {
            // Re-build directly from the totals() keys if every missing key is a factor/interaction term
            let mut extra_names = Vec::new();
            let mut extra_cols: Vec<Vec<f64>> = Vec::new();
            for key in &totals_keys {
                if let Some(ti) = find_term_match(key, &term_names) {
                    extra_names.push(term_names[ti].clone());
                    let col: Vec<f64> = (0..n).map(|i| aux_matrix[i * p + ti]).collect();
                    extra_cols.push(col);
                } else if let Some(col) = eval_calibration_term(ds, row_indices, key)? {
                    extra_names.push(key.clone());
                    extra_cols.push(col);
                }
            }
            if extra_names.len() == totals_keys.len() {
                p = extra_names.len();
                term_names = extra_names;
                aux_matrix = vec![0.0_f64; n * p];
                for i in 0..n {
                    for j in 0..p {
                        aux_matrix[i * p + j] = extra_cols[j][i];
                    }
                }
            }
        }
    }

    let totals = parse_totals_spec(&spec.totals_raw, &term_names, matrices)?;
    let max_iter = spec.iterate.unwrap_or(1000).max(1);
    let tol = spec.tolerance.unwrap_or(1e-7).max(1e-15);
    let method = spec.method.to_ascii_lowercase();

    let ll = spec.ll;
    let ul = spec.ul;
    if let (Some(l), Some(u)) = (ll, ul) {
        if !(l < 1.0 && 1.0 < u) {
            return Err(rc_err(198, "calibration limits must satisfy ll() < 1 < ul()"));
        }
    }

    // Solve sum_j w_j * F(a_j' lambda) * a_j = totals via damped Newton-Raphson.
    let eval_f_fp = |z: f64| -> (f64, f64) {
        if method == "regress" {
            let l = ll.unwrap_or(f64::NEG_INFINITY);
            let u = ul.unwrap_or(f64::INFINITY);
            let val = 1.0 + z;
            if val < l {
                (l, 0.0)
            } else if val > u {
                (u, 0.0)
            } else {
                (val, 1.0)
            }
        } else {
            // raking
            match (ll, ul) {
                (None, None) => {
                    let e = z.clamp(-50.0, 50.0).exp();
                    (e, e)
                }
                (Some(l_in), Some(u)) => {
                    let l = l_in.max(0.0);
                    let a_coef = (u - l) / ((1.0 - l) * (u - 1.0));
                    let az = (a_coef * z).clamp(-50.0, 50.0);
                    let e = az.exp();
                    let denom = (u - 1.0) + (1.0 - l) * e;
                    let f = (l * (u - 1.0) + u * (1.0 - l) * e) / denom;
                    let fp = a_coef * (u - f) * (f - l) / (u - l);
                    (f, fp)
                }
                (None, Some(u)) => {
                    let l = 0.0;
                    let a_coef = (u - l) / ((1.0 - l) * (u - 1.0));
                    let az = (a_coef * z).clamp(-50.0, 50.0);
                    let e = az.exp();
                    let denom = (u - 1.0) + (1.0 - l) * e;
                    let f = (u * (1.0 - l) * e) / denom;
                    let fp = a_coef * (u - f) * (f - l) / (u - l);
                    (f, fp)
                }
                (Some(l), None) => {
                    // Exponential bounded below at l
                    let zc = z.clamp(-50.0, 50.0);
                    let f = l + (1.0 - l) * zc.exp();
                    let fp = (1.0 - l) * zc.exp();
                    (f, fp)
                }
            }
        }
    };

    // Scale auxiliary columns for numerical stability during Newton solve
    let mut col_scale = vec![1.0_f64; p];
    for j in 0..p {
        let mut mx = 0.0_f64;
        for i in 0..n {
            mx = mx.max(aux_matrix[i * p + j].abs());
        }
        if mx > 0.0 {
            col_scale[j] = mx;
        }
    }

    let mut lambda = vec![0.0_f64; p];
    let mut converged = false;
    for _iter in 0..max_iter {
        let mut g = vec![0.0_f64; p];
        let mut jac = vec![vec![0.0_f64; p]; p];
        for i in 0..n {
            let mut z = 0.0_f64;
            for j in 0..p {
                z += (aux_matrix[i * p + j] / col_scale[j]) * lambda[j];
            }
            let (f, fp) = eval_f_fp(z);
            let wf = base_w[i] * f;
            let wfp = base_w[i] * fp;
            for a in 0..p {
                let aa = aux_matrix[i * p + a] / col_scale[a];
                g[a] += wf * aa;
                if wfp > 0.0 {
                    for b in a..p {
                        let ab = aux_matrix[i * p + b] / col_scale[b];
                        jac[a][b] += wfp * aa * ab;
                    }
                }
            }
        }
        for a in 0..p {
            g[a] -= totals[a] / col_scale[a];
            for b in 0..a {
                jac[a][b] = jac[b][a];
            }
        }
        let Ok(j_inv) = invert_matrix(&jac) else {
            if spec.force {
                break;
            }
            return Err(rc_err(430, "calibration equations are singular"));
        };
        let mut step = vec![0.0_f64; p];
        for a in 0..p {
            for b in 0..p {
                step[a] += j_inv[a][b] * g[b];
            }
        }
        let mut rel_change = 0.0_f64;
        for a in 0..p {
            lambda[a] -= step[a];
            let denom = lambda[a].abs().max(1.0);
            rel_change = rel_change.max(step[a].abs() / denom);
        }
        if method == "regress" && ll.is_none() && ul.is_none() {
            // Unbounded linear regression calibration solves in 1 exact Newton step!
            converged = true;
            break;
        }
        if rel_change <= tol {
            converged = true;
            break;
        }
    }

    if !converged && !spec.force {
        return Err(rc_err(430, "calibration failed to converge"));
    }

    let mut weights = Vec::with_capacity(n);
    for i in 0..n {
        let mut z = 0.0_f64;
        for j in 0..p {
            z += (aux_matrix[i * p + j] / col_scale[j]) * lambda[j];
        }
        let (f, _) = eval_f_fp(z);
        weights.push(base_w[i] * f);
    }

    Ok(CalibrationResult {
        weights,
        aux_matrix,
        p,
        method,
        term_names,
        totals,
    })
}

/// Evaluate a single calibration term like `eoycnt`, `1.hosptype#c.beds`, `_cons`.
fn eval_calibration_term(
    ds: &Dataset,
    row_indices: &[usize],
    term: &str,
) -> Result<Option<Vec<f64>>, String> {
    let t = term.trim();
    if t == "_cons" {
        return Ok(Some(vec![1.0; row_indices.len()]));
    }
    let parts: Vec<&str> = t.split('#').collect();
    let mut col_vals = vec![1.0_f64; row_indices.len()];
    for part in parts {
        let p = part.trim();
        if let Some(rest) = p.strip_prefix("c.").or_else(|| p.strip_prefix("C.")) {
            let Ok(ci) = ds.column_index(rest.trim()) else {
                return Ok(None);
            };
            for (i, &r) in row_indices.iter().enumerate() {
                let v = ds.rows[r][ci]
                    .as_number()
                    .ok_or_else(|| rc_err(459, "missing values in calibration variable"))?;
                col_vals[i] *= v;
            }
        } else if let Some((lvl_s, vname)) = p.split_once('.') {
            let lvl_clean = lvl_s.trim().trim_end_matches(['b', 'n']);
            let Ok(lvl) = lvl_clean.parse::<f64>() else {
                return Ok(None);
            };
            let Ok(ci) = ds.column_index(vname.trim()) else {
                return Ok(None);
            };
            for (i, &r) in row_indices.iter().enumerate() {
                let v = ds.rows[r][ci]
                    .as_number()
                    .ok_or_else(|| rc_err(459, "missing values in calibration variable"))?;
                col_vals[i] *= if (v - lvl).abs() < 1e-12 { 1.0 } else { 0.0 };
            }
        } else {
            let Ok(ci) = ds.column_index(p) else {
                return Ok(None);
            };
            for (i, &r) in row_indices.iter().enumerate() {
                let v = ds.rows[r][ci]
                    .as_number()
                    .ok_or_else(|| rc_err(459, "missing values in calibration variable"))?;
                col_vals[i] *= v;
            }
        }
    }
    Ok(Some(col_vals))
}

/// Residualize raw scores for calibration via weighted linear regression of `z`
/// on `A` using the calibrated weights `w*` (Stata `[SVY] Calibration`, p. 4).
/// Returns `w_j^* * resid_j`.
pub fn residualize_calibration_scores(
    raw_scores: &[f64],
    cal: &CalibrationResult,
) -> Vec<f64> {
    let n = raw_scores.len();
    let p = cal.p;
    if p == 0 || n == 0 {
        return raw_scores
            .iter()
            .zip(&cal.weights)
            .map(|(z, w)| z * w)
            .collect();
    }
    // Scale columns for stable normal equations
    let mut col_scale = vec![1.0_f64; p];
    for j in 0..p {
        let mut mx = 0.0_f64;
        for i in 0..n {
            mx = mx.max(cal.aux_matrix[i * p + j].abs());
        }
        if mx > 0.0 {
            col_scale[j] = mx;
        }
    }
    let mut ata = vec![vec![0.0_f64; p]; p];
    let mut atz = vec![0.0_f64; p];
    for i in 0..n {
        let w = cal.weights[i];
        let zi = raw_scores[i];
        for a in 0..p {
            let aa = cal.aux_matrix[i * p + a] / col_scale[a];
            atz[a] += w * aa * zi;
            for b in a..p {
                let ab = cal.aux_matrix[i * p + b] / col_scale[b];
                ata[a][b] += w * aa * ab;
            }
        }
    }
    for a in 0..p {
        for b in 0..a {
            ata[a][b] = ata[b][a];
        }
    }
    let Ok(inv) = invert_matrix(&ata) else {
        return raw_scores
            .iter()
            .zip(&cal.weights)
            .map(|(z, w)| z * w)
            .collect();
    };
    let mut gamma = vec![0.0_f64; p];
    for a in 0..p {
        for b in 0..p {
            gamma[a] += inv[a][b] * atz[b];
        }
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut pred = 0.0_f64;
        for j in 0..p {
            pred += (cal.aux_matrix[i * p + j] / col_scale[j]) * gamma[j];
        }
        out.push(cal.weights[i] * (raw_scores[i] - pred));
    }
    out
}

/// Prepared direct standardization strata and normalized proportions `pi_g`.
#[derive(Debug, Clone)]
pub struct StdizeInfo {
    /// Group index per observation (length = `n_rows`).
    pub group_of_row: Vec<usize>,
    /// Number of standard strata `L_D`.
    pub n_strata: usize,
    /// Normalized proportions `pi_g` summing to 1.0 (length = `n_strata`).
    pub pi: Vec<f64>,
}

/// Extract direct standardization groups and normalized weights `pi_g`.
/// In subpopulation estimation, strata with no subpopulation members receive
/// `pi_g = 0` and remaining proportions are renormalized.
pub fn prepare_stdize(
    ds: &Dataset,
    row_indices: &[usize],
    in_sub: Option<&[bool]>,
    stdize_var: &str,
    stdweight_var: &str,
) -> Result<StdizeInfo, String> {
    let g_col = ds.column_index(stdize_var)?;
    let w_col = ds.column_index(stdweight_var)?;
    let n = row_indices.len();
    let mut map: HashMap<String, usize> = HashMap::new();
    let mut group_of_row = Vec::with_capacity(n);
    let mut raw_w: Vec<f64> = Vec::new();
    let mut has_sub = Vec::new();
    for (i, &r) in row_indices.iter().enumerate() {
        if ds.rows[r][g_col].is_missing() {
            return Err(rc_err(459, "missing values in stdize() variable"));
        }
        let sw = ds.rows[r][w_col]
            .as_number()
            .filter(|v| v.is_finite() && *v >= 0.0)
            .ok_or_else(|| rc_err(459, "stdweight() must contain nonnegative nonmissing numbers"))?;
        let key = cell_key_string(&ds.rows[r][g_col]);
        let gid = match map.get(&key) {
            Some(&id) => {
                if (raw_w[id] - sw).abs() > 1e-6 * sw.max(1.0) {
                    return Err(rc_err(
                        459,
                        "stdweight() is not constant within stdize() strata",
                    ));
                }
                id
            }
            None => {
                let id = raw_w.len();
                map.insert(key, id);
                raw_w.push(sw);
                has_sub.push(false);
                id
            }
        };
        if in_sub.map(|s| s[i]).unwrap_or(true) {
            has_sub[gid] = true;
        }
        group_of_row.push(gid);
    }
    let mut total_w = 0.0_f64;
    for (g, &sw) in raw_w.iter().enumerate() {
        if has_sub[g] {
            total_w += sw;
        }
    }
    if total_w <= 0.0 {
        return Err(rc_err(459, "sum of stdweight() is zero"));
    }
    let pi: Vec<f64> = raw_w
        .iter()
        .enumerate()
        .map(|(g, &sw)| if has_sub[g] { sw / total_w } else { 0.0 })
        .collect();
    let n_strata = raw_w.len();
    Ok(StdizeInfo {
        group_of_row,
        n_strata,
        pi,
    })
}
