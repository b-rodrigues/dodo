#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity)]
//! Stata `[MV]` multivariate statistics command adapters.
//!
//! Each command parses Stata syntax, delegates the numerical work to
//! `crate::mv`, prints a Stata-like report, and stores `r()`/`e()` results.

use super::*;
use crate::output::{print, println};
use crate::mv::*;
use crate::matrix::StataMatrix;

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub(super) struct MvState {
    #[serde(default)]
    pub(super) last_factor_fit: Option<super::mv_factor::FactorFit>,
    #[serde(default)]
    pub(super) last_pca: Option<super::mv_models::PcaFit>,
    #[serde(default)]
    pub(super) last_canon: Option<super::mv_models::CanonFit>,
    #[serde(default)]
    pub(super) last_manova: Option<super::mv_models::ManovaFit>,
    #[serde(default)]
    pub(super) last_procrustes: Option<super::mv_models::ProcrustesFit>,
    #[serde(default)]
    pub(super) cluster: super::mv_cluster::ClusterStore,
    #[serde(default)]
    pub(super) last_ca: Option<super::mv_ca::CaFit>,
    #[serde(default)]
    pub(super) last_mca: Option<super::mv_ca::McaFit>,
    #[serde(default)]
    pub(super) last_mds: Option<super::mv_mds::MdsFit>,
    #[serde(default)]
    pub(super) last_discrim: Option<super::mv_discrim::DiscrimFit>,
}

impl MvState {
    pub(super) fn is_empty(&self) -> bool {
        self.last_factor_fit.is_none()
            && self.last_pca.is_none()
            && self.last_canon.is_none()
            && self.last_manova.is_none()
            && self.last_procrustes.is_none()
            && self.cluster.analyses.is_empty()
            && self.last_ca.is_none()
            && self.last_mca.is_none()
            && self.last_mds.is_none()
            && self.last_discrim.is_none()
    }
}

/// TOML-safe serde for `Vec<Option<usize>>`: encodes `None` as `-1` and `Some(v)` as `v as i64`,
/// since TOML arrays do not support `null` elements.
pub(super) mod opt_usize_vec_serde {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    pub fn serialize<S: Serializer>(v: &[Option<usize>], s: S) -> Result<S::Ok, S::Error> {
        let encoded: Vec<i64> = v.iter().map(|o| o.map_or(-1, |x| x as i64)).collect();
        encoded.serialize(s)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Option<usize>>, D::Error> {
        let raw = Vec::<i64>::deserialize(d)?;
        Ok(raw
            .into_iter()
            .map(|x| if x < 0 { None } else { Some(x as usize) })
            .collect())
    }
}

// ---------------------------------------------------------------------------
// Shared data extraction helpers
// ---------------------------------------------------------------------------

pub(super) fn numeric_columns(
    interp: &Interpreter,
    var_part: &str,
    qualifiers: &Qualifiers,
) -> Result<(Vec<String>, Vec<Vec<Option<f64>>>, Vec<bool>, Vec<usize>), String> {
    let ds = interp
        .dataset
        .as_ref()
        .ok_or_else(|| "no data in memory".to_string())?;
    let cols = expand_varlist_columns(ds, var_part.trim())?;
    if cols.is_empty() {
        return Err("varlist required".to_string());
    }
    let mask = interp.selected_mask(ds, qualifiers)?;
    let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let mut data = Vec::with_capacity(cols.len());
    for &c in &cols {
        let col: Vec<Option<f64>> = ds.rows.iter().map(|r| r[c].as_number()).collect();
        data.push(col);
    }
    Ok((names, data, mask, cols))
}

/// Complete-case numeric matrix for the selected rows. Returns variable names,
/// rows, a used-row mask (selected AND complete), and original row indices.
pub(super) fn complete_matrix(
    interp: &Interpreter,
    var_part: &str,
    qualifiers: &Qualifiers,
) -> Result<(Vec<String>, Vec<Vec<f64>>, Vec<bool>, Vec<usize>), String> {
    let (names, cols, mask, _) = numeric_columns(interp, var_part, qualifiers)?;
    let nrows = mask.len();
    let mut rows = Vec::new();
    let mut used = vec![false; nrows];
    let mut first_seen = Vec::new();
    for r in 0..nrows {
        if !mask[r] {
            continue;
        }
        let mut row = Vec::with_capacity(cols.len());
        let mut ok = true;
        for col in &cols {
            match col[r] {
                Some(v) => row.push(v),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            used[r] = true;
            first_seen.push(r);
            rows.push(row);
        }
    }
    Ok((names, rows, used, first_seen))
}

pub(super) fn stata_to_mat(m: &StataMatrix) -> Mat {
    (0..m.rows)
        .map(|r| (0..m.cols).map(|c| m.get(r, c)).collect())
        .collect()
}

pub(super) fn put_variable(
    interp: &mut Interpreter,
    name: &str,
    vtype: VariableType,
    vals: Vec<Cell>,
) -> Result<(), String> {
    let ds = interp
        .dataset
        .as_mut()
        .ok_or_else(|| "no data in memory".to_string())?;
    if let Ok(c) = ds.column_index(name) {
        ds.variables[c].storage_type = vtype;
        for (r, v) in vals.into_iter().enumerate() {
            ds.rows[r][c] = v;
        }
        Ok(())
    } else {
        ds.add_variable(name.to_string(), vtype, vals)
    }
}

pub(super) fn parse_matrix_arg(interp: &Interpreter, inner: &str) -> Result<Mat, String> {
    let name = strip_quotes(inner.trim());
    let sm = interp
        .eval_matrix_expr(name)
        .map_err(|e| format!("matrix {name} not found: {e}"))?;
    Ok(stata_to_mat(&sm))
}

fn corr_between(
    a: &[Option<f64>],
    b: &[f64],
    valid: &[bool],
) -> Option<f64> {
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for r in 0..a.len() {
        if !valid[r] {
            continue;
        }
        if let Some(x) = a[r] {
            xs.push(x);
            ys.push(b[r]);
        }
    }
    if xs.len() < 2 {
        return None;
    }
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for i in 0..xs.len() {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    if sxx > 0.0 && syy > 0.0 {
        Some(sxy / (sxx * syy).sqrt())
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// alpha
// ---------------------------------------------------------------------------

impl Interpreter {
    pub(super) fn exec_alpha_mv(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut std_items = false;
        let mut asis = false;
        let mut casewise = false;
        let mut detail = false;
        let mut item = false;
        let mut label = false;
        let mut gen_var: Option<String> = None;
        let mut reverse_names: Vec<String> = Vec::new();
        let mut min_obs: Option<usize> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "std" || low == "s" {
                std_items = true;
            } else if low == "asis" {
                asis = true;
            } else if low == "casewise" || low == "c" {
                casewise = true;
            } else if low == "item" || low == "i" {
                item = true;
            } else if low == "detail" || low == "d" {
                detail = true;
            } else if low == "label" || low == "l" {
                label = true;
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["generate", "generat", "genera", "gener", "gene", "gen", "ge", "g"],
            ) {
                gen_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["reverse", "rev", "re", "r"]) {
                reverse_names = split_names(inner.trim());
            } else if let Some(inner) = parse_paren_option(&opt, &["min", "mi", "m"]) {
                let mv = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid min() option: {inner}")))?;
                if mv == 0 {
                    return Err(rc_err(198, "min() must be a positive integer"));
                }
                min_obs = Some(mv);
            } else {
                return Err(format!("alpha option is not implemented: {opt}"));
            }
        }
        let (names, cols_data, mask, col_indices) = {
            let (n, d, m, c) = numeric_columns(self, &var_part, &qualifiers)?;
            (n, d, m, c)
        };
        let k = names.len();
        if k < 2 {
            return Err(rc_err(102, "alpha requires at least 2 variables"));
        }
        let labels: Vec<String> = {
            let ds = self.dataset.as_ref().unwrap();
            col_indices
                .iter()
                .map(|&c| ds.variables[c].label.clone())
                .collect()
        };
        let n_rows = mask.len();
        let min_needed = if casewise { k } else { min_obs.unwrap_or(1) };
        let mut valid = vec![false; n_rows];
        for r in 0..n_rows {
            if !mask[r] {
                continue;
            }
            let cnt = cols_data.iter().filter(|d| d[r].is_some()).count();
            valid[r] = cnt >= min_needed;
        }
        let mut n_i = vec![0usize; k];
        let mut mean = vec![0.0; k];
        for r in 0..n_rows {
            if !valid[r] {
                continue;
            }
            for j in 0..k {
                if let Some(v) = cols_data[j][r] {
                    n_i[j] += 1;
                    mean[j] += v;
                }
            }
        }
        for j in 0..k {
            if n_i[j] > 0 {
                mean[j] /= n_i[j] as f64;
            }
        }
        let mut var = vec![0.0; k];
        for r in 0..n_rows {
            if !valid[r] {
                continue;
            }
            for j in 0..k {
                if let Some(v) = cols_data[j][r] {
                    var[j] += (v - mean[j]).powi(2);
                }
            }
        }
        for j in 0..k {
            var[j] = if n_i[j] > 1 {
                var[j] / ((n_i[j] - 1) as f64)
            } else {
                0.0
            };
        }
        let mut cov = zeros(k, k);
        let mut corr = zeros(k, k);
        let mut n_ij = zeros(k, k);
        for i in 0..k {
            n_ij[i][i] = n_i[i] as f64;
            cov[i][i] = var[i];
            corr[i][i] = 1.0;
            for j in 0..i {
                let mut xs = Vec::new();
                let mut ys = Vec::new();
                for r in 0..n_rows {
                    if !valid[r] {
                        continue;
                    }
                    if let (Some(x), Some(y)) = (cols_data[i][r], cols_data[j][r]) {
                        xs.push(x);
                        ys.push(y);
                    }
                }
                let m = xs.len();
                n_ij[i][j] = m as f64;
                n_ij[j][i] = m as f64;
                if m > 1 {
                    let mx = xs.iter().sum::<f64>() / m as f64;
                    let my = ys.iter().sum::<f64>() / m as f64;
                    let mut cxy = 0.0;
                    let mut sxx = 0.0;
                    let mut syy = 0.0;
                    for t in 0..m {
                        let dx = xs[t] - mx;
                        let dy = ys[t] - my;
                        cxy += dx * dy;
                        sxx += dx * dx;
                        syy += dy * dy;
                    }
                    let cv = cxy / ((m - 1) as f64);
                    cov[i][j] = cv;
                    cov[j][i] = cv;
                    let cr = if sxx > 0.0 && syy > 0.0 {
                        cxy / (sxx * syy).sqrt()
                    } else {
                        0.0
                    };
                    corr[i][j] = cr;
                    corr[j][i] = cr;
                }
            }
        }
        // Empirical sign determination from the leading principal factor.
        let mut signs = vec![1.0; k];
        if !asis {
            let smc = smc_from_corr(&corr);
            let mut red = corr.clone();
            for (i, row) in red.iter_mut().enumerate() {
                row[i] = smc[i];
            }
            let (evals, evecs) = eigen_symmetric(&red);
            let mut v = evecs;
            canonicalize_eigenvectors(&mut v);
            let l: Vec<f64> = if evals[0].abs() > 1e-12 {
                (0..k).map(|i| v[i][0] * evals[0].max(0.0).sqrt()).collect()
            } else {
                let (_, ev) = eigen_symmetric(&corr);
                (0..k).map(|i| ev[i][0]).collect()
            };
            for j in 0..k {
                let corr_sum: f64 = (0..k).map(|i| corr[j][i] * l[i]).sum();
                if corr_sum < 0.0 {
                    signs[j] = -1.0;
                }
            }
        }
        for j in 0..k {
            if reverse_names.iter().any(|r| r.eq_ignore_ascii_case(&names[j])) {
                signs[j] = -signs[j];
            }
        }
        let avg_for_subset = |idx: &[usize]| -> (f64, f64, f64) {
            let mut sum_r = 0.0;
            let mut sum_c = 0.0;
            let mut sum_n = 0.0;
            let mut sum_var = 0.0;
            let mut sum_n_ii = 0.0;
            for a in 0..idx.len() {
                let i = idx[a];
                sum_var += n_ij[i][i] * cov[i][i];
                sum_n_ii += n_ij[i][i];
                for b in 0..a {
                    let j = idx[b];
                    let w = n_ij[i][j] * signs[i] * signs[j];
                    sum_r += w * corr[i][j];
                    sum_c += w * cov[i][j];
                    sum_n += n_ij[i][j];
                }
            }
            let rbar = if sum_n > 0.0 { sum_r / sum_n } else { 0.0 };
            let cbar = if sum_n > 0.0 { sum_c / sum_n } else { 0.0 };
            let vbar = if sum_n_ii > 0.0 { sum_var / sum_n_ii } else { 0.0 };
            (rbar, cbar, vbar)
        };
        let all_idx: Vec<usize> = (0..k).collect();
        let (rbar, cbar, vbar) = avg_for_subset(&all_idx);
        let (avg, alpha_val) = if std_items {
            let a = (k as f64) * rbar / (1.0 + ((k - 1) as f64) * rbar);
            (rbar, a)
        } else {
            let a = (k as f64) * cbar / (vbar + ((k - 1) as f64) * cbar);
            (cbar, a)
        };
        // Build the generated scale once (average of signed standardized or raw items).
        let mut scale_all = vec![0.0; n_rows];
        let mut scale_valid = vec![false; n_rows];
        for r in 0..n_rows {
            if !valid[r] {
                continue;
            }
            let mut s = 0.0;
            let mut cnt = 0usize;
            for j in 0..k {
                if let Some(v) = cols_data[j][r] {
                    let val = if std_items && var[j] > 0.0 {
                        signs[j] * (v - mean[j]) / var[j].sqrt()
                    } else {
                        signs[j] * v
                    };
                    s += val;
                    cnt += 1;
                }
            }
            if cnt >= min_needed && cnt > 0 {
                scale_all[r] = s / cnt as f64;
                scale_valid[r] = true;
            }
        }
        let item_test: Vec<f64> = (0..k)
            .map(|j| {
                let signed_col: Vec<Option<f64>> =
                    cols_data[j].iter().map(|v| v.map(|x| signs[j] * x)).collect();
                corr_between(&signed_col, &scale_all, &scale_valid).unwrap_or(f64::NAN)
            })
            .collect();
        let mut item_rest = vec![f64::NAN; k];
        let mut avg_item = vec![f64::NAN; k];
        let mut alpha_item = vec![f64::NAN; k];
        for j in 0..k {
            let others: Vec<usize> = (0..k).filter(|&x| x != j).collect();
            let (rb_j, cb_j, vb_j) = avg_for_subset(&others);
            if others.len() >= 2 {
                if std_items {
                    avg_item[j] = rb_j;
                    alpha_item[j] = (others.len() as f64) * rb_j
                        / (1.0 + ((others.len() - 1) as f64) * rb_j);
                } else {
                    avg_item[j] = cb_j;
                    alpha_item[j] = (others.len() as f64) * cb_j
                        / (vb_j + ((others.len() - 1) as f64) * cb_j);
                }
            }
            // Item-rest scale excluding item j
            let mut rest_scale = vec![0.0; n_rows];
            let mut rest_valid = vec![false; n_rows];
            for r in 0..n_rows {
                if !valid[r] {
                    continue;
                }
                let mut s = 0.0;
                let mut cnt = 0usize;
                for &o in &others {
                    if let Some(v) = cols_data[o][r] {
                        let val = if std_items && var[o] > 0.0 {
                            signs[o] * (v - mean[o]) / var[o].sqrt()
                        } else {
                            signs[o] * v
                        };
                        s += val;
                        cnt += 1;
                    }
                }
                if cnt > 0 {
                    rest_scale[r] = s / cnt as f64;
                    rest_valid[r] = true;
                }
            }
            let signed_col: Vec<Option<f64>> =
                cols_data[j].iter().map(|v| v.map(|x| signs[j] * x)).collect();
            item_rest[j] =
                corr_between(&signed_col, &rest_scale, &rest_valid).unwrap_or(f64::NAN);
        }
        if let Some(ref gname) = gen_var {
            let vals: Vec<Cell> = (0..n_rows)
                .map(|r| {
                    if scale_valid[r] {
                        Cell::Number(scale_all[r])
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            put_variable(self, gname, VariableType::Float, vals)?;
        }
        // Print output
        if !quiet {
            println!(
                "Test scale = mean({})",
                if std_items {
                    "standardized items"
                } else {
                    "unstandardized items"
                }
            );
            if !asis {
                let rev: Vec<&String> =
                    (0..k).filter(|&j| signs[j] < 0.0).map(|j| &names[j]).collect();
                if !rev.is_empty() {
                    println!(
                        "Reversed item{}: {}",
                        if rev.len() == 1 { "" } else { "s" },
                        rev.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(" ")
                    );
                }
            }
            if item && k > 2 {
                if label {
                    println!();
                    println!("Items            S   it-cor    ir-cor     ii-cor   alpha     Label");
                    println!();
                    for j in 0..k {
                        println!(
                            "{:<14} {:>2}   {:>6.3}   {:>7.3}   {:>7.3}   {:>5.3}     {}",
                            names[j],
                            if signs[j] < 0.0 { "-" } else { "+" },
                            item_test[j],
                            item_rest[j],
                            avg_item[j],
                            alpha_item[j],
                            labels[j]
                        );
                    }
                    println!();
                    println!(
                        "Test scale                                  {:.3}   {:.3}     mean({})",
                        avg,
                        alpha_val,
                        if std_items {
                            "standardized items"
                        } else {
                            "unstandardized items"
                        }
                    );
                } else {
                    println!(
                        "{:>12} {:>7} {:>5} {:>14} {:>14} {:>14} {:>8}",
                        "Item", "Obs", "Sign", "Item-test", "Item-rest", "interitem", "alpha"
                    );
                    println!(
                        "{:>12} {:>7} {:>5} {:>14} {:>14} {:>14} {:>8}",
                        "",
                        "",
                        "",
                        "correlation",
                        "correlation",
                        if std_items { "correlation" } else { "covariance" },
                        ""
                    );
                    println!();
                    for j in 0..k {
                        println!(
                            "{:>12} {:>7} {:>5} {:>14.4} {:>14.4} {:>14.4} {:>8.4}",
                            names[j],
                            n_i[j],
                            if signs[j] < 0.0 { "-" } else { "+" },
                            item_test[j],
                            item_rest[j],
                            avg_item[j],
                            alpha_item[j]
                        );
                    }
                    println!();
                    println!(
                        "{:>12} {:>7} {:>5} {:>14} {:>14} {:>14.4} {:>8.4}",
                        "Test scale", "", "", "", "", avg, alpha_val
                    );
                }
            } else {
                println!(
                    "Average interitem {}: {:.4}",
                    if std_items { "correlation" } else { "covariance" },
                    avg
                );
                println!("Number of items in the scale: {k}");
                println!("Scale reliability coefficient: {alpha_val:.4}");
            }
            if detail {
                let mat_vals = if std_items { &corr } else { &cov };
                let title = if std_items {
                    "Interitem correlations (reverse applied)"
                } else {
                    "Interitem covariances (reverse applied)"
                };
                println!("\n{title}");
                println!("{:>14}", "");
                for j in 0..k {
                    print!("{:>14}", names[j]);
                }
                println!();
                for i in 0..k {
                    print!("{:>14}", names[i]);
                    for j in 0..=i {
                        print!(
                            "{:>12.4}",
                            signs[i] * signs[j] * mat_vals[i][j]
                        );
                    }
                    println!();
                }
            }
        }
        // Stored results
        let mut r_map = HashMap::new();
        r_map.insert("alpha".to_string(), Cell::Number(alpha_val));
        r_map.insert("k".to_string(), Cell::Number(k as f64));
        r_map.insert(
            "N".to_string(),
            Cell::Number(valid.iter().filter(|&&b| b).count() as f64),
        );
        if std_items {
            r_map.insert("r".to_string(), Cell::Number(avg));
            r_map.insert("rho".to_string(), Cell::Number(avg));
        } else {
            r_map.insert("cov".to_string(), Cell::Number(avg));
        }
        self.r_results = r_map;
        self.r_matrices.clear();
        let set_row = |m: &mut HashMap<String, StataMatrix>, name: &str, vals: &[f64]| {
            let sm = StataMatrix::new(1, vals.len(), vals.to_vec());
            m.insert(name.to_string(), sm);
        };
        set_row(&mut self.r_matrices, "Alpha", &alpha_item);
        set_row(&mut self.r_matrices, "ItemTestCorr", &item_test);
        set_row(&mut self.r_matrices, "ItemRestCorr", &item_rest);
        set_row(&mut self.r_matrices, "MeanInterItemCov", &[cbar]);
        set_row(&mut self.r_matrices, "MeanInterItemCorr", &[rbar]);
        Ok(())
    }

    // -----------------------------------------------------------------------
    // hotelling
    // -----------------------------------------------------------------------

    pub(super) fn exec_hotelling(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut notable = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("notable") || opt.eq_ignore_ascii_case("not") {
                notable = true;
            } else if opt.eq_ignore_ascii_case("collect") {
                // accepted
            } else {
                return Err(format!("hotelling option is not implemented: {opt}"));
            }
        }
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let (names, data, mask, _) = numeric_columns(self, &var_part, &qualifiers)?;
        let k = names.len();
        if let Some(ref byname) = by_var {
            // Two-group test
            let (by_col, group_rows, group_keys) = {
                let ds = self.dataset.as_ref().unwrap();
                let bc = ds.column_index(byname)?;
                let mut keys = Vec::new();
                let mut groups: Vec<Vec<usize>> = Vec::new();
                let mut map: HashMap<String, usize> = HashMap::new();
                for r in 0..mask.len() {
                    if !mask[r] || !(0..k).all(|j| data[j][r].is_some()) {
                        continue;
                    }
                    let key = match &ds.rows[r][bc] {
                        Cell::Missing | Cell::ExtendedMissing(_) => continue,
                        cell => crate::regression::cell_key_string(cell),
                    };
                    if let Some(&gi) = map.get(&key) {
                        groups[gi].push(r);
                    } else {
                        let gi = keys.len();
                        map.insert(key.clone(), gi);
                        keys.push(key);
                        groups.push(vec![r]);
                    }
                }
                (bc, groups, keys)
            };
            let _ = by_col;
            if group_rows.len() != 2 {
                return Err(rc_err(420, "hotelling by() requires exactly 2 groups"));
            }
            let mut stats = Vec::new();
            for g in &group_rows {
                let n = g.len();
                if n == 0 {
                    return Err(rc_err(2000, "no observations in group"));
                }
                let mut means = vec![0.0; k];
                for &r in g {
                    for j in 0..k {
                        means[j] += data[j][r].unwrap();
                    }
                }
                for m in &mut means {
                    *m /= n as f64;
                }
                let mut sds = vec![0.0; k];
                let mut mins = vec![f64::INFINITY; k];
                let mut maxs = vec![f64::NEG_INFINITY; k];
                for &r in g {
                    for j in 0..k {
                        let v = data[j][r].unwrap();
                        sds[j] += (v - means[j]).powi(2);
                        mins[j] = mins[j].min(v);
                        maxs[j] = maxs[j].max(v);
                    }
                }
                for j in 0..k {
                    sds[j] = (sds[j] / ((n.saturating_sub(1)).max(1)) as f64).sqrt();
                }
                stats.push((n, means, sds, mins, maxs));
            }
            if !notable && !quiet {
                for (gi, gkey) in group_keys.iter().enumerate() {
                    println!("-> {byname} = {gkey}");
                    println!(
                        "       {:<12} {:>6} {:>12} {:>12} {:>12} {:>12}",
                        "Variable", "Obs", "Mean", "Std. dev.", "Min", "Max"
                    );
                    for j in 0..k {
                        let (n, means, sds, mins, maxs) = &stats[gi];
                        println!(
                            "       {:<12} {:>6} {:>12} {:>12} {:>12} {:>12}",
                            names[j],
                            n,
                            fmt(means[j], 6),
                            fmt(sds[j], 6),
                            fmt(mins[j], 6),
                            fmt(maxs[j], 6)
                        );
                    }
                    println!();
                }
            }
            let (n1, m1, ..) = &stats[0];
            let (n2, m2, ..) = &stats[1];
            let n1f = *n1 as f64;
            let n2f = *n2 as f64;
            if *n1 + *n2 <= k + 1 {
                return Err(rc_err(2001, "insufficient observations for 2-group hotelling"));
            }
            // Pooled covariance of means difference
            let mut s_pool = zeros(k, k);
            let rows1 = &group_rows[0];
            let rows2 = &group_rows[1];
            for (gi, rows_g) in [rows1, rows2].iter().enumerate() {
                let means = if gi == 0 { m1 } else { m2 };
                let mut s = zeros(k, k);
                for &r in rows_g.iter() {
                    for a in 0..k {
                        let da = data[a][r].unwrap() - means[a];
                        for b in 0..k {
                            let db = data[b][r].unwrap() - means[b];
                            s[a][b] += da * db;
                        }
                    }
                }
                for a in 0..k {
                    for b in 0..k {
                        s_pool[a][b] += s[a][b];
                    }
                }
            }
            let df_pool = (n1f + n2f - 2.0).max(1.0);
            for a in 0..k {
                for b in 0..k {
                    s_pool[a][b] /= df_pool;
                }
            }
            let diff: Vec<f64> = (0..k).map(|j| m1[j] - m2[j]).collect();
            let inv = inverse(&s_pool)?;
            let t2_factor = n1f * n2f / (n1f + n2f);
            let q = matvec(&inv, &diff);
            let t2 = t2_factor * diff.iter().zip(&q).map(|(a, b)| a * b).sum::<f64>();
            let n_total = n1f + n2f;
            let df_r = n_total - k as f64 - 1.0;
            let f = df_r / (n_total - 2.0) / k as f64 * t2;
            let p = f_sf(f, k as f64, df_r);
            if !quiet {
                println!("2-group Hotelling's T-squared = {}", fmt(t2, 7));
                println!(
                    "F test statistic: (({}-{}-1)/({}-2)({})) x {} = {}",
                    n_total as usize,
                    k,
                    n_total as usize,
                    k,
                    fmt(t2, 7),
                    fmt(f, 7)
                );
                println!("H0: Vectors of means are equal for the two groups");
                println!("              F({},{}) = {:>10.4}", k, df_r as usize, f);
                println!("       Prob > F({},{}) = {:>10.4}", k, df_r as usize, p);
            }
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n_total));
            self.r_results.insert("N1".to_string(), Cell::Number(n1f));
            self.r_results.insert("N2".to_string(), Cell::Number(n2f));
            self.r_results.insert("k".to_string(), Cell::Number(k as f64));
            self.r_results.insert("T2".to_string(), Cell::Number(t2));
            self.r_results.insert("df".to_string(), Cell::Number(n_total - 2.0));
            self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
            self.r_results.insert("F".to_string(), Cell::Number(f));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            return Ok(());
        }
        // One-sample test against zero
        let mut complete_rows = Vec::new();
        for r in 0..mask.len() {
            if mask[r] && (0..k).all(|j| data[j][r].is_some()) {
                complete_rows.push(r);
            }
        }
        let n = complete_rows.len();
        if n <= k {
            return Err("insufficient observations for hotelling".to_string());
        }
        let mut means = vec![0.0; k];
        let mut sds = vec![0.0; k];
        let mut mins = vec![f64::INFINITY; k];
        let mut maxs = vec![f64::NEG_INFINITY; k];
        for &r in &complete_rows {
            for j in 0..k {
                let v = data[j][r].unwrap();
                means[j] += v;
                mins[j] = mins[j].min(v);
                maxs[j] = maxs[j].max(v);
            }
        }
        for m in &mut means {
            *m /= n as f64;
        }
        let mut cov = zeros(k, k);
        for &r in &complete_rows {
            for a in 0..k {
                let da = data[a][r].unwrap() - means[a];
                sds[a] += da * da;
                for b in 0..k {
                    let db = data[b][r].unwrap() - means[b];
                    cov[a][b] += da * db;
                }
            }
        }
        let denom = (n - 1) as f64;
        for a in 0..k {
            sds[a] = (sds[a] / denom).sqrt();
            for b in 0..k {
                cov[a][b] /= denom;
            }
        }
        if !notable && !quiet {
            println!(
                "       {:<12} {:>6} {:>12} {:>12} {:>12} {:>12}",
                "Variable", "Obs", "Mean", "Std. dev.", "Min", "Max"
            );
            for j in 0..k {
                println!(
                    "       {:<12} {:>6} {:>12} {:>12} {:>12} {:>12}",
                    names[j],
                    n,
                    fmt(means[j], 6),
                    fmt(sds[j], 6),
                    fmt(mins[j], 6),
                    fmt(maxs[j], 6)
                );
            }
            println!();
        }
        let inv = inverse(&cov)?;
        let q = matvec(&inv, &means);
        let t2 = n as f64 * means.iter().zip(&q).map(|(a, b)| a * b).sum::<f64>();
        let df_r = (n - k) as f64;
        let f = df_r / (((n - 1) as f64) * k as f64) * t2;
        let p = f_sf(f, k as f64, df_r);
        if !quiet {
            println!("1-group Hotelling's T-squared = {}", fmt(t2, 7));
            println!(
                "F test statistic: (({}-{})/({}-1)({})) x {} = {}",
                n,
                k,
                n,
                k,
                fmt(t2, 7),
                fmt(f, 7)
            );
            println!("H0: Vector of means is equal to a vector of zeros");
            println!("              F({},{}) = {:>10.4}", k, df_r as usize, f);
            println!("       Prob > F({},{}) = {:>10.4}", k, df_r as usize, p);
        }
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("k".to_string(), Cell::Number(k as f64));
        self.r_results.insert("T2".to_string(), Cell::Number(t2));
        self.r_results.insert("df".to_string(), Cell::Number((n - 1) as f64));
        self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.r_results.insert("F".to_string(), Cell::Number(f));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        Ok(())
    }

    // -----------------------------------------------------------------------
    // mvtest
    // -----------------------------------------------------------------------

    pub(super) fn exec_mvtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        if trimmed.is_empty() {
            if !quiet {
                println!("multivariate tests: means, covariances, correlations, normality");
            }
            return Ok(());
        }
        let (sub, after) = split_word(trimmed);
        match sub.to_ascii_lowercase().as_str() {
            "means" | "mean" | "mea" => self.exec_mvtest_means(after, quiet),
            "covariances" | "covariance" | "cov" | "cova" | "covar" => {
                self.exec_mvtest_covariances(after, quiet)
            }
            "correlations" | "correlation" | "corr" | "cor" => {
                self.exec_mvtest_correlations(after, quiet)
            }
            "normality" | "norm" | "norma" | "normal" => self.exec_mvtest_normality(after, quiet),
            other => Err(subcommand_err("mvtest", other)),
        }
    }

    fn exec_mvtest_means(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut by_var: Option<String> = None;
        let mut equal = true;
        let mut zero = false;
        let mut equals_mat: Option<(String, Mat)> = None;
        let mut linear_mat: Option<(String, Mat)> = None;
        let mut homogeneous = true;
        let mut heterogeneous = false;
        let mut lr = false;
        let mut _protect: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if low == "equal" {
                equal = true;
            } else if low == "zero" {
                zero = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["equals", "equal", "eq"]) {
                let nm = inner.trim().to_string();
                let m = parse_matrix_arg(self, &nm)?;
                equals_mat = Some((nm, m));
            } else if let Some(inner) = parse_paren_option(&opt, &["linear", "lin", "li"]) {
                let nm = inner.trim().to_string();
                let m = parse_matrix_arg(self, &nm)?;
                linear_mat = Some((nm, m));
            } else if low == "homogeneous" {
                homogeneous = true;
            } else if low == "heterogeneous" {
                heterogeneous = true;
                homogeneous = false;
            } else if low == "lr" {
                lr = true;
                homogeneous = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["protect", "prot"]) {
                _protect = Some(inner.trim().to_string());
            } else if low == "missing" || low == "collect" {
                // accepted
            } else {
                return Err(format!("mvtest means option is not implemented: {opt}"));
            }
        }
        if !homogeneous {
            return self.exec_mvtest_means_hetero(rest, &var_part, &qualifiers, by_var.as_deref(), heterogeneous, lr, quiet);
        }
        if let Some(ref byname) = by_var {
            // Multi-sample homogeneous test: MANOVA quartet.
            let (names, data, mask, _) = numeric_columns(self, &var_part, &qualifiers)?;
            let k = names.len();
            let (keys, groups, counts) = {
                let ds = self.dataset.as_ref().unwrap();
                let bc = ds.column_index(byname)?;
                let mut keys: Vec<String> = Vec::new();
                let mut groups: Vec<Vec<usize>> = Vec::new();
                let mut map: HashMap<String, usize> = HashMap::new();
                for r in 0..mask.len() {
                    if !mask[r] {
                        continue;
                    }
                    if !(0..k).all(|j| data[j][r].is_some()) {
                        continue;
                    }
                    let key = match &ds.rows[r][bc] {
                        Cell::Missing | Cell::ExtendedMissing(_) => continue,
                        cell => crate::regression::cell_key_string(cell),
                    };
                    if let Some(&gi) = map.get(&key) {
                        groups[gi].push(r);
                    } else {
                        let gi = keys.len();
                        map.insert(key.clone(), gi);
                        keys.push(key);
                        groups.push(vec![r]);
                    }
                }
                let counts = groups.iter().map(Vec::len).collect::<Vec<_>>();
                (keys, groups, counts)
            };
            let m = groups.len();
            let n_total: usize = counts.iter().sum();
            let mut mean_all = vec![0.0; k];
            let mut gmeans: Vec<Vec<f64>> = Vec::new();
            let mut gcps: Vec<Mat> = Vec::new();
            for g in &groups {
                let mut means = vec![0.0; k];
                for &r in g {
                    for j in 0..k {
                        means[j] += data[j][r].unwrap();
                    }
                }
                for v in &mut means {
                    *v /= g.len() as f64;
                }
                for j in 0..k {
                    mean_all[j] += means[j] * g.len() as f64;
                }
                gmeans.push(means);
            }
            for v in &mut mean_all {
                *v /= n_total as f64;
            }
            for (gi, g) in groups.iter().enumerate() {
                let mut s2 = zeros(k, k);
                for &r in g {
                    for a in 0..k {
                        let da = data[a][r].unwrap() - gmeans[gi][a];
                        for b in 0..k {
                            let db = data[b][r].unwrap() - gmeans[gi][b];
                            s2[a][b] += da * db;
                        }
                    }
                }
                gcps.push(s2);
            }
            let mut e = zeros(k, k);
            let mut h = zeros(k, k);
            for gi in 0..groups.len() {
                for a in 0..k {
                    for b in 0..k {
                        e[a][b] += gcps[gi][a][b];
                    }
                }
                let d: Vec<f64> = (0..k).map(|j| gmeans[gi][j] - mean_all[j]).collect();
                for a in 0..k {
                    for b in 0..k {
                        h[a][b] += counts[gi] as f64 * d[a] * d[b];
                    }
                }
            }
            let df_h = (m - 1) as f64;
            let df_e = (n_total - m) as f64;
            let (_evals, stats) = manova_quartet(&h, &e, k as f64, df_h, df_e);
            if !quiet {
                println!(
                    "Test for equality of {} group means, assuming homogeneity",
                    m
                );
                println!(
                    "                              Statistic    F(df1,       df2)   =    F      Prob>F"
                );
                println!();
                print_quartet_lines(&stats, 0);
                println!();
                println!("                    e = exact, a = approximate, u = upper bound on F");
            }
            self.store_quartet_r(&stats);
            let _ = keys;
            return Ok(());
        }
        // One-sample tests
        let (names, rows, _used, _first) = complete_matrix(self, &var_part, &qualifiers)?;
        let k = names.len();
        let n = rows.len();
        if n <= k {
            return Err("insufficient observations".to_string());
        }
        let (mean, cov) = moment_mean_cov(&rows);
        // Build constraint matrix A and target b and label
        let (test_label, a_mat, b_vec): (String, Mat, Vec<f64>) = if let Some((nm, m)) = equals_mat {
            let b: Vec<f64> = if m.len() == 1 && m.first().map_or(0, Vec::len) == k {
                m[0].clone()
            } else if m.len() == k && m.first().map_or(0, Vec::len) == 1 {
                m.iter().map(|r| r[0]).collect()
            } else {
                return Err(rc_err(503, "equals() matrix must be 1xk or kx1"));
            };
            (
                format!("Test that means equal vector {}", nm),
                eye(k),
                b,
            )
        } else if zero {
            ("Test that means are zero".to_string(), eye(k), vec![0.0; k])
        } else if let Some((nm, m)) = linear_mat {
            let kp1 = m.first().map_or(0, Vec::len) == k + 1;
            let a: Mat = m
                .iter()
                .map(|r| r.iter().take(k).copied().collect())
                .collect();
            let b: Vec<f64> = if kp1 {
                m.iter().map(|r| r[k]).collect()
            } else {
                vec![0.0; m.len()]
            };
            (
                format!("Test that mean vector satisfies linear hypothesis {}", nm),
                a,
                b,
            )
        } else if equal {
            let mut a = zeros(k - 1, k);
            for i in 0..(k - 1) {
                a[i][i] = 1.0;
                a[i][k - 1] = -1.0;
            }
            (
                "Test that all means are the same".to_string(),
                a,
                vec![0.0; k - 1],
            )
        } else {
            (
                "Test that all means are the same".to_string(),
                eye(k),
                vec![0.0; k],
            )
        };
        let q = a_mat.len();
        let a_mean = matvec(&a_mat, &mean);
        let diff: Vec<f64> = a_mean.iter().zip(&b_vec).map(|(x, y)| x - y).collect();
        let asa = matmul(&matmul(&a_mat, &cov), &transpose(&a_mat));
        let inv = inverse(&asa)?;
        let t2 = n as f64 * diff
            .iter()
            .zip(&matvec(&inv, &diff))
            .map(|(x, y)| x * y)
            .sum::<f64>();
        let df_r = (n - q) as f64;
        let f = df_r / (((n - 1) as f64) * q as f64) * t2;
        let p = f_sf(f, q as f64, df_r);
        if !quiet {
            println!("{}", test_label);
            println!("           Hotelling T2 =     {:>8.2}", t2);
            println!(
                "       Hotelling F({},{}) =     {:>8.2}",
                q, df_r as usize, f
            );
            println!("                Prob > F =     {:>8.4}", p);
        }
        self.r_results.clear();
        self.r_results.insert("T2".to_string(), Cell::Number(t2));
        self.r_results.insert("F".to_string(), Cell::Number(f));
        self.r_results.insert("df_m".to_string(), Cell::Number(q as f64));
        self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.r_results.insert("p_F".to_string(), Cell::Number(p));
        self.r_results.insert("Ftype".to_string(), Cell::String("F".to_string()));
        Ok(())
    }

    fn exec_mvtest_means_hetero(
        &mut self,
        _rest: &str,
        var_part: &str,
        qualifiers: &Qualifiers,
        by_var: Option<&str>,
        heterogeneous: bool,
        lr: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let byname = by_var.ok_or_else(|| "by() required with heterogeneous/lr".to_string())?;
        let (names, data, mask, _) = numeric_columns(self, var_part, qualifiers)?;
        let k = names.len();
        let (groups, keys) = {
            let ds = self.dataset.as_ref().unwrap();
            let bc = ds.column_index(byname)?;
            let mut keys: Vec<String> = Vec::new();
            let mut groups: Vec<Vec<usize>> = Vec::new();
            let mut map: HashMap<String, usize> = HashMap::new();
            for r in 0..mask.len() {
                if !mask[r] || !(0..k).all(|j| data[j][r].is_some()) {
                    continue;
                }
                let key = match &ds.rows[r][bc] {
                    Cell::Missing | Cell::ExtendedMissing(_) => continue,
                    cell => crate::regression::cell_key_string(cell),
                };
                if let Some(&gi) = map.get(&key) {
                    groups[gi].push(r);
                } else {
                    let gi = keys.len();
                    map.insert(key.clone(), gi);
                    keys.push(key);
                    groups.push(vec![r]);
                }
            }
            (groups, keys)
        };
        let m = groups.len();
        let njs: Vec<f64> = groups.iter().map(|g| g.len() as f64).collect();
        let mut gmean: Vec<Vec<f64>> = Vec::new();
        let mut gcov: Vec<Mat> = Vec::new();
        for g in &groups {
            let rows: Vec<Vec<f64>> = g
                .iter()
                .map(|&r| (0..k).map(|j| data[j][r].unwrap()).collect())
                .collect();
            let (mean, cov) = moment_mean_cov(&rows);
            gmean.push(mean);
            gcov.push(cov);
        }
        if heterogeneous && m == 2 {
            // Krishnamoorthy & Yu (2004) modification of Nel-Van der Merwe (1986).
            // gcov[j] is unbiased (divisor n_j - 1), so S_j / (n_j - 1) = gcov[j] / n_j.
            let n1 = groups[0].len() as f64;
            let n2 = groups[1].len() as f64;
            if groups[0].len() <= k || groups[1].len() <= k {
                return Err(rc_err(498, "singular covariance matrix"));
            }
            let s1 = scale(&gcov[0], 1.0 / n1);
            let s2 = scale(&gcov[1], 1.0 / n2);
            let st = add(&s1, &s2);
            let st_inv = inverse(&st)?;
            let diff: Vec<f64> = (0..k).map(|j| gmean[0][j] - gmean[1][j]).collect();
            let t2 = diff
                .iter()
                .zip(&matvec(&st_inv, &diff))
                .map(|(x, y)| x * y)
                .sum::<f64>();
            let a1 = {
                let q = matmul(&s1, &st_inv);
                let p = matmul(&q, &q);
                (trace(&p) + trace(&q).powi(2)) / (n1 - 1.0)
            };
            let a2 = {
                let q = matmul(&s2, &st_inv);
                let p = matmul(&q, &q);
                (trace(&p) + trace(&q).powi(2)) / (n2 - 1.0)
            };
            let v = k as f64 * (k as f64 + 1.0) / (a1 + a2);
            let f = (v - k as f64 + 1.0) / (v * k as f64) * t2;
            let df2 = v - k as f64 + 1.0;
            let p = f_sf(f, k as f64, df2);
            if !quiet {
                println!(
                    "Test for equality of 2 group means, allowing for heterogeneity"
                );
                println!(
                    "             MNV F({},{}) = {:>10.2}",
                    k,
                    fmt(df2, 1),
                    f
                );
                println!("                 Prob > F = {:>10.4}", p);
            }
            self.r_results.clear();
            self.r_results.insert("F".to_string(), Cell::Number(f));
            self.r_results.insert("df_m".to_string(), Cell::Number(k as f64));
            self.r_results.insert("df_r".to_string(), Cell::Number(df2));
            self.r_results.insert("p_F".to_string(), Cell::Number(p));
            self.r_results.insert("Ftype".to_string(), Cell::String("F".to_string()));
            return Ok(());
        }
        if lr {
            // Fit common mean iteratively (Mardia-Kent-Bibby 1979) using MLE covariances S_j (divisor n_j).
            if groups.iter().any(|g| g.len() <= k) {
                return Err(rc_err(498, "singular covariance matrix"));
            }
            let njs: Vec<f64> = groups.iter().map(|g| g.len() as f64).collect();
            let gcov_n: Vec<Mat> = gcov
                .iter()
                .enumerate()
                .map(|(j, gc)| scale(gc, (njs[j] - 1.0) / njs[j]))
                .collect();
            let mut mu: Vec<f64> = {
                let mut num = vec![0.0; k];
                let mut den = zeros(k, k);
                for (j, sj) in gcov_n.iter().enumerate() {
                    let w = scale(&inverse(sj)?, njs[j]);
                    den = add(&den, &w);
                    let t = matvec(&w, &gmean[j]);
                    for i in 0..k {
                        num[i] += t[i];
                    }
                }
                matvec(&inverse(&den)?, &num)
            };
            for _ in 0..500 {
                let mut num = vec![0.0; k];
                let mut den = zeros(k, k);
                for (j, sj) in gcov_n.iter().enumerate() {
                    let d: Vec<f64> = (0..k).map(|t| gmean[j][t] - mu[t]).collect();
                    let sigma_j = add(sj, &outer(&d, &d));
                    let w = scale(&inverse(&sigma_j)?, njs[j]);
                    den = add(&den, &w);
                    let t = matvec(&w, &gmean[j]);
                    for i in 0..k {
                        num[i] += t[i];
                    }
                }
                let new_mu = matvec(&inverse(&den)?, &num);
                let delta: f64 = new_mu
                    .iter()
                    .zip(&mu)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0, f64::max);
                mu = new_mu;
                if delta < 1e-12 {
                    break;
                }
            }
            let mut chi2 = 0.0;
            for (j, sj) in gcov_n.iter().enumerate() {
                let d: Vec<f64> = (0..k).map(|t| gmean[j][t] - mu[t]).collect();
                let inv_sj = inverse(sj)?;
                let quad: f64 = d
                    .iter()
                    .zip(&matvec(&inv_sj, &d))
                    .map(|(a, b)| a * b)
                    .sum();
                // |S_j + d d'| / |S_j| = 1 + d' S_j^{-1} d (matrix determinant lemma)
                chi2 += njs[j] * (1.0 + quad).ln();
            }
            let df = (k * (m - 1)) as f64;
            let p = chi2_sf(chi2, df);
            if !quiet {
                println!(
                    "Test for equality of {} group means, allowing for heterogeneity",
                    m
                );
                println!("                 LR chi2({}) = {:>10.2}", df as usize, chi2);
                println!("                Prob > chi2 = {:>10.4}", p);
            }
            self.r_results.clear();
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
            self.r_results.insert("df".to_string(), Cell::Number(df));
            self.r_results.insert("p_chi2".to_string(), Cell::Number(p));
            self.r_results.insert("chi2type".to_string(), Cell::String("LR".to_string()));
            self.r_matrices.insert("M".to_string(), StataMatrix::new(1, k, mu));
            return Ok(());
        }
        // More than 2 groups: Wald / James (W_j = (S_j / (n_j - 1))^{-1} = n_j * gcov[j]^{-1})
        if groups.iter().any(|g| g.len() <= k) {
            return Err(rc_err(498, "singular covariance matrix"));
        }
        let mut wsum = zeros(k, k);
        let mut wins: Vec<Mat> = Vec::new();
        for j in 0..m {
            let inv = scale(&inverse(&gcov[j])?, njs[j]);
            wsum = add(&wsum, &inv);
            wins.push(inv);
        }
        let winv = inverse(&wsum)?;
        let mut num = vec![0.0; k];
        for j in 0..m {
            let t = matvec(&wins[j], &gmean[j]);
            for i in 0..k {
                num[i] += t[i];
            }
        }
        let mu = matvec(&winv, &num);
        let mut tstat = 0.0;
        for j in 0..m {
            let d: Vec<f64> = (0..k).map(|i| gmean[j][i] - mu[i]).collect();
            tstat += d
                .iter()
                .zip(&matvec(&wins[j], &d))
                .map(|(a, b)| a * b)
                .sum::<f64>();
        }
        let r = (k * (m - 1)) as f64;
        let mut a = 1.0;
        let mut bterm = 0.0;
        for j in 0..m {
            let mj = matmul(&winv, &wins[j]);
            let im = sub(&eye(k), &mj);
            let tr = trace(&im);
            let tr2 = trace(&matmul(&im, &im));
            let nj = njs[j] - 1.0;
            a += 0.5 * tr * tr / (r * nj);
            bterm += tr2 / nj + tr * tr / (2.0 * nj);
        }
        let b = bterm / (r * (r + 2.0));
        let p_chi2 = chi2_sf(tstat, r);
        let mut lo = 1e-12_f64;
        let mut hi = 1.0 - 1e-12_f64;
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            let crit0 = chi2_ppf(1.0 - mid, r);
            let crit = crit0 * (a + b * crit0);
            if crit < tstat {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let p_james = 0.5 * (lo + hi);
        if !quiet {
            println!(
                "Test for equality of {} group means, allowing for heterogeneity",
                m
            );
            println!("             Wald chi2({}) = {:>10.2}", r as usize, tstat);
            println!("              Prob > chi2 = {:>10.4}   (chi-squared approximation)", p_chi2);
            println!("              Prob > chi2 = {:>10.4}   (James' approximation)", p_james);
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(tstat));
        self.r_results.insert("df".to_string(), Cell::Number(r));
        self.r_results.insert("p_chi2".to_string(), Cell::Number(p_chi2));
        self.r_results.insert("p_chi2_James".to_string(), Cell::Number(p_james));
        self.r_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        let _ = keys;
        Ok(())
    }

    fn exec_mvtest_covariances(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut by_var: Option<String> = None;
        let mut mode = "diagonal";
        let mut equals_mat: Option<(String, Mat)> = None;
        let mut block_spec: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if low == "diagonal" || low == "diag" {
                mode = "diagonal";
            } else if low == "spherical" || low == "spher" {
                mode = "spherical";
            } else if low == "compound" || low == "comp" {
                mode = "compound";
            } else if let Some(inner) = parse_paren_option(&opt, &["equals", "equal", "eq"]) {
                let nm = inner.trim().to_string();
                let m = parse_matrix_arg(self, &nm)?;
                equals_mat = Some((nm, m));
                mode = "equals";
            } else if let Some(inner) = parse_paren_option(&opt, &["block", "blo"]) {
                block_spec = Some(inner.trim().to_string());
                mode = "block";
            } else if low == "missing" || low == "collect" {
                // accepted
            } else {
                return Err(format!("mvtest covariances option is not implemented: {opt}"));
            }
        }
        if let Some(ref byname) = by_var {
            return self.exec_mvtest_cov_by(&var_part, &qualifiers, byname, quiet);
        }
        let (names, rows, _u, _f) = complete_matrix(self, &var_part, &qualifiers)?;
        let k = names.len();
        let n = rows.len();
        if n <= k {
            return Err("insufficient observations".to_string());
        }
        let (_, cov_u) = moment_mean_cov(&rows);
        let cov = scale(&cov_u, (n - 1) as f64 / n as f64); // divisor N
        let nf = n as f64;
        let s_mat = scale(&cov, nf / (nf - 1.0)); // N/(N-1) S
        let (label, chi2, df) = match mode {
            "diagonal" => {
                let r = covariance_to_corr(&cov);
                let b = nf - 1.0 - (2.0 * k as f64 + 5.0) / 6.0;
                let c = -b * log_det(&r);
                ("Test that covariance matrix is diagonal".to_string(), c, k * (k - 1) / 2)
            }
            "spherical" => {
                if k < 2 {
                    return Err(rc_err(102, "mvtest covariances requires at least 2 variables"));
                }
                let tr = trace(&cov);
                let ld = log_det_pd(&cov).ok_or_else(|| rc_err(498, "covariance matrix is not positive definite"))?;
                let b = (nf - 1.0) - (2.0 * k as f64 * k as f64 + k as f64 + 2.0) / (6.0 * k as f64);
                let c = b * (k as f64 * (tr / k as f64).ln() - ld);
                (
                    "Test that covariance matrix is spherical".to_string(),
                    c,
                    k * (k + 1) / 2 - 1,
                )
            }
            "compound" => {
                let s2 = trace(&cov) / k as f64;
                let mut off = 0.0;
                for i in 0..k {
                    for j in 0..k {
                        if i != j {
                            off += cov[i][j];
                        }
                    }
                }
                let r = off / (k as f64 * (k as f64 - 1.0) * s2);
                let corr_b = (k as f64 * (k as f64 + 1.0).powi(2) * (2.0 * k as f64 - 3.0))
                    / (6.0 * (k as f64 - 1.0) * (k as f64 * k as f64 + k as f64 - 4.0));
                let c = (nf - 1.0 - corr_b)
                    * (k as f64 * s2.ln()
                        + (k as f64 - 1.0) * (1.0 - r).ln()
                        + (1.0 + (k as f64 - 1.0) * r).ln()
                        - log_det(&cov));
                (
                    "Test that covariance matrix is compound symmetric".to_string(),
                    c,
                    k * (k + 1) / 2 - 2,
                )
            }
            "equals" => {
                let (nm, m) = equals_mat.as_ref().unwrap();
                let c1 = (nf - 1.0)
                    * (1.0
                        - (2.0 * k as f64 + 1.0 - 2.0 / (k as f64 + 1.0))
                            / (6.0 * (nf - 1.0) - 1.0));
                let sigma0_inv = inverse(m)?;
                let p = matmul(&s_mat, &sigma0_inv);
                let tr = trace(&p);
                let c = c1
                    * (log_det(m) - log_det(&s_mat) + tr - k as f64);
                (
                    format!("Test that covariance matrix equals matrix {}", nm),
                    c,
                    k * (k + 1) / 2,
                )
            }
            "block" => {
                let spec = block_spec.as_deref().unwrap_or("");
                let blocks_txt: Vec<String> = spec
                    .split("||")
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                let mut blocks: Vec<Vec<usize>> = Vec::new();
                for bt in &blocks_txt {
                    let idxs: Vec<usize> = split_names(bt)
                        .iter()
                        .filter_map(|v| names.iter().position(|n| n.eq_ignore_ascii_case(v)))
                        .collect();
                    if !idxs.is_empty() {
                        blocks.push(idxs);
                    }
                }
                let mut used = vec![false; k];
                for b in &blocks {
                    for &i in b {
                        used[i] = true;
                    }
                }
                let rest: Vec<usize> = (0..k).filter(|&i| !used[i]).collect();
                if !rest.is_empty() {
                    blocks.push(rest);
                }
                let a2: f64 = k.pow(2) as f64
                    - blocks.iter().map(|b| b.len().pow(2) as f64).sum::<f64>();
                if a2 <= 0.0 {
                    return Err(rc_err(198, "block() must specify at least 2 nonempty blocks"));
                }
                let a3: f64 = k.pow(3) as f64
                    - blocks.iter().map(|b| b.len().pow(3) as f64).sum::<f64>();
                let num = 2.0 * a3 + 3.0 * a2;
                let factor = nf - 1.0 - num / (6.0 * a2);
                let mut sum_log = 0.0;
                for b in &blocks {
                    let submat: Mat = b
                        .iter()
                        .map(|&i| b.iter().map(|&j| cov[i][j]).collect())
                        .collect();
                    sum_log += log_det_pd(&submat)
                        .ok_or_else(|| rc_err(498, "block covariance matrix is not positive definite"))?;
                }
                let ld_cov = log_det_pd(&cov)
                    .ok_or_else(|| rc_err(498, "covariance matrix is not positive definite"))?;
                let c = factor * (sum_log - ld_cov);
                (
                    "Test that covariance matrix is block diagonal".to_string(),
                    c,
                    (a2 / 2.0) as usize,
                )
            }
            _ => unreachable!(),
        };
        let p = chi2_sf(chi2, df as f64);
        if !quiet {
            println!("{}", label);
            println!("   Adjusted LR chi2({}) = {:>10.2}", df, chi2);
            println!("           Prob > chi2 = {:>10.4}", p);
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p_chi2".to_string(), Cell::Number(p));
        self.r_results.insert("chi2type".to_string(), Cell::String("Adjusted LR".to_string()));
        Ok(())
    }

    fn exec_mvtest_cov_by(
        &mut self,
        var_part: &str,
        qualifiers: &Qualifiers,
        byname: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (names, data, mask, _) = numeric_columns(self, var_part, qualifiers)?;
        let k = names.len();
        let groups = {
            let ds = self.dataset.as_ref().unwrap();
            let bc = ds.column_index(byname)?;
            let mut keys: Vec<String> = Vec::new();
            let mut groups: Vec<Vec<usize>> = Vec::new();
            let mut map: HashMap<String, usize> = HashMap::new();
            for r in 0..mask.len() {
                if !mask[r] || !(0..k).all(|j| data[j][r].is_some()) {
                    continue;
                }
                let key = match &ds.rows[r][bc] {
                    Cell::Missing | Cell::ExtendedMissing(_) => continue,
                    cell => crate::regression::cell_key_string(cell),
                };
                if let Some(&gi) = map.get(&key) {
                    groups[gi].push(r);
                } else {
                    let gi = keys.len();
                    map.insert(key.clone(), gi);
                    keys.push(key);
                    groups.push(vec![r]);
                }
            }
            groups
        };
        let m = groups.len();
        if m < 2 {
            return Err(rc_err(420, "mvtest covariances, by() requires at least 2 groups"));
        }
        if groups.iter().any(|g| g.len() <= k) {
            return Err(rc_err(498, "singular covariance matrix in one or more groups"));
        }
        let njs: Vec<f64> = groups.iter().map(|g| g.len() as f64).collect();
        let n_total: f64 = njs.iter().sum();
        let mut covs_u: Vec<Mat> = Vec::new();
        for g in &groups {
            let rows: Vec<Vec<f64>> = g
                .iter()
                .map(|&r| (0..k).map(|j| data[j][r].unwrap()).collect())
                .collect();
            let (_, cu) = moment_mean_cov(&rows);
            covs_u.push(cu);
        }
        // S_pool = sum((n_j - 1) * S_u_j) / (N - m)
        let mut spool = zeros(k, k);
        for j in 0..m {
            let w = (njs[j] - 1.0) / (n_total - m as f64);
            for a in 0..k {
                for b in 0..k {
                    spool[a][b] += w * covs_u[j][a][b];
                }
            }
        }
        let ld_pool = log_det_pd(&spool)
            .ok_or_else(|| rc_err(498, "pooled covariance matrix is not positive definite"))?;
        let mut sum_ld_j = 0.0;
        for j in 0..m {
            let ld_j = log_det_pd(&covs_u[j])
                .ok_or_else(|| rc_err(498, "group covariance matrix is not positive definite"))?;
            sum_ld_j += (njs[j] - 1.0) * ld_j;
        }
        // -2 ln(M) = (N - m) ln|S_pool| - sum (n_j - 1) ln|S_u_j| >= 0
        let neg2lm = ((n_total - m as f64) * ld_pool - sum_ld_j).max(0.0);
        let mut c1_sum = 0.0;
        let mut c2_sum = 0.0;
        for j in 0..m {
            c1_sum += 1.0 / (njs[j] - 1.0);
            c2_sum += 1.0 / (njs[j] - 1.0).powi(2);
        }
        let c1 = (c1_sum - 1.0 / (n_total - m as f64))
            * (2.0 * k.pow(2) as f64 + 3.0 * k as f64 - 1.0)
            / (6.0 * (k as f64 + 1.0) * (m as f64 - 1.0));
        let c2 = (c2_sum - 1.0 / (n_total - m as f64).powi(2))
            * ((k as f64 - 1.0) * (k as f64 + 2.0))
            / (6.0 * (m as f64 - 1.0));
        let chi2 = (1.0 - c1) * neg2lm;
        let a1 = ((m - 1) * k * (k + 1)) as f64 / 2.0;
        let diff_c = c2 - c1 * c1;
        let (f_box, df1, df2) = if diff_c.abs() < 1e-15 {
            (chi2 / a1, a1, f64::INFINITY)
        } else {
            let a2 = (a1 + 2.0) / diff_c.abs();
            let b1 = (1.0 - c1 - a1 / a2) / a1;
            let b2 = (1.0 - c1 + 2.0 / a2) / a2;
            if diff_c > 0.0 {
                (b1 * neg2lm, a1, a2)
            } else {
                // Box (1949): F = a2 * b2 * (-2 ln M) / (a1 * (1 - b2 * (-2 ln M)))
                let denom = a1 * (1.0 - b2 * neg2lm);
                let f = if denom > 0.0 {
                    (a2 * b2 * neg2lm) / denom
                } else {
                    f64::NAN
                };
                (f, a1, a2)
            }
        };
        let p_chi2 = chi2_sf(chi2, a1);
        let p_f = if df2.is_infinite() {
            chi2_sf(chi2, a1)
        } else {
            f_sf(f_box, df1, df2)
        };
        if !quiet {
            println!(
                "Test of equality of covariance matrices across {} samples",
                m
            );
            println!("       Modified LR chi2 = {:>10.4}", neg2lm);
            println!(
                "      Box F({},{}) = {:>10.2}         Prob > F = {:>10.4}",
                df1, fmt(df2, 1), f_box, p_f
            );
            println!(
                "           Box chi2({}) = {:>10.2}      Prob > chi2 = {:>10.4}",
                a1, chi2, p_chi2
            );
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(a1));
        self.r_results.insert("p_chi2".to_string(), Cell::Number(p_chi2));
        self.r_results.insert("F_Box".to_string(), Cell::Number(f_box));
        self.r_results.insert("df_m_Box".to_string(), Cell::Number(df1));
        self.r_results.insert("df_r_Box".to_string(), Cell::Number(df2));
        self.r_results.insert("p_F_Box".to_string(), Cell::Number(p_f));
        self.r_results.insert("chi2type".to_string(), Cell::String("Modified LR".to_string()));
        Ok(())
    }

    fn exec_mvtest_correlations(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut by_var: Option<String> = None;
        let mut equals_mat: Option<(String, Mat)> = None;
        let mut compound = true;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if low == "compound" || low == "comp" {
                compound = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["equals", "equal", "eq"]) {
                let nm = inner.trim().to_string();
                let m = parse_matrix_arg(self, &nm)?;
                equals_mat = Some((nm, m));
                compound = false;
            } else if low == "missing" || low == "collect" {
                // accepted
            } else {
                return Err(format!("mvtest correlations option is not implemented: {opt}"));
            }
        }
        if let Some(ref byname) = by_var {
            return self.exec_mvtest_corr_by(&var_part, &qualifiers, byname, quiet);
        }
        let (names, rows, _u, _f) = complete_matrix(self, &var_part, &qualifiers)?;
        let k = names.len();
        let n = rows.len();
        if n <= k {
            return Err("insufficient observations".to_string());
        }
        let (_, cov_u) = moment_mean_cov(&rows);
        let r = covariance_to_corr(&cov_u);
        let nf = n as f64;
        let (label, chi2, df) = if let Some((ref nm, ref m0)) = equals_mat {
            let r0: Mat = if m0.len() == k && m0[0].len() == k {
                m0.clone()
            } else if m0.len() == 1 && m0[0].len() == k * k {
                (0..k)
                    .map(|i| (0..k).map(|j| m0[0][i * k + j]).collect())
                    .collect()
            } else {
                return Err("equals() matrix must be k x k".to_string());
            };
            // convert to correlation if needed
            let r0 = covariance_to_corr(&r0);
            let r0_inv = inverse(&r0)?;
            let diff = sub(&r, &r0);
            let z = scale(&matmul(&r0_inv, &diff), nf.sqrt());
            let zz = matmul(&z, &z);
            let zdiag: Vec<f64> = (0..k).map(|i| z[i][i]).collect();
            // I + R0 (hadamard) R0^{-1}
            let mut had = zeros(k, k);
            for i in 0..k {
                for j in 0..k {
                    had[i][j] = r0[i][j] * r0_inv[i][j];
                }
            }
            let mid = inverse(&add(&eye(k), &had))?;
            let quad = zdiag
                .iter()
                .zip(&matvec(&mid, &zdiag))
                .map(|(a, b)| a * b)
                .sum::<f64>();
            let c = 0.5 * trace(&zz) - quad;
            (
                format!("Test that correlation matrix equals specified pattern {}", nm),
                c,
                k * (k - 1) / 2,
            )
        } else {
            let _ = compound;
            if k < 3 {
                return Err(rc_err(102, "mvtest correlations, compound requires at least 3 variables"));
            }
            // Lawley (1963) test for compound symmetry
            let mut rbar = 0.0;
            let mut cnt = 0.0;
            for i in 0..k {
                for j in 0..i {
                    rbar += r[i][j];
                    cnt += 1.0;
                }
            }
            rbar /= cnt;
            if (1.0 - rbar).abs() < 1e-12 {
                return Err(rc_err(498, "average correlation equals 1; Lawley test undefined"));
            }
            let mut rh = vec![0.0; k];
            for h in 0..k {
                let mut s = 0.0;
                for i in 0..k {
                    if i != h {
                        s += r[i][h];
                    }
                }
                rh[h] = s / (k as f64 - 1.0);
            }
            let mut sum1 = 0.0;
            for i in 0..k {
                for j in 0..i {
                    sum1 += (r[i][j] - rbar).powi(2);
                }
            }
            let sum2: f64 = rh.iter().map(|x| (x - rbar).powi(2)).sum();
            let u = ((k as f64 - 1.0).powi(2) * (1.0 - (1.0 - rbar).powi(2)))
                / (k as f64 - (k as f64 - 2.0) * (1.0 - rbar).powi(2));
            let c = (nf - 1.0) / (1.0 - rbar).powi(2) * (sum1 - u * sum2);
            (
                "Test that correlation matrix is compound symmetric (all correlations equal)"
                    .to_string(),
                c,
                (k - 2) * (k + 1) / 2,
            )
        };
        let p = chi2_sf(chi2, df as f64);
        if !quiet {
            println!("{}", label);
            let kind = if equals_mat.is_some() { "Jennrich" } else { "Lawley" };
            println!("       {} chi2({}) = {:>12.2}", kind, df, chi2);
            println!("            Prob > chi2 = {:>12.4}", p);
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p_chi2".to_string(), Cell::Number(p));
        Ok(())
    }

    fn exec_mvtest_corr_by(
        &mut self,
        var_part: &str,
        qualifiers: &Qualifiers,
        byname: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (names, data, mask, _) = numeric_columns(self, var_part, qualifiers)?;
        let k = names.len();
        let (groups, njs) = {
            let ds = self.dataset.as_ref().unwrap();
            let bc = ds.column_index(byname)?;
            let mut keys: Vec<String> = Vec::new();
            let mut groups: Vec<Vec<usize>> = Vec::new();
            let mut map: HashMap<String, usize> = HashMap::new();
            for r in 0..mask.len() {
                if !mask[r] || !(0..k).all(|j| data[j][r].is_some()) {
                    continue;
                }
                let key = match &ds.rows[r][bc] {
                    Cell::Missing | Cell::ExtendedMissing(_) => continue,
                    cell => crate::regression::cell_key_string(cell),
                };
                if let Some(&gi) = map.get(&key) {
                    groups[gi].push(r);
                } else {
                    let gi = keys.len();
                    map.insert(key.clone(), gi);
                    keys.push(key);
                    groups.push(vec![r]);
                }
            }
            let njs: Vec<f64> = groups.iter().map(|g| g.len() as f64).collect();
            (groups, njs)
        };
        let m = groups.len();
        let n_total: f64 = njs.iter().sum();
        let mut rs: Vec<Mat> = Vec::new();
        for g in &groups {
            let rows: Vec<Vec<f64>> = g
                .iter()
                .map(|&r| (0..k).map(|j| data[j][r].unwrap()).collect())
                .collect();
            let (_, cov_u) = moment_mean_cov(&rows);
            rs.push(covariance_to_corr(&cov_u));
        }
        let mut rbar = zeros(k, k);
        for j in 0..m {
            let w = njs[j] / n_total;
            for a in 0..k {
                for b in 0..k {
                    rbar[a][b] += w * rs[j][a][b];
                }
            }
        }
        let r_inv = inverse(&rbar)?;
        let mut had = zeros(k, k);
        for a in 0..k {
            for b in 0..k {
                had[a][b] = rbar[a][b] * r_inv[a][b];
            }
        }
        let mid = inverse(&add(&eye(k), &had))?;
        let mut chi2 = 0.0;
        for j in 0..m {
            let diff = sub(&rs[j], &rbar);
            let z = scale(&matmul(&r_inv, &diff), njs[j].sqrt());
            let zz = matmul(&z, &z);
            let zd: Vec<f64> = (0..k).map(|i| z[i][i]).collect();
            let quad = zd
                .iter()
                .zip(&matvec(&mid, &zd))
                .map(|(a, b)| a * b)
                .sum::<f64>();
            chi2 += 0.5 * trace(&zz) - quad;
        }
        let df = (m - 1) * k * (k - 1) / 2;
        let p = chi2_sf(chi2, df as f64);
        if !quiet {
            println!("Test of equality of correlation matrices across samples");
            println!("       Jennrich chi2({}) = {:>12.2}", df, chi2);
            println!("            Prob > chi2 = {:>12.4}", p);
        }
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p_chi2".to_string(), Cell::Number(p));
        Ok(())
    }

    fn exec_mvtest_normality(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut bivariate = false;
        let mut univariate = false;
        let mut stats_all = false;
        let mut want_skew = false;
        let mut want_kurt = false;
        let mut want_hz = false;
        let mut want_dh = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "bivariate" || low == "biv" {
                bivariate = true;
            } else if low == "univariate" || low == "univ" {
                univariate = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stats", "stat", "sta"]) {
                let s = inner.to_ascii_lowercase();
                if s.contains("all") {
                    stats_all = true;
                }
                if s.contains("skew") {
                    want_skew = true;
                }
                if s.contains("kurt") {
                    want_kurt = true;
                }
                if s.contains("hz") || s.contains("zirk") {
                    want_hz = true;
                }
                if s.contains("dh") || s.contains("doornik") {
                    want_dh = true;
                }
            } else if low == "collect" {
                // accepted
            } else {
                return Err(format!("mvtest normality option is not implemented: {opt}"));
            }
        }
        if stats_all {
            want_skew = true;
            want_kurt = true;
            want_hz = true;
            want_dh = true;
        }
        if !want_skew && !want_kurt && !want_hz && !want_dh {
            // Stata 19 default: Doornik-Hansen omnibus test.
            want_dh = true;
        }
        let (names, rows, _u, _f) = complete_matrix(self, &var_part, &qualifiers)?;
        let k = names.len();
        let n = rows.len();
        if n <= k + 1 {
            return Err("insufficient observations".to_string());
        }
        if univariate {
            if !quiet {
                println!("Test for univariate normality");
                println!();
                println!("{:>14} {:>14} {:>14} {:>16} {:>12}", "Variable", "Pr(Skewness)", "Pr(Kurtosis)", "adj chi2(2)", "Prob>chi2");
            }
            let mut umat = zeros(k, 4);
            for j in 0..k {
                let vals: Vec<f64> = rows.iter().map(|r| r[j]).collect();
                let (psk, pku, chi2a, pchi2, _z1, _z2) = univariate_normality(&vals);
                umat[j] = vec![psk, pku, chi2a, pchi2];
                if !quiet {
                    println!(
                        "{:>14} {:>14.4} {:>14.4} {:>16.2} {:>12.4}",
                        names[j], psk, pku, chi2a, pchi2
                    );
                }
            }
            self.r_matrices
                .insert("Utest".to_string(), to_stata_matrix(k, 4, &umat));
        }
        if bivariate {
            if !quiet {
                println!();
                println!("Doornik-Hansen test for bivariate normality");
                println!();
                println!("     {:<28} {:>8} {:>6} {:>12}", "Pair of variables", "chi2", "df", "Prob>chi2");
            }
            let np = k * (k - 1) / 2;
            let mut bmat = zeros(np, 3);
            let mut idx = 0usize;
            for i in 0..k {
                for j in (i + 1)..k {
                    let vals: Vec<Vec<f64>> = rows.iter().map(|r| vec![r[i], r[j]]).collect();
                    let (chi2, df, p, _udh) = doornik_hansen(&vals);
                    bmat[idx] = vec![chi2, df as f64, p];
                    idx += 1;
                    if !quiet {
                        let left = if j == i + 1 {
                            format!("{:<14} {:<14}", names[i], names[j])
                        } else {
                            format!("{:<14} {:<14}", "", names[j])
                        };
                        println!("     {} {:>8.2} {:>6} {:>12.4}", left, chi2, df, p);
                    }
                }
            }
            self.r_matrices
                .insert("Btest".to_string(), to_stata_matrix(np, 3, &bmat));
        }
        // Multivariate tests
        let (mean, cov_u) = moment_mean_cov(&rows);
        let nf = n as f64;
        let cov_n = scale(&cov_u, (nf - 1.0) / nf);
        self.r_results.clear();
        if !quiet {
            println!();
            println!("Test for multivariate normality");
        }
        if want_skew {
            let mskew = mardia_skewness(&rows, &mean, &cov_n);
            let df_skew = (k * (k + 1) * (k + 2)) / 6;
            let z1 = (nf + 1.0) * (k as f64 + 1.0) * (nf + 3.0) / 6.0
                / ((nf + 1.0) * (k as f64 + 1.0) - 6.0)
                * mskew;
            let p_skew = chi2_sf(z1, df_skew as f64);
            if !quiet {
                println!(
                    "     Mardia mSkewness = {:>11.6}      chi2({}) = {:>11.3}   Prob>chi2 = {:>7.4}",
                    mskew, df_skew, z1, p_skew
                );
            }
            self.r_results.insert("mskew".to_string(), Cell::Number(mskew));
            self.r_results.insert("chi2_mskew".to_string(), Cell::Number(z1));
            self.r_results.insert("df_mskew".to_string(), Cell::Number(df_skew as f64));
            self.r_results.insert("p_mskew".to_string(), Cell::Number(p_skew));
            self.r_results.insert("rank_mskew".to_string(), Cell::Number(k as f64));
        }
        if want_kurt {
            let mkurt = mardia_kurtosis(&rows, &mean, &cov_n);
            let z2 = (mkurt - k as f64 * (k as f64 + 2.0)) / (8.0 * k as f64 * (k as f64 + 2.0) / nf).sqrt();
            let chi2_kurt = z2 * z2;
            let p_kurt = chi2_sf(chi2_kurt, 1.0);
            if !quiet {
                println!(
                    "     Mardia mKurtosis = {:>11.5}       chi2(1) = {:>11.3}   Prob>chi2 = {:>7.4}",
                    mkurt, chi2_kurt, p_kurt
                );
            }
            self.r_results.insert("mkurt".to_string(), Cell::Number(mkurt));
            self.r_results.insert("chi2_mkurt".to_string(), Cell::Number(chi2_kurt));
            self.r_results.insert("z_mkurt".to_string(), Cell::Number(z2));
            self.r_results.insert("p_mkurt".to_string(), Cell::Number(p_kurt));
            self.r_results.insert("rank_mkurt".to_string(), Cell::Number(k as f64));
        }
        if want_hz {
            let (hz, p_hz, e_hz, v_hz, z_hz) = henze_zirkler(&rows, &mean, &cov_n);
            if !quiet {
                println!(
                    "     Henze-Zirkler    = {:>11.7}       chi2(1) = {:>11.3}   Prob>chi2 = {:>7.4}",
                    hz, z_hz * z_hz, p_hz
                );
            }
            self.r_results.insert("hz".to_string(), Cell::Number(hz));
            self.r_results.insert("z_hz".to_string(), Cell::Number(z_hz));
            self.r_results.insert("E_hz".to_string(), Cell::Number(e_hz));
            self.r_results.insert("V_hz".to_string(), Cell::Number(v_hz));
            self.r_results.insert("p_hz".to_string(), Cell::Number(p_hz));
            self.r_results.insert("rank_hz".to_string(), Cell::Number(k as f64));
        }
        if want_dh {
            let (dh_chi2, df_dh, p_dh, u_dh) = doornik_hansen(&rows);
            if !quiet {
                println!(
                    "     Doornik-Hansen                       chi2({}) = {:>11.3}   Prob>chi2 = {:>7.4}",
                    df_dh, dh_chi2, p_dh
                );
            }
            self.r_results.insert("chi2_dh".to_string(), Cell::Number(dh_chi2));
            self.r_results.insert("df_dh".to_string(), Cell::Number(df_dh as f64));
            self.r_results.insert("p_dh".to_string(), Cell::Number(p_dh));
            self.r_matrices
                .insert("U_dh".to_string(), to_stata_matrix(k, 4, &u_dh));
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Statistical helper functions
// ---------------------------------------------------------------------------

pub(super) fn moment_mean_cov(rows: &[Vec<f64>]) -> (Vec<f64>, Mat) {
    let p = rows.first().map_or(0, Vec::len);
    let n = rows.len() as f64;
    let mut mean = vec![0.0; p];
    for r in rows {
        for j in 0..p {
            mean[j] += r[j];
        }
    }
    for m in &mut mean {
        *m /= n;
    }
    let mut cov = zeros(p, p);
    for r in rows {
        for i in 0..p {
            let di = r[i] - mean[i];
            for j in 0..p {
                cov[i][j] += di * (r[j] - mean[j]);
            }
        }
    }
    let denom = (n - 1.0).max(1.0);
    for row in cov.iter_mut() {
        for v in row.iter_mut() {
            *v /= denom;
        }
    }
    (mean, cov)
}

pub(super) fn covariance_to_corr(cov: &[Vec<f64>]) -> Mat {
    let k = cov.len();
    let sds: Vec<f64> = (0..k).map(|i| cov[i][i].max(0.0).sqrt()).collect();
    let mut r = zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            r[i][j] = if i == j {
                1.0
            } else if sds[i] > 0.0 && sds[j] > 0.0 {
                cov[i][j] / (sds[i] * sds[j])
            } else {
                0.0
            };
        }
    }
    r
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct QuartetStat {
    pub name: String,
    pub stat: f64,
    pub df1: f64,
    pub df2: f64,
    pub f: f64,
    pub p: f64,
    pub kind: String,
}

/// Compute Wilks, Pillai, Lawley-Hotelling, and Roy statistics and their
/// approximate/exact F transformations.
pub(super) fn manova_quartet(h: &Mat, e: &Mat, p: f64, df_h: f64, df_e: f64) -> (Vec<f64>, Vec<QuartetStat>) {
    let (evals, _) = generalized_eigen_symmetric(h, e);
    let lambdas: Vec<f64> = evals.into_iter().filter(|&v| v > 1e-12).collect();
    let s = p.min(df_h);
    let wilks: f64 = (0..lambdas.len()).map(|i| 1.0 / (1.0 + lambdas[i])).product();
    let pillai: f64 = lambdas.iter().map(|l| l / (1.0 + l)).sum();
    let lh: f64 = lambdas.iter().sum();
    let roy = lambdas.first().copied().unwrap_or(0.0);
    let m = (df_h - p).abs() - 1.0;
    let m = m / 2.0;
    let n = (df_e - p - 1.0) / 2.0;
    let ss = s;
    // Wilks
    let df1_w = p * df_h;
    let t = {
        let num = p * p * df_h * df_h - 4.0;
        let den = p * p + df_h * df_h - 5.0;
        if num == 0.0 || den == 0.0 {
            1.0
        } else {
            (num / den).max(0.0).sqrt()
        }
    };
    let w = df_e + df_h - (p + df_h + 1.0) / 2.0;
    let df2_w = w * t + 1.0 - p * df_h / 2.0;
    let f_w = if wilks > 0.0 {
        ((1.0 - wilks.powf(1.0 / t)) * df2_w) / (wilks.powf(1.0 / t) * df1_w)
    } else {
        f64::INFINITY
    };
    let p_w = f_sf(f_w, df1_w, df2_w);
    let kind_w = if p == 1.0 || p == 2.0 || df_h == 1.0 || df_h == 2.0 {
        "e"
    } else {
        "a"
    };
    // Pillai
    let df1_p = ss * (2.0 * m + ss + 1.0);
    let df2_p = ss * (2.0 * n + ss + 1.0);
    let f_p = ((2.0 * n + ss + 1.0) * pillai) / ((2.0 * m + ss + 1.0) * (ss - pillai));
    let p_p = f_sf(f_p, df1_p, df2_p);
    let kind_p = if ss == 1.0 { "e" } else { "a" };
    // Lawley-Hotelling
    let df1_l = ss * (2.0 * m + ss + 1.0);
    let df2_l = 2.0 * ss * n + 2.0;
    let f_l = 2.0 * (ss * n + 1.0) * lh / (ss * ss * (2.0 * m + ss + 1.0));
    let p_l = f_sf(f_l, df1_l, df2_l);
    let kind_l = if ss == 1.0 { "e" } else { "a" };
    // Roy
    let (df1_r, df2_r, f_r, kind_r) = if p == 1.0 || df_h == 1.0 {
        let d = (df_h - p).abs() + 1.0;
        (
            d,
            df_e - p + 1.0,
            roy * (df_e - p + 1.0) / p,
            "e",
        )
    } else {
        let d = p.max(df_h);
        (
            d,
            df_e - d + df_h,
            roy * (df_e - d + df_h) / d,
            "u",
        )
    };
    let p_r = f_sf(f_r, df1_r, df2_r);
    let stats = vec![
        QuartetStat { name: "W".into(), stat: wilks, df1: df1_w, df2: df2_w, f: f_w, p: p_w, kind: kind_w.into() },
        QuartetStat { name: "P".into(), stat: pillai, df1: df1_p, df2: df2_p, f: f_p, p: p_p, kind: kind_p.into() },
        QuartetStat { name: "L".into(), stat: lh, df1: df1_l, df2: df2_l, f: f_l, p: p_l, kind: kind_l.into() },
        QuartetStat { name: "R".into(), stat: roy, df1: df1_r, df2: df2_r, f: f_r, p: p_r, kind: kind_r.into() },
    ];
    (lambdas, stats)
}

pub(super) fn print_quartet_lines(stats: &[QuartetStat], indent: usize) {
    let names = [
        ("W", "Wilks' lambda"),
        ("P", "Pillai's trace"),
        ("L", "Lawley-Hotelling trace"),
        ("R", "Roy's largest root"),
    ];
    for s in stats {
        let label = names
            .iter()
            .find(|(k, _)| *k == s.name.as_str())
            .map(|(_, l)| *l)
            .unwrap_or(s.name.as_str());
        println!(
            "{}{:<22} {:>9.4} {:>6.1} {:>9.1} {:>11.2} {:>7.4} {}",
            " ".repeat(indent),
            label,
            s.stat,
            s.df1,
            s.df2,
            s.f,
            s.p,
            s.kind
        );
    }
}

impl Interpreter {
    pub(super) fn store_quartet_r(&mut self, stats: &[QuartetStat]) {
        self.r_results.clear();
        for s in stats {
            let key = match s.name.as_str() {
                "W" => "F",
                "P" => "F_P",
                "L" => "F_L",
                "R" => "F_R",
                _ => "F",
            };
            self.r_results
                .insert(key.to_string(), Cell::Number(s.f));
        }
        if let Some(w) = stats.first() {
            self.r_results
                .insert("df_m".to_string(), Cell::Number(w.df1));
            self.r_results
                .insert("df_r".to_string(), Cell::Number(w.df2));
            self.r_results
                .insert("p_F".to_string(), Cell::Number(w.p));
        }
    }
}

fn univariate_normality(vals: &[f64]) -> (f64, f64, f64, f64, f64, f64) {
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / n;
    let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / n;
    let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / n;
    let g1 = m3 / m2.powf(1.5);
    let b2 = m4 / (m2 * m2);
    let y = g1 * (((n + 1.0) * (n + 3.0)) / (6.0 * (n - 2.0))).sqrt();
    let beta2_g1 = (3.0 * (n * n + 27.0 * n - 70.0) * (n + 1.0) * (n + 3.0))
        / ((n - 2.0) * (n + 5.0) * (n + 7.0) * (n + 9.0));
    let w2 = -1.0 + (2.0 * (beta2_g1 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w2.ln()).sqrt();
    let alpha = (2.0 / (w2 - 1.0)).sqrt();
    let ya = y / alpha;
    let z1 = delta * (ya + (ya * ya + 1.0).sqrt()).ln();
    let p_skew = 2.0 * (1.0 - normal_cdf(z1.abs()));
    let e_b2 = 3.0 * (n - 1.0) / (n + 1.0);
    let var_b2 = (24.0 * n * (n - 2.0) * (n - 3.0))
        / ((n + 1.0).powi(2) * (n + 3.0) * (n + 5.0));
    let x_k = (b2 - e_b2) / var_b2.sqrt();
    let sqrt_beta1 = (6.0 * (n * n - 5.0 * n + 2.0) / ((n + 7.0) * (n + 9.0)))
        * ((6.0 * (n + 3.0) * (n + 5.0)) / (n * (n - 2.0) * (n - 3.0))).sqrt();
    let a_k = 6.0
        + (8.0 / sqrt_beta1)
            * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
    let inner = (1.0 - 2.0 / a_k) / (1.0 + x_k * (2.0 / (a_k - 4.0)).sqrt());
    let cbrt_inner = inner.signum() * inner.abs().powf(1.0 / 3.0);
    let z2 = ((1.0 - 2.0 / (9.0 * a_k)) - cbrt_inner) / (2.0 / (9.0 * a_k)).sqrt();
    let p_kurt = 2.0 * (1.0 - normal_cdf(z2.abs()));
    let k2_raw = z1 * z1 + z2 * z2;
    // Royston adjustment
    let ln_p_raw = -0.5 * k2_raw;
    let mut zc = if ln_p_raw < -700.0 {
        (-2.0 * ln_p_raw).sqrt()
    } else {
        -normal_inv_cdf(ln_p_raw.exp().clamp(1e-15, 1.0 - 1e-15))
    };
    if !zc.is_finite() {
        zc = 0.0;
    }
    let lnn = n.ln();
    let zt = 0.55 * n.powf(0.2) - 0.21;
    let a1 = (-5.0 + 3.46 * lnn) * (-1.37 * lnn).exp();
    let b1 = 1.0 + (0.854 - 0.148 * lnn) * (-0.55 * lnn).exp();
    let denom = 1.0 - 2.37 * lnn;
    let a2 = a1 - (2.13 / denom) * zt;
    let b2_r = 2.13 / denom + b1;
    let z_adj = if zc < -1.0 {
        zc
    } else if zc < zt {
        a1 + b1 * zc
    } else {
        a2 + b2_r * zc
    };
    let ln_p_adj = crate::regression::ln_normal_cdf(-z_adj).min(0.0);
    let p_adj = ln_p_adj.exp().clamp(0.0, 1.0);
    let chi2_adj = -2.0 * ln_p_adj;
    (p_skew, p_kurt, chi2_adj, p_adj, z1, z2)
}

fn mardia_skewness(rows: &[Vec<f64>], mean: &[f64], cov: &Mat) -> f64 {
    let k = mean.len();
    let n = rows.len() as f64;
    let inv = inverse(cov).unwrap_or_else(|_| eye(k));
    let mut g = Vec::with_capacity(rows.len());
    for r in rows {
        let d: Vec<f64> = (0..k).map(|j| r[j] - mean[j]).collect();
        g.push(matvec(&inv, &d));
    }
    let mut sum = 0.0;
    for i in 0..rows.len() {
        for j in 0..rows.len() {
            let di: Vec<f64> = (0..k).map(|t| rows[i][t] - mean[t]).collect();
            let q: f64 = di.iter().zip(&g[j]).map(|(a, b)| a * b).sum();
            sum += q.powi(3);
        }
    }
    sum / (n * n)
}

fn mardia_kurtosis(rows: &[Vec<f64>], mean: &[f64], cov: &Mat) -> f64 {
    let k = mean.len();
    let n = rows.len() as f64;
    let inv = inverse(cov).unwrap_or_else(|_| eye(k));
    let mut sum = 0.0;
    for r in rows {
        let d: Vec<f64> = (0..k).map(|j| r[j] - mean[j]).collect();
        let q: f64 = d.iter().zip(&matvec(&inv, &d)).map(|(a, b)| a * b).sum();
        sum += q * q;
    }
    sum / n
}

fn henze_zirkler(rows: &[Vec<f64>], mean: &[f64], cov: &Mat) -> (f64, f64, f64, f64, f64) {
    let k = mean.len();
    let n = rows.len() as f64;
    let inv = inverse(cov).unwrap_or_else(|_| eye(k));
    let beta = (1.0 / (2.0_f64).sqrt())
        * ((n * (2.0 * k as f64 + 1.0)) / 4.0).powf(1.0 / (k as f64 + 4.0));
    let beta2 = beta * beta;
    let mut t1 = 0.0;
    for i in 0..rows.len() {
        for j in 0..rows.len() {
            let d: Vec<f64> = (0..k).map(|t| rows[i][t] - rows[j][t]).collect();
            let q: f64 = d.iter().zip(&matvec(&inv, &d)).map(|(a, b)| a * b).sum();
            t1 += (-0.5 * beta2 * q).exp();
        }
    }
    let mut t2 = 0.0;
    for r in rows {
        let d: Vec<f64> = (0..k).map(|t| r[t] - mean[t]).collect();
        let q: f64 = d.iter().zip(&matvec(&inv, &d)).map(|(a, b)| a * b).sum();
        t2 += (-beta2 * q / (2.0 * (1.0 + beta2))).exp();
    }
    let t = t1 / n
        - 2.0 * (1.0 + beta2).powf(-(k as f64) / 2.0) * t2
        + n * (1.0 + 2.0 * beta2).powf(-(k as f64) / 2.0);
    let e_t = 1.0
        - (1.0 + 2.0 * beta2).powf(-(k as f64) / 2.0)
            * (1.0
                + (k as f64 * beta2) / (1.0 + 2.0 * beta2)
                + (k as f64 * (k as f64 + 2.0) * beta2 * beta2)
                    / (2.0 * (1.0 + 2.0 * beta2).powi(2)));
    let w = (1.0 + beta2) * (1.0 + 3.0 * beta2);
    let var_t = 2.0 * (1.0 + 4.0 * beta2).powf(-(k as f64) / 2.0)
        + 2.0
            * (1.0 + 2.0 * beta2).powf(-(k as f64))
            * (1.0
                + (2.0 * k as f64 * beta2 * beta2) / (1.0 + 2.0 * beta2).powi(2)
                + (3.0 * k as f64 * (k as f64 + 2.0) * beta2.powi(4))
                    / (4.0 * (1.0 + 2.0 * beta2).powi(4)))
        - 4.0
            * w.powf(-(k as f64) / 2.0)
            * (1.0
                + (3.0 * k as f64 * beta2 * beta2) / (2.0 * w)
                + (k as f64 * (k as f64 + 2.0) * beta2.powi(4)) / (2.0 * w * w));
    let vz2 = (1.0 + var_t / (e_t * e_t)).ln().max(0.0);
    let vz = vz2.sqrt();
    let ez = e_t.ln() - vz2 / 2.0;
    let z = (t.ln() - ez) / vz;
    let p = 2.0 * (1.0 - normal_cdf(z.abs()));
    (t, p, e_t, var_t, z)
}

pub(super) fn doornik_hansen(rows: &[Vec<f64>]) -> (f64, usize, f64, Mat) {
    let n = rows.len();
    let k = rows.first().map_or(0, Vec::len);
    if k == 0 || n <= 1 {
        return (0.0, 0, 1.0, zeros(k, 4));
    }
    let (mean, cov_u) = moment_mean_cov(rows);
    let nf = n as f64;
    let cov = scale(&cov_u, (nf - 1.0) / nf);
    let sd: Vec<f64> = (0..k).map(|i| cov[i][i].max(0.0).sqrt()).collect();
    let mut c = zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            c[i][j] = if sd[i] > 0.0 && sd[j] > 0.0 {
                cov[i][j] / (sd[i] * sd[j])
            } else if i == j {
                1.0
            } else {
                0.0
            };
        }
    }
    let (evals, h) = eigen_symmetric(&c);
    // Xdot = Xc * V * H * Lambda^{-1/2} * H'
    // V = diag(1/sd)
    let mut c_inv_sqrt = zeros(k, k);
    for a in 0..k {
        for b in 0..k {
            let mut s = 0.0;
            for j in 0..k {
                let lam = evals[j].max(1e-30).sqrt();
                s += h[a][j] * h[b][j] / lam;
            }
            c_inv_sqrt[a][b] = s;
        }
    }
    let mut u = zeros(k, 4);
    let mut chi2 = 0.0;
    let nf = n as f64;
    for j in 0..k {
        let mut y = vec![0.0; n];
        for (ri, r) in rows.iter().enumerate() {
            let mut s = 0.0;
            for t in 0..k {
                let z = (r[t] - mean[t]) / sd[t].max(1e-30);
                s += z * c_inv_sqrt[t][j];
            }
            y[ri] = s;
        }
        let m2 = 1.0;
        let m3 = y.iter().map(|v| v.powi(3)).sum::<f64>() / nf;
        let m4 = y.iter().map(|v| v.powi(4)).sum::<f64>() / nf;
        let b1 = m3 * m3;
        let sqrt_b1 = m3;
        let b2 = m4 / m2;
        // skewness z1 (D'Agostino 1970, matching Stata 19 [MV] mvtest normality)
        let beta2 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
            / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
        let omega2 = -1.0 + (2.0 * (beta2 - 1.0)).sqrt();
        let y_skew = sqrt_b1
            * ((omega2 - 1.0) * (nf + 1.0) * (nf + 3.0) / (12.0 * (nf - 2.0))).sqrt();
        let delta = (0.5 * omega2.ln()).sqrt().recip();
        let z1 = delta * (y_skew + (y_skew * y_skew + 1.0).sqrt()).ln();
        // kurtosis z2 (Doornik-Hansen formulas)
        let f = (nf + 5.0) * (nf + 7.0)
            * (nf.powi(3) + 37.0 * nf * nf + 11.0 * nf - 313.0)
            / (12.0 * (nf - 3.0) * (nf + 1.0) * (nf * nf + 15.0 * nf - 4.0));
        let dlt = (nf - 3.0) * (nf + 1.0) * (nf * nf + 15.0 * nf - 4.0);
        let cc = (nf - 7.0) * (nf + 5.0) * (nf + 7.0) * (nf * nf + 2.0 * nf - 5.0) / (6.0 * dlt);
        let aa = (nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf * nf + 27.0 * nf - 70.0) / (6.0 * dlt);
        let alpha2 = aa + b1 * cc;
        let chi = 2.0 * f * (b2 - 1.0 - b1);
        let z2 = (9.0 * alpha2).sqrt()
            * ((chi / (2.0 * alpha2)).max(0.0).powf(1.0 / 3.0) - 1.0 + 1.0 / (9.0 * alpha2));
        u[j] = vec![sqrt_b1, b2, z1, z2];
        chi2 += z1 * z1 + z2 * z2;
    }
    let df = 2 * k;
    let p = chi2_sf(chi2, df as f64);
    (chi2, df, p, u)
}

// ---------------------------------------------------------------------------
// Rotation and plot adapters
// ---------------------------------------------------------------------------

pub(super) fn save_mv_svg(interp: &mut Interpreter, svg: String, options: &str, quiet: bool) -> Result<(), String> {
    let opts = split_option_tokens(options);
    for opt in &opts {
        if let Some(nm) = parse_paren_option(opt, &["name"]) {
            let (nstr, _) = split_comma(&nm);
            let key = strip_quotes(nstr.trim()).to_string();
            if !key.is_empty() {
                interp.named_graphs.insert(key, svg.clone());
            }
        }
        if let Some(sv) = parse_paren_option(opt, &["saving"]) {
            let (fname, fopts) = split_comma(&sv);
            let fname = strip_quotes(fname.trim());
            let replace = fopts.to_ascii_lowercase().contains("replace");
            let mut path = interp.resolve_path(fname)?;
            if path.extension().is_none() {
                path.set_extension("svg");
            }
            if path.exists() && !replace {
                return Err(rc_err(
                    602,
                    format!("file {} already exists; specify replace", path.display()),
                ));
            }
            if let Some(p) = path.parent() {
                if !p.as_os_str().is_empty() {
                    let _ = std::fs::create_dir_all(p);
                }
            }
            std::fs::write(&path, &svg)
                .map_err(|e| format!("could not write {}: {e}", path.display()))?;
            if !quiet {
                println!("(file {} written in SVG format)", path.display());
            }
        }
    }
    interp.last_graph_svg = Some(svg);
    Ok(())
}

fn opt_title(options: &str, default_title: &str) -> String {
    for opt in split_option_tokens(options) {
        if let Some(t) = parse_paren_option(&opt, &["title"]) {
            let s = strip_quotes(t.trim());
            if !s.is_empty() {
                return s.to_string();
            }
        }
    }
    default_title.to_string()
}

fn opt_subtitle(options: &str) -> String {
    for opt in split_option_tokens(options) {
        if let Some(t) = parse_paren_option(&opt, &["subtitle"]) {
            return strip_quotes(t.trim()).to_string();
        }
    }
    String::new()
}

fn opt_dim_pair(options: &str, default: (usize, usize)) -> (usize, usize) {
    for opt in split_option_tokens(options) {
        if let Some(inner) = parse_paren_option(&opt, &["dim", "dimensions", "components", "factors"]) {
            let nums: Vec<usize> = inner
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter_map(|t| t.trim().parse::<usize>().ok())
                .collect();
            if nums.len() >= 2 {
                return (nums[0].max(1) - 1, nums[1].max(1) - 1);
            } else if nums.len() == 1 {
                return (0, nums[0].max(2) - 1);
            }
        }
    }
    default
}

pub(super) fn exec_mv_plot(interp: &mut Interpreter, name: &str, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let opt_low = options.to_ascii_lowercase();
    let sub = opt_subtitle(options);
    let low_name = name.to_ascii_lowercase();

    let svg = match low_name.as_str() {
        "screeplot" | "scree" => {
            let opt_toks = split_option_tokens(options);
            let show_mean = opt_low.contains("mean");
            let mut ci_method: Option<&str> = None;
            let mut ci_table = false;
            let mut ci_level = interp.level.clamp(10.0, 99.99);
            let mut ci_reps: usize = 200;
            let mut ci_seed: Option<u64> = None;
            let mut ci_n_opt: Option<usize> = None;
            for opt in &opt_toks {
                let ol = opt.to_ascii_lowercase();
                if ol == "ci" {
                    ci_method = Some("asymptotic");
                } else if let Some(inner) = parse_paren_option(opt, &["ci"]) {
                    ci_method = Some("asymptotic");
                    for sub_tok in split_option_tokens(&inner) {
                        let sl = sub_tok.to_ascii_lowercase();
                        if sl.starts_with("asympt") {
                            ci_method = Some("asymptotic");
                        } else if sl.starts_with("hetero") {
                            ci_method = Some("heteroskedastic");
                        } else if sl.starts_with("homo") {
                            ci_method = Some("homoskedastic");
                        } else if sl == "table" || sl == "tab" {
                            ci_table = true;
                        } else if let Some(lv) = parse_paren_option(&sub_tok, &["level", "lev"]) {
                            if let Ok(v) = lv.trim().parse::<f64>() {
                                ci_level = v.clamp(10.0, 99.99);
                            }
                        } else if let Some(rp) = parse_paren_option(&sub_tok, &["reps", "rep"]) {
                            if let Ok(v) = rp.trim().parse::<usize>() {
                                ci_reps = v.max(2);
                            }
                        } else if let Some(sd) = parse_paren_option(&sub_tok, &["seed"]) {
                            if let Ok(v) = sd.trim().parse::<u64>() {
                                ci_seed = Some(v);
                            }
                        } else if let Some(nv) = parse_paren_option(&sub_tok, &["n"]) {
                            if let Ok(v) = nv.trim().parse::<usize>() {
                                ci_n_opt = Some(v.max(2));
                            }
                        }
                    }
                } else if let Some(nv) = parse_paren_option(opt, &["n"]) {
                    if let Ok(v) = nv.trim().parse::<usize>() {
                        ci_n_opt = Some(v.max(2));
                    }
                } else if ol == "table" || ol == "tab" {
                    ci_table = true;
                }
            }
            let mspec = main.trim();
            let from_matrix = !mspec.is_empty();
            let evals: Vec<f64> = if !mspec.is_empty() {
                let raw = parse_matrix_arg(interp, mspec)?;
                if raw.len() == 1 {
                    raw[0].clone()
                } else {
                    raw.iter().map(|r| r.first().copied().unwrap_or(0.0)).collect()
                }
            } else if let Some(ev) = interp.e_matrices.get("Ev").or_else(|| interp.e_matrices.get("ev")).or_else(|| interp.e_matrices.get("Sv")) {
                ev.data.clone()
            } else if let Some(ref f) = interp.mv_state.last_pca {
                f.evals.clone()
            } else if let Some(ref f) = interp.mv_state.last_factor_fit {
                f.evals.clone()
            } else if let Some(ref f) = interp.mv_state.last_ca {
                f.sing.clone()
            } else if let Some(ref f) = interp.mv_state.last_mca {
                f.ev.clone()
            } else if let Some(ref f) = interp.mv_state.last_mds {
                f.eigvals.clone()
            } else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let p_all = evals.len();
            let n_obs = if from_matrix {
                ci_n_opt.unwrap_or(100).max(2)
            } else {
                ci_n_opt
                    .or_else(|| {
                        interp
                            .e_results
                            .get("N")
                            .and_then(|c| c.as_number())
                            .map(|v| v.round().max(1.0) as usize)
                    })
                    .or_else(|| interp.mv_state.last_pca.as_ref().map(|f| f.n_obs))
                    .or_else(|| interp.mv_state.last_factor_fit.as_ref().map(|f| f.n_obs))
                    .unwrap_or(100)
                    .max(2)
            };
            let ctype = if from_matrix {
                "covariance".to_string()
            } else {
                interp
                    .e_results
                    .get("Ctype")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.to_ascii_lowercase()),
                        _ => None,
                    })
                    .or_else(|| {
                        interp.mv_state.last_pca.as_ref().map(|f| {
                            if f.correlation { "correlation".into() } else { "covariance".into() }
                        })
                    })
                    .unwrap_or_else(|| "correlation".to_string())
            };
            let mut rng_state_str: Option<String> = None;
            let mut ci_bands: Option<Vec<(f64, f64)>> = ci_method.map(|cm| match cm {
                "asymptotic" => {
                    if ctype == "correlation" && !quiet {
                        println!("(caution is advised in interpreting an asymptotic theory-based confidence");
                        println!(" interval of eigenvalues of a correlation matrix)");
                    }
                    let z = crate::gs::math::invnormal(0.5 + ci_level / 200.0);
                    let delta = z * (2.0 / n_obs as f64).sqrt();
                    evals
                        .iter()
                        .map(|&ev| {
                            let ev_pos = ev.max(0.0);
                            (ev_pos * (-delta).exp(), ev_pos * delta.exp())
                        })
                        .collect()
                }
                mode => {
                    if let Some(s) = ci_seed {
                        interp.rng_state.borrow_mut().reseed(s);
                    }
                    rng_state_str = Some(interp.rng_state.borrow().to_state_string());
                    let is_corr = ctype == "correlation";
                    let is_homo = mode == "homoskedastic";
                    let mean_ev = if p_all > 0 {
                        evals.iter().sum::<f64>() / p_all as f64
                    } else {
                        1.0
                    };
                    // Generating matrix L such that X = Z * L' has population covariance Sigma.
                    let sqrt_cov_full: Option<Vec<Vec<f64>>> = if !from_matrix && !is_homo && is_corr {
                        let c_opt: Option<Mat> = interp
                            .mv_state
                            .last_pca
                            .as_ref()
                            .filter(|f| f.corr_cov.len() == p_all)
                            .map(|f| f.corr_cov.clone())
                            .or_else(|| {
                                interp.e_matrices.get("C").filter(|m| m.rows == p_all && m.cols == p_all).map(|m| {
                                    (0..p_all)
                                        .map(|i| (0..p_all).map(|j| m.data[i * p_all + j]).collect())
                                        .collect()
                                })
                            });
                        c_opt.map(|c_mat| {
                            let (lam, v) = crate::mv::eigen_symmetric(&c_mat);
                            let mut sc = zeros(p_all, p_all);
                            for i in 0..p_all {
                                for j in 0..p_all {
                                    let mut s = 0.0;
                                    for k in 0..p_all {
                                        s += v[i][k] * lam[k].max(0.0).sqrt() * v[j][k];
                                    }
                                    sc[i][j] = s;
                                }
                            }
                            sc
                        })
                    } else {
                        None
                    };
                    let diag_sd: Vec<f64> = if is_homo {
                        vec![mean_ev.max(0.0).sqrt(); p_all]
                    } else {
                        evals.iter().map(|&ev| ev.max(0.0).sqrt()).collect()
                    };
                    let mut boot_evs: Vec<Vec<f64>> = vec![Vec::with_capacity(ci_reps); p_all];
                    let mut spare_norm: Option<f64> = None;
                    let mut next_std_normal = |rng: &std::cell::RefCell<crate::rng::Mt64>| -> f64 {
                        if let Some(z) = spare_norm.take() {
                            return z;
                        }
                        let mut r = rng.borrow_mut();
                        let u1 = ((r.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).max(1e-300);
                        let u2 = (r.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                        let rad = (-2.0 * u1.ln()).sqrt();
                        let theta = std::f64::consts::TAU * u2;
                        spare_norm = Some(rad * theta.sin());
                        rad * theta.cos()
                    };
                    let mut row_z = vec![0.0; p_all];
                    let mut row_x = vec![0.0; p_all];
                    let mut means = vec![0.0; p_all];
                    let mut sum_xx = vec![vec![0.0; p_all]; p_all];
                    let denom = (n_obs.saturating_sub(1)).max(1) as f64;
                    let inv_n = 1.0 / n_obs as f64;
                    for _rep in 0..ci_reps {
                        means.fill(0.0);
                        for r in &mut sum_xx {
                            r.fill(0.0);
                        }
                        for _obs in 0..n_obs {
                            for j in 0..p_all {
                                row_z[j] = next_std_normal(&interp.rng_state);
                            }
                            if let Some(ref sc) = sqrt_cov_full {
                                for i in 0..p_all {
                                    let mut s = 0.0;
                                    for j in 0..p_all {
                                        s += sc[i][j] * row_z[j];
                                    }
                                    row_x[i] = s;
                                }
                            } else {
                                for i in 0..p_all {
                                    row_x[i] = diag_sd[i] * row_z[i];
                                }
                            }
                            for i in 0..p_all {
                                let xi = row_x[i];
                                means[i] += xi;
                                for j in i..p_all {
                                    sum_xx[i][j] += xi * row_x[j];
                                }
                            }
                        }
                        let mut sample_m = zeros(p_all, p_all);
                        for i in 0..p_all {
                            means[i] *= inv_n;
                        }
                        let mut sds = vec![1.0; p_all];
                        for i in 0..p_all {
                            for j in i..p_all {
                                let c = (sum_xx[i][j] - n_obs as f64 * means[i] * means[j]) / denom;
                                sample_m[i][j] = c;
                                sample_m[j][i] = c;
                            }
                            sds[i] = sample_m[i][i].max(0.0).sqrt();
                        }
                        if is_corr {
                            for i in 0..p_all {
                                for j in 0..p_all {
                                    if i == j {
                                        sample_m[i][j] = 1.0;
                                    } else if sds[i] > 1e-15 && sds[j] > 1e-15 {
                                        sample_m[i][j] /= sds[i] * sds[j];
                                    } else {
                                        sample_m[i][j] = 0.0;
                                    }
                                }
                            }
                        }
                        let (ev_b, _) = crate::mv::eigen_symmetric(&sample_m);
                        for k in 0..p_all {
                            boot_evs[k].push(ev_b[k].max(0.0));
                        }
                    }
                    let p_lo = (1.0 - ci_level / 100.0) / 2.0;
                    let p_hi = 1.0 - p_lo;
                    let pct = |sorted: &[f64], pq: f64| -> f64 {
                        if sorted.is_empty() {
                            return 0.0;
                        }
                        let pos = pq * (sorted.len() - 1) as f64;
                        let lo_i = pos.floor() as usize;
                        let hi_i = pos.ceil() as usize;
                        let frac = pos - lo_i as f64;
                        sorted[lo_i] * (1.0 - frac) + sorted[hi_i] * frac
                    };
                    boot_evs
                        .iter_mut()
                        .map(|v| {
                            v.sort_by(|a, b| a.total_cmp(b));
                            (pct(v, p_lo), pct(v, p_hi))
                        })
                        .collect()
                }
            });
            let title = opt_title(options, "Scree plot of eigenvalues");
            let mut ev_use = evals;
            if let Some(ne) = opt_toks.iter().find_map(|o| parse_paren_option(o, &["neigen"])) {
                if let Ok(k) = ne.trim().parse::<usize>() {
                    let k = k.max(1);
                    ev_use.truncate(k);
                    if let Some(ref mut b) = ci_bands {
                        b.truncate(k);
                    }
                }
            }
            let k_out = ev_use.len();
            let comp_names: Vec<String> = (1..=k_out).map(|i| format!("Comp{i}")).collect();
            if ci_table && ci_bands.is_some() && !quiet {
                let bands = ci_bands.as_ref().unwrap();
                println!("                                    eigval            low       high");
                println!();
                for i in 0..k_out {
                    println!(
                        "          {:<12}          {:>10.6}     {:>10.6} {:>10.6}",
                        comp_names[i], ev_use[i], bands[i].0, bands[i].1
                    );
                }
                println!();
            }
            interp.r_results.clear();
            interp.r_matrices.clear();
            let mut ev_mat = StataMatrix::new(1, k_out, ev_use.clone());
            ev_mat.row_names = vec!["eigval".to_string()];
            ev_mat.col_names = comp_names.clone();
            interp.r_matrices.insert("eigvals".to_string(), ev_mat);
            interp.r_results.insert("Ctype".to_string(), Cell::String(ctype));
            if let (Some(cm), Some(ref bands)) = (ci_method, &ci_bands) {
                interp.r_results.insert("level".to_string(), Cell::Number(ci_level));
                interp.r_results.insert("ci".to_string(), Cell::String(cm.to_string()));
                if let Some(rs) = rng_state_str {
                    interp.r_results.insert("rngstate".to_string(), Cell::String(rs));
                }
                let mut civ_data = Vec::with_capacity(2 * k_out);
                for &(lo, _) in bands {
                    civ_data.push(lo);
                }
                for &(_, hi) in bands {
                    civ_data.push(hi);
                }
                let mut civ_mat = StataMatrix::new(2, k_out, civ_data);
                civ_mat.row_names = vec!["low".to_string(), "high".to_string()];
                civ_mat.col_names = comp_names;
                interp.r_matrices.insert("civals".to_string(), civ_mat);
            }
            crate::mv_plots::render_screeplot(&ev_use, &title, &sub, show_mean, ci_bands.as_deref())
        }
        "loadingplot" => {
            let norot = opt_low.contains("norot");
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let (mat, labels, default_title): (Mat, Vec<String>, &str) = if let Some(ref f) = interp.mv_state.last_pca {
                let m = if !norot {
                    f.rot_l.clone().unwrap_or_else(|| {
                        let k = f.f_retained.max(1);
                        f.evecs.iter().map(|r| r.iter().copied().take(k).collect()).collect()
                    })
                } else {
                    let k = f.f_retained.max(1);
                    f.evecs.iter().map(|r| r.iter().copied().take(k).collect()).collect()
                };
                (m, f.names.clone(), "Component loadings")
            } else if let Some(ref f) = interp.mv_state.last_factor_fit {
                (f.active_l(norot).clone(), f.names.clone(), "Factor loadings")
            } else if let Some(ref f) = interp.mv_state.last_discrim {
                if f.loadings_std.first().is_none_or(Vec::is_empty) {
                    return Err(rc_err(301, "last estimates do not contain discriminant loadings"));
                }
                (f.loadings_std.clone(), f.names.clone(), "Discriminant loadings")
            } else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let k = mat.first().map_or(0, Vec::len);
            let i1 = d1.min(k.saturating_sub(1));
            let i2 = d2.min(k.saturating_sub(1));
            let pts: Vec<(f64, f64, String, usize)> = mat
                .iter()
                .enumerate()
                .map(|(i, row)| (row.get(i1).copied().unwrap_or(0.0), row.get(i2).copied().unwrap_or(0.0), labels[i].clone(), 0))
                .collect();
            let title = opt_title(options, default_title);
            crate::mv_plots::render_scatter_2d(&title, &sub, &format!("Dimension {}", i1 + 1), &format!("Dimension {}", i2 + 1), &pts, &[], 50, true)
        }
        "scoreplot" => {
            let norot = opt_low.contains("norot");
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
            let (pts, default_title) = if let Some(ref f) = interp.mv_state.last_pca {
                let lmat = if !norot {
                    f.rot_l.clone().unwrap_or_else(|| f.evecs.iter().map(|r| r.iter().copied().take(f.f_retained.max(1)).collect()).collect())
                } else {
                    f.evecs.iter().map(|r| r.iter().copied().take(f.f_retained.max(1)).collect()).collect()
                };
                // Use Stata's OLS projection weights B = L (L'L)^+ (matches `predict` for both orthogonal and oblique rotations).
                let (ltl_inv, _) = super::mv_models::pinv_symmetric(&matmul(&transpose(&lmat), &lmat));
                let b_score = matmul(&lmat, &ltl_inv);
                let cols: Vec<usize> = f.names.iter().filter_map(|nm| ds.column_index(nm).ok()).collect();
                let k = b_score.first().map_or(0, Vec::len);
                let i1 = d1.min(k.saturating_sub(1));
                let i2 = d2.min(k.saturating_sub(1));
                let mut pts = Vec::new();
                for (ri, row) in ds.rows.iter().enumerate() {
                    let mut x = Vec::with_capacity(cols.len());
                    let mut ok = true;
                    for (j, &c) in cols.iter().enumerate() {
                        if let Some(v) = row[c].as_number() {
                            let z = if f.correlation && f.sds[j] > 0.0 { (v - f.means[j]) / f.sds[j] } else { v - f.means[j] };
                            x.push(z);
                        } else {
                            ok = false; break;
                        }
                    }
                    if ok && x.len() == b_score.len() {
                        let s1: f64 = (0..x.len()).map(|j| x[j] * b_score[j][i1]).sum();
                        let s2: f64 = (0..x.len()).map(|j| x[j] * b_score[j][i2]).sum();
                        pts.push((s1, s2, format!("{}", ri + 1), 0));
                    }
                }
                (pts, "Score plot")
            } else if let Some(ref f) = interp.mv_state.last_factor_fit {
                let score_mode = if opt_low.contains("bart") { "bartlett" } else { "regression" };
                let wmat = super::mv_factor::compute_scoring_matrix(f, score_mode, norot)?;
                let cols: Vec<usize> = f.names.iter().filter_map(|nm| ds.column_index(nm).ok()).collect();
                let k = wmat.first().map_or(0, Vec::len);
                let i1 = d1.min(k.saturating_sub(1));
                let i2 = d2.min(k.saturating_sub(1));
                let mut pts = Vec::new();
                for (ri, row) in ds.rows.iter().enumerate() {
                    let mut x = Vec::with_capacity(cols.len());
                    let mut ok = true;
                    for (j, &c) in cols.iter().enumerate() {
                        if let Some(v) = row[c].as_number() {
                            x.push(if f.sds[j] > 0.0 { (v - f.means[j]) / f.sds[j] } else { 0.0 });
                        } else {
                            ok = false; break;
                        }
                    }
                    if ok && x.len() == wmat.len() {
                        let s1: f64 = (0..x.len()).map(|j| x[j] * wmat[j][i1]).sum();
                        let s2: f64 = (0..x.len()).map(|j| x[j] * wmat[j][i2]).sum();
                        pts.push((s1, s2, format!("{}", ri + 1), 0));
                    }
                }
                (pts, "Score plot (factor)")
            } else if let Some(ref f) = interp.mv_state.last_discrim {
                if f.canon_corr.is_empty() {
                    return Err(rc_err(301, "last estimates do not contain canonical scores"));
                }
                let k = f.canon_corr.len();
                let i1 = d1.min(k.saturating_sub(1));
                let i2 = d2.min(k.saturating_sub(1));
                let pts: Vec<(f64, f64, String, usize)> = f.train_rows
                    .iter()
                    .enumerate()
                    .map(|(i, x)| {
                        let s1 = f.canon_const[i1] + (0..x.len()).map(|j| x[j] * f.loadings_unstd[j][i1]).sum::<f64>();
                        let s2 = f.canon_const[i2] + (0..x.len()).map(|j| x[j] * f.loadings_unstd[j][i2]).sum::<f64>();
                        let g = f.train_groups[i];
                        (s1, s2, String::new(), g)
                    })
                    .collect();
                (pts, "Canonical score plot")
            } else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let title = opt_title(options, default_title);
            crate::mv_plots::render_scatter_2d(&title, &sub, &format!("Dimension {}", d1 + 1), &format!("Dimension {}", d2 + 1), &pts, &[], 20, true)
        }
        "biplot" => {
            let (var_part, qualifiers) = split_qualifiers(main)?;
            let (names, rows, used, _ds_n) = complete_matrix(interp, &var_part, &qualifiers)?;
            let n = rows.len();
            let p = names.len();
            if n < 2 || p < 2 {
                return Err(rc_err(2001, "biplot requires at least 2 observations and 2 variables"));
            }
            let use_std = opt_low.contains("std");
            let use_mahal = opt_low.contains("mahal");
            let show_table = opt_low.contains("table");
            let xneg = opt_low.contains("xneg");
            let yneg = opt_low.contains("yneg");
            let negcol = split_option_tokens(options).iter().any(|o| {
                let l = o.to_ascii_lowercase();
                l == "negcol" || l == "negco"
            });
            let mut alpha = if use_mahal { 0.0_f64 } else { 0.5_f64 };
            let mut stretch = 1.0_f64;
            let mut rowlabel_var: Option<String> = None;
            let mut gen_vars: Vec<String> = Vec::new();
            for opt in split_option_tokens(options) {
                if let Some(a) = parse_paren_option(&opt, &["alpha"]) {
                    if !use_mahal {
                        if let Ok(v) = a.trim().parse::<f64>() { alpha = v.clamp(0.0, 1.0); }
                    }
                } else if let Some(sv) = parse_paren_option(&opt, &["stretch", "stret"]) {
                    if let Ok(v) = sv.trim().parse::<f64>() { stretch = v; }
                } else if let Some(lv) = parse_paren_option(&opt, &["rowlabel", "rowl"]) {
                    rowlabel_var = Some(lv.trim().to_string());
                } else if let Some(gv) = parse_paren_option(&opt, &["generate", "gen"]) {
                    gen_vars = split_names(&gv);
                }
            }
            let row_labels: Vec<String> = if let (Some(ds), Some(lv)) = (interp.dataset.as_ref(), rowlabel_var.as_deref()) {
                if let Ok(col) = ds.column_index(lv) {
                    used.iter()
                        .enumerate()
                        .filter(|(_, &u)| u)
                        .map(|(r, _)| match ds.rows[r].get(col) {
                            Some(Cell::String(s)) => s.trim().to_string(),
                            Some(Cell::Number(v)) => format!("{v}"),
                            _ => format!("{}", r + 1),
                        })
                        .collect()
                } else {
                    (1..=n).map(|i| format!("{i}")).collect()
                }
            } else {
                (1..=n).map(|i| format!("{i}")).collect()
            };
            let (means, cov) = moment_mean_cov(&rows);
            let sds: Vec<f64> = (0..p).map(|j| cov[j][j].max(0.0).sqrt()).collect();
            let mut xmat = zeros(n, p);
            for i in 0..n {
                for j in 0..p {
                    xmat[i][j] = if use_std && sds[j] > 0.0 {
                        (rows[i][j] - means[j]) / sds[j]
                    } else {
                        rows[i][j] - means[j]
                    };
                }
            }
            let (u, s, vt) = crate::mv::svd_rect(&xmat);
            let v = transpose(&vt);
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let k = s.len();
            let i1 = d1.min(k.saturating_sub(1));
            let i2 = d2.min(k.saturating_sub(1));
            let total_s2: f64 = s.iter().map(|v| v * v).sum::<f64>().max(1e-30);
            let rho1 = (s[i1] * s[i1]) / total_s2;
            let rho2 = (s[i2] * s[i2]) / total_s2;
            let rho = rho1 + rho2;
            let norow = opt_low.contains("norow");
            let nocol = opt_low.contains("nocol");
            let sx = if xneg { -1.0 } else { 1.0 };
            let sy = if yneg { -1.0 } else { 1.0 };
            let m_scale = if use_mahal { ((n - 1) as f64).sqrt() } else { 1.0 };
            let su1 = s[i1].powf(alpha) * m_scale;
            let su2 = s[i2].powf(alpha) * m_scale;
            let sv1 = s[i1].powf(1.0 - alpha) / m_scale;
            let sv2 = s[i2].powf(1.0 - alpha) / m_scale;
            let mut u_mat = zeros(n, 2);
            let mut v_mat = zeros(p, 2);
            let mut vs_mat = zeros(p, 2);
            let mut pts = Vec::new();
            for i in 0..n {
                let ux = sx * u[i][i1] * su1;
                let uy = sy * u[i][i2] * su2;
                u_mat[i][0] = ux;
                u_mat[i][1] = uy;
                if !norow {
                    pts.push((ux, uy, row_labels[i].clone(), 0));
                }
            }
            let mut arrows = Vec::new();
            for j in 0..p {
                let vx = sx * v[j][i1] * sv1;
                let vy = sy * v[j][i2] * sv2;
                v_mat[j][0] = vx;
                v_mat[j][1] = vy;
                vs_mat[j][0] = vx * stretch;
                vs_mat[j][1] = vy * stretch;
                if !nocol {
                    arrows.push((vx * stretch, vy * stretch, names[j].clone()));
                    if negcol {
                        arrows.push((-vx * stretch, -vy * stretch, format!("-{}", names[j])));
                    }
                }
            }
            if gen_vars.len() >= 2 {
                let nrows = interp.dataset.as_ref().map_or(0, |d| d.row_count());
                let mut gx = vec![Cell::Missing; nrows];
                let mut gy = vec![Cell::Missing; nrows];
                let mut pos = 0usize;
                for (r, &is_u) in used.iter().enumerate() {
                    if is_u && pos < n {
                        gx[r] = Cell::Number(u_mat[pos][0]);
                        gy[r] = Cell::Number(u_mat[pos][1]);
                        pos += 1;
                    }
                }
                put_variable(interp, &gen_vars[0], VariableType::Float, gx)?;
                put_variable(interp, &gen_vars[1], VariableType::Float, gy)?;
            }
            if show_table && !quiet {
                println!("Biplot coordinates (N = {n}, alpha = {alpha:.4}, stretch = {stretch:.4})");
                println!("  Explained variance: dim{} = {:.4}, dim{} = {:.4}, total = {:.4}", i1 + 1, rho1, i2 + 1, rho2, rho);
                println!("Variables:");
                for j in 0..p {
                    println!("  {:>16}  {:>10.4}  {:>10.4}", names[j], v_mat[j][0], v_mat[j][1]);
                }
            }
            interp.r_results.insert("rho1".into(), Cell::Number(rho1));
            interp.r_results.insert("rho2".into(), Cell::Number(rho2));
            interp.r_results.insert("rho".into(), Cell::Number(rho));
            interp.r_results.insert("alpha".into(), Cell::Number(alpha));
            interp.r_results.insert("N".into(), Cell::Number(n as f64));
            let dnames = vec![format!("dim{}", i1 + 1), format!("dim{}", i2 + 1)];
            let mut u_sm = to_stata_matrix(n, 2, &u_mat);
            u_sm.row_names = row_labels;
            u_sm.col_names = dnames.clone();
            let mut v_sm = to_stata_matrix(p, 2, &v_mat);
            v_sm.row_names = names.clone();
            v_sm.col_names = dnames.clone();
            let mut vs_sm = to_stata_matrix(p, 2, &vs_mat);
            vs_sm.row_names = names.clone();
            vs_sm.col_names = dnames;
            interp.r_matrices.insert("U".into(), u_sm);
            interp.r_matrices.insert("V".into(), v_sm);
            interp.r_matrices.insert("Vstretch".into(), vs_sm);
            let title = opt_title(options, "Biplot");
            crate::mv_plots::render_scatter_2d(&title, &sub, &format!("Dimension {}", i1 + 1), &format!("Dimension {}", i2 + 1), &pts, &arrows, 25, true)
        }
        "cabiplot" => {
            let f = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let i1 = d1.min(f.dim.saturating_sub(1));
            let i2 = d2.min(f.dim.saturating_sub(1));
            let mut pts = Vec::new();
            if !opt_low.contains("norow") {
                for (i, nm) in f.row_names.iter().enumerate() {
                    pts.push((f.row_coord[i][i1], f.row_coord[i][i2], nm.clone(), 0));
                }
            }
            if !opt_low.contains("nocol") {
                for (j, nm) in f.col_names.iter().enumerate() {
                    pts.push((f.col_coord[j][i1], f.col_coord[j][i2], nm.clone(), 1));
                }
            }
            let title = opt_title(options, "Correspondence analysis biplot");
            crate::mv_plots::render_scatter_2d(&title, &sub, &format!("Dimension {}", i1 + 1), &format!("Dimension {}", i2 + 1), &pts, &[], 60, true)
        }
        "caprojection" => {
            let f = interp.mv_state.last_ca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mut coords = Vec::new();
            let mut labels = Vec::new();
            let mut groups = Vec::new();
            for (i, nm) in f.row_names.iter().enumerate() {
                coords.push(f.row_coord[i].clone());
                labels.push(nm.clone());
                groups.push(0);
            }
            for (j, nm) in f.col_names.iter().enumerate() {
                coords.push(f.col_coord[j].clone());
                labels.push(nm.clone());
                groups.push(1);
            }
            let title = opt_title(options, "CA dimension projection plot");
            crate::mv_plots::render_projection_plot(&title, &sub, &coords, &labels, &groups)
        }
        "mcaplot" => {
            let f = interp.mv_state.last_mca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let i1 = d1.min(f.dim.saturating_sub(1));
            let i2 = d2.min(f.dim.saturating_sub(1));
            let mut pts: Vec<(f64, f64, String, usize)> = f.cat_names
                .iter()
                .enumerate()
                .map(|(i, nm)| (f.coord[i][i1], f.coord[i][i2], nm.clone(), f.cat_var[i]))
                .collect();
            let base_g = f.names.len();
            for (i, nm) in f.supp_cat_names.iter().enumerate() {
                pts.push((f.supp_coord[i][i1], f.supp_coord[i][i2], nm.clone(), base_g + f.supp_cat_var[i]));
            }
            let title = opt_title(options, "MCA coordinate plot");
            crate::mv_plots::render_scatter_2d(&title, &sub, &format!("Dimension {}", i1 + 1), &format!("Dimension {}", i2 + 1), &pts, &[], 80, true)
        }
        "mcaprojection" => {
            let f = interp.mv_state.last_mca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mut coords = f.coord.clone();
            let mut labels = f.cat_names.clone();
            let mut groups = f.cat_var.clone();
            let base_g = f.names.len();
            for (i, nm) in f.supp_cat_names.iter().enumerate() {
                coords.push(f.supp_coord[i].clone());
                labels.push(nm.clone());
                groups.push(base_g + f.supp_cat_var[i]);
            }
            let title = opt_title(options, "MCA dimension projection plot");
            crate::mv_plots::render_projection_plot(&title, &sub, &coords, &labels, &groups)
        }
        "mdsconfig" => {
            let f = interp.mv_state.last_mds.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let i1 = d1.min(f.dim.saturating_sub(1));
            let i2 = d2.min(f.dim.saturating_sub(1));
            let sx = if opt_low.contains("xneg") { -1.0 } else { 1.0 };
            let sy = if opt_low.contains("yneg") { -1.0 } else { 1.0 };
            let pts: Vec<(f64, f64, String, usize)> = (0..f.n)
                .map(|i| (sx * f.config[i][i1], sy * f.config[i][i2], f.obs_names[i].clone(), 0))
                .collect();
            let title = opt_title(options, "MDS configuration");
            crate::mv_plots::render_scatter_2d(&title, &sub, &format!("Dimension {}", i1 + 1), &format!("Dimension {}", i2 + 1), &pts, &[], 60, true)
        }
        "mdsshepard" => {
            let f = interp.mv_state.last_mds.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mut dissim = Vec::new();
            let mut fitted = Vec::new();
            let mut disp_v = Vec::new();
            for i in 0..f.n {
                for j in (i + 1)..f.n {
                    dissim.push(f.dist[i][j]);
                    let d_ij: f64 = f.config[i].iter().zip(&f.config[j]).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt();
                    fitted.push(d_ij);
                    if let Some(ref dp) = f.disparities {
                        disp_v.push(dp[i][j]);
                    }
                }
            }
            let title = opt_title(options, "Shepard diagram");
            crate::mv_plots::render_shepard_plot(&title, &sub, &dissim, &fitted, if f.disparities.is_some() { Some(&disp_v) } else { None })
        }
        "procoverlay" => {
            let f = interp.mv_state.last_procrustes.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let (d1, d2) = opt_dim_pair(options, (0, 1));
            let ny = f.y_names.len();
            let i1 = d1.min(ny.saturating_sub(1));
            let i2 = d2.min(ny.saturating_sub(1));
            let target_xy: Vec<(f64, f64)> = (0..f.n_obs)
                .map(|i| (f.y_centered[i][i1] + f.y_means[i1], f.y_centered[i][i2] + f.y_means[i2]))
                .collect();
            let fitted_xy: Vec<(f64, f64)> = (0..f.n_obs)
                .map(|i| (f.y_fitted[i][i1], f.y_fitted[i][i2]))
                .collect();
            let labels: Vec<String> = (1..=f.n_obs).map(|i| format!("{i}")).collect();
            let title = opt_title(options, "Procrustes overlay graph");
            crate::mv_plots::render_procoverlay(&title, &sub, &target_xy, &fitted_xy, &labels)
        }
        _ => return Err(rc_err(198, format!("unknown MV plot command: {name}"))),
    };
    save_mv_svg(interp, svg, options, quiet)
}

#[derive(Clone, Debug)]
pub(super) enum RotCriterion {
    Oblimin(f64),
    Cf(f64),
    Entropy,
    Oblimax,
    Promax(f64),
    Target(Mat),
    Partial(Mat, Mat),
}

impl RotCriterion {
    fn name(&self) -> &'static str {
        match self {
            Self::Oblimin(g) if (*g - 1.0).abs() < 1e-12 => "varimax",
            Self::Oblimin(g) if g.abs() < 1e-12 => "quartimin",
            Self::Oblimin(_) => "oblimin",
            Self::Cf(_) => "cf",
            Self::Entropy => "entropy",
            Self::Oblimax => "oblimax",
            Self::Promax(_) => "promax",
            Self::Target(_) => "target",
            Self::Partial(_, _) => "partial",
        }
    }
}

fn eval_rot_criterion(lam: &Mat, crit: &RotCriterion) -> (f64, Mat) {
    let p = lam.len();
    let k = lam.first().map_or(0, Vec::len);
    let mut l2 = zeros(p, k);
    for i in 0..p {
        for j in 0..k {
            l2[i][j] = lam[i][j] * lam[i][j];
        }
    }
    match crit {
        RotCriterion::Oblimin(gamma) => {
            // Q = 0.25 * <L2, (I - (gamma/p) 1 1') L2 (1 1' - I)>
            let mut col_sums = vec![0.0; k];
            let mut row_sums = vec![0.0; p];
            for i in 0..p {
                for j in 0..k {
                    col_sums[j] += l2[i][j];
                    row_sums[i] += l2[i][j];
                }
            }
            let total: f64 = row_sums.iter().sum();
            let gp = gamma / (p.max(1) as f64);
            let mut q = 0.0;
            let mut gl = zeros(p, k);
            for i in 0..p {
                for j in 0..k {
                    // X_{ij} = (row_sum_i - l2_{ij}) - (gamma/p) * (total - col_sum_j)
                    let x_ij = (row_sums[i] - l2[i][j]) - gp * (total - col_sums[j]);
                    q += l2[i][j] * x_ij;
                    gl[i][j] = lam[i][j] * x_ij;
                }
            }
            (0.25 * q, gl)
        }
        RotCriterion::Cf(kappa) => {
            let mut row_sums = vec![0.0; p];
            let mut col_sums = vec![0.0; k];
            for i in 0..p {
                for j in 0..k {
                    row_sums[i] += l2[i][j];
                    col_sums[j] += l2[i][j];
                }
            }
            let mut q = 0.0;
            let mut gl = zeros(p, k);
            for i in 0..p {
                for j in 0..k {
                    let row_off = row_sums[i] - l2[i][j];
                    let col_off = col_sums[j] - l2[i][j];
                    let x_ij = (1.0 - kappa) * row_off + kappa * col_off;
                    q += l2[i][j] * x_ij;
                    gl[i][j] = lam[i][j] * x_ij;
                }
            }
            (0.25 * q, gl)
        }
        RotCriterion::Entropy => {
            let mut q = 0.0;
            let mut gl = zeros(p, k);
            for i in 0..p {
                for j in 0..k {
                    let v = l2[i][j].max(1e-30);
                    let lv = v.ln();
                    q += -0.5 * v * lv;
                    gl[i][j] = -lam[i][j] * (lv + 1.0);
                }
            }
            (q, gl)
        }
        RotCriterion::Oblimax => {
            let mut s2 = 0.0;
            let mut s4 = 0.0;
            for i in 0..p {
                for j in 0..k {
                    s2 += l2[i][j];
                    s4 += l2[i][j] * l2[i][j];
                }
            }
            let s2 = s2.max(1e-30);
            let s4 = s4.max(1e-30);
            let q = -s4.ln() + 2.0 * s2.ln();
            let mut gl = zeros(p, k);
            for i in 0..p {
                for j in 0..k {
                    gl[i][j] = -4.0 * lam[i][j] * l2[i][j] / s4 + 4.0 * lam[i][j] / s2;
                }
            }
            (q, gl)
        }
        RotCriterion::Target(h) => {
            let mut q = 0.0;
            let mut gl = zeros(p, k);
            for i in 0..p {
                for j in 0..k {
                    let d = lam[i][j] - h.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
                    q += 0.5 * d * d;
                    gl[i][j] = d;
                }
            }
            (q, gl)
        }
        RotCriterion::Partial(h, w) => {
            let mut q = 0.0;
            let mut gl = zeros(p, k);
            for i in 0..p {
                for j in 0..k {
                    let wij = w.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
                    let d = lam[i][j] - h.get(i).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
                    let wd = wij * d;
                    q += 0.5 * wd * wd;
                    gl[i][j] = wij * wd;
                }
            }
            (q, gl)
        }
        RotCriterion::Promax(_) => (0.0, zeros(p, k)),
    }
}

fn frob_norm(m: &Mat) -> f64 {
    m.iter().flatten().map(|v| v * v).sum::<f64>().sqrt()
}

/// Jennrich (2001/2002) gradient projection algorithm for orthogonal & oblique rotations.
/// Returns `(AT, T, Phi, crit_val, iters)`.
/// - Orthogonal: `AT = A * T`, `T' T = I`, `Phi = I`.
/// - Oblique:    `AT = A * inv(T')`, `diag(T' T) = I`, `Phi = T' T`.
pub(super) fn gp_rotate(
    loadings: &Mat,
    crit: &RotCriterion,
    oblique: bool,
    kaiser: bool,
    maxiter: usize,
) -> Result<(Mat, Mat, Mat, f64, usize), String> {
    let p = loadings.len();
    let k = loadings.first().map_or(0, Vec::len);
    if p == 0 || k == 0 {
        return Ok((loadings.clone(), eye(k), eye(k), 0.0, 0));
    }
    if k == 1 {
        let mut at = loadings.clone();
        let mut t = eye(1);
        let mut best_i = 0;
        for i in 1..p {
            if at[i][0].abs() > at[best_i][0].abs() {
                best_i = i;
            }
        }
        if at[best_i][0] < 0.0 {
            for row in at.iter_mut() {
                row[0] = -row[0];
            }
            t[0][0] = -1.0;
        }
        return Ok((at, t, eye(1), 0.0, 0));
    }

    // Handle Kaiser row normalization.
    let mut a = loadings.clone();
    let mut norms = vec![1.0; p];
    if kaiser {
        for i in 0..p {
            let ss: f64 = a[i].iter().map(|v| v * v).sum();
            norms[i] = if ss > 1e-12 { ss.sqrt() } else { 1.0 };
            for j in 0..k {
                a[i][j] /= norms[i];
            }
        }
    }

    // Special case: Promax (Hendrickson & White 1964).
    if let RotCriterion::Promax(power) = crit {
        let (lv, tv, _, _, it_v) = gp_rotate(&a, &RotCriterion::Oblimin(1.0), false, false, maxiter)?;
        let mut target = zeros(p, k);
        for i in 0..p {
            for j in 0..k {
                let v = lv[i][j];
                target[i][j] = v.abs().powf(*power) * v.signum();
            }
        }
        let lvt = transpose(&lv);
        let gram = matmul(&lvt, &lv);
        let gram_inv = inverse(&gram).unwrap_or_else(|_| eye(k));
        let u_raw = matmul(&matmul(&gram_inv, &lvt), &target);
        // Normalize columns of U to unit norm: Q_u
        let mut qu = u_raw;
        for j in 0..k {
            let nrm: f64 = (0..k).map(|i| qu[i][j] * qu[i][j]).sum::<f64>().sqrt().max(1e-12);
            for i in 0..k {
                qu[i][j] /= nrm;
            }
        }
        // Lambda = L_v * Q_u = A * (T_v * Q_u) = A * inv(T') => T = inv(T_v * Q_u)'
        let m_tot = matmul(&tv, &qu);
        let m_inv = inverse(&m_tot).unwrap_or_else(|_| eye(k));
        let mut t = transpose(&m_inv);
        // Rescale columns of T to unit norm to ensure diag(T'T) = I exactly.
        for j in 0..k {
            let nrm: f64 = (0..k).map(|i| t[i][j] * t[i][j]).sum::<f64>().sqrt().max(1e-12);
            for i in 0..k {
                t[i][j] /= nrm;
            }
        }
        let ti_t = transpose(&inverse(&t).unwrap_or_else(|_| eye(k)));
        let mut at = matmul(&a, &ti_t);
        if kaiser {
            for i in 0..p {
                for j in 0..k {
                    at[i][j] *= norms[i];
                }
            }
        }
        canonicalize_rotation_signs(&mut at, &mut t);
        let phi = matmul(&transpose(&t), &t);
        return Ok((at, t, phi, 0.0, it_v));
    }

    let mut t = eye(k);
    let mut alpha = 1.0_f64;
    let mut f_val;
    let mut iters = 0usize;

    if !oblique {
        let mut lam = matmul(&a, &t);
        let (f0, mut gl) = eval_rot_criterion(&lam, crit);
        f_val = f0;
        let at_a = transpose(&a);
        for it in 1..=maxiter {
            iters = it;
            let g = matmul(&at_a, &gl);
            let m = matmul(&transpose(&t), &g);
            let mut sym = zeros(k, k);
            for i in 0..k {
                for j in 0..k {
                    sym[i][j] = 0.5 * (m[i][j] + m[j][i]);
                }
            }
            let gp = sub(&g, &matmul(&t, &sym));
            let s = frob_norm(&gp);
            if s < 1e-6 {
                break;
            }
            alpha *= 2.0;
            let mut accepted = false;
            for _ in 0..25 {
                let x = sub(&t, &scale(&gp, alpha));
                let (u, _sv, vt) = svd_rect(&x);
                let tt = matmul(&u, &vt);
                let lt = matmul(&a, &tt);
                let (ft, glt) = eval_rot_criterion(&lt, crit);
                if ft < f_val - 0.5 * s * s * alpha || (ft <= f_val + 1e-12 && alpha < 1e-8) {
                    t = tt;
                    lam = lt;
                    f_val = ft;
                    gl = glt;
                    accepted = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        let mut at = lam;
        if kaiser {
            for i in 0..p {
                for j in 0..k {
                    at[i][j] *= norms[i];
                }
            }
        }
        canonicalize_rotation_signs(&mut at, &mut t);
        Ok((at, t, eye(k), f_val, iters))
    } else {
        // Oblique: AT = A * (T')^{-1}, diag(T' T) = I.
        let mut t_inv = inverse(&t).unwrap_or_else(|_| eye(k));
        let mut lam = matmul(&a, &transpose(&t_inv));
        let (f0, mut gl) = eval_rot_criterion(&lam, crit);
        f_val = f0;
        for it in 1..=maxiter {
            iters = it;
            // G = -(Lambda' * G_L * T^{-1})'
            let g = scale(&transpose(&matmul(&matmul(&transpose(&lam), &gl), &t_inv)), -1.0);
            // Project columns orthogonal to T columns: gp = g - t * diag(t' * g)
            let tg = matmul(&transpose(&t), &g);
            let mut gp = g;
            for i in 0..k {
                for j in 0..k {
                    gp[i][j] -= t[i][j] * tg[j][j];
                }
            }
            let s = frob_norm(&gp);
            if s < 1e-6 {
                break;
            }
            alpha *= 2.0;
            let mut accepted = false;
            for _ in 0..25 {
                let mut tt = sub(&t, &scale(&gp, alpha));
                for j in 0..k {
                    let nrm: f64 = (0..k).map(|i| tt[i][j] * tt[i][j]).sum::<f64>().sqrt().max(1e-12);
                    for i in 0..k {
                        tt[i][j] /= nrm;
                    }
                }
                if let Ok(tt_inv) = inverse(&tt) {
                    let lt = matmul(&a, &transpose(&tt_inv));
                    let (ft, glt) = eval_rot_criterion(&lt, crit);
                    if ft < f_val - 0.5 * s * s * alpha || (ft <= f_val + 1e-12 && alpha < 1e-8) {
                        t = tt;
                        t_inv = tt_inv;
                        lam = lt;
                        f_val = ft;
                        gl = glt;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                break;
            }
        }
        let mut at = lam;
        if kaiser {
            for i in 0..p {
                for j in 0..k {
                    at[i][j] *= norms[i];
                }
            }
        }
        canonicalize_rotation_signs(&mut at, &mut t);
        let phi = matmul(&transpose(&t), &t);
        Ok((at, t, phi, f_val, iters))
    }
}

/// Flip column `j` of both `at` and `t` together so the largest-magnitude loading
/// in column `j` is nonnegative while preserving `AT = A*T` (orthogonal) and
/// `AT = A*inv(T')` (oblique).
fn canonicalize_rotation_signs(at: &mut Mat, t: &mut Mat) {
    let p = at.len();
    let k = at.first().map_or(0, Vec::len);
    if p == 0 {
        return;
    }
    for j in 0..k {
        let mut best_i = 0;
        for i in 1..p {
            if at[i][j].abs() > at[best_i][j].abs() {
                best_i = i;
            }
        }
        if at[best_i][j] < 0.0 {
            for row in at.iter_mut() {
                row[j] = -row[j];
            }
            for row in t.iter_mut() {
                row[j] = -row[j];
            }
        }
    }
}

fn parse_rotation_options(
    interp: &Interpreter,
    options: &str,
    p: usize,
    k: usize,
) -> Result<(RotCriterion, bool, bool, bool, bool, Option<f64>, Option<usize>), String> {
    let mut crit = RotCriterion::Oblimin(1.0); // default varimax
    let mut oblique = false;
    let mut kaiser = false;
    let mut norotation = false;
    let mut clear = false;
    let mut blanks: Option<f64> = None;
    let mut factors: Option<usize> = None;
    let mut explicit_method = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "oblique" || low == "obl" {
            oblique = true;
        } else if low == "orthogonal" || low == "orth" || low == "ortho" {
            oblique = false;
        } else if low == "kaiser" || low == "kai" || low == "normalize" || low == "normal" || low == "norm" {
            kaiser = true;
        } else if low == "nokaiser" || low == "nonormalize" || low == "nonorm" {
            kaiser = false;
        } else if low == "norotation" || low == "norot" {
            norotation = true;
        } else if low == "clear" {
            clear = true;
        } else if low == "horiznorm" || low == "nofmt" || low == "notable" || low.starts_with("format(") {
            // formatting/layout options accepted
        } else if low == "varimax" || low == "vari" || low == "var" {
            crit = RotCriterion::Oblimin(1.0);
            explicit_method = true;
        } else if low == "quartimax" || low == "quartim" || low == "quarti" {
            crit = RotCriterion::Oblimin(0.0);
            explicit_method = true;
        } else if low == "equamax" || low == "equam" {
            crit = RotCriterion::Oblimin((p as f64) / 2.0);
            explicit_method = true;
        } else if low == "parsimax" || low == "parsim" {
            let denom = (p + k).saturating_sub(2).max(1) as f64;
            crit = RotCriterion::Cf((k.saturating_sub(1) as f64) / denom);
            explicit_method = true;
        } else if low == "entropy" || low == "entr" {
            crit = RotCriterion::Entropy;
            explicit_method = true;
        } else if low == "oblimax" {
            crit = RotCriterion::Oblimax;
            explicit_method = true;
        } else if low == "quartimin" {
            crit = RotCriterion::Oblimin(0.0);
            oblique = true;
            explicit_method = true;
        } else if low == "oblimin" || low == "obli" {
            crit = RotCriterion::Oblimin(0.0);
            explicit_method = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["oblimin", "obli"]) {
            let g = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid oblimin({inner})")))?;
            crit = RotCriterion::Oblimin(g);
            explicit_method = true;
        } else if low == "promax" || low == "prom" {
            crit = RotCriterion::Promax(3.0);
            oblique = true;
            explicit_method = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["promax", "prom"]) {
            let pw = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid promax({inner})")))?;
            crit = RotCriterion::Promax(pw);
            oblique = true;
            explicit_method = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["cf"]) {
            let kap = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid cf({inner})")))?;
            crit = RotCriterion::Cf(kap);
            explicit_method = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["target", "targ"]) {
            let m = parse_matrix_arg(interp, inner.trim())?;
            crit = RotCriterion::Target(m);
            explicit_method = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["partial", "part"]) {
            let parts: Vec<&str> = inner.split_whitespace().collect();
            if parts.len() != 2 {
                return Err(rc_err(198, "partial() requires target and weight matrices"));
            }
            let h = parse_matrix_arg(interp, parts[0])?;
            let w = parse_matrix_arg(interp, parts[1])?;
            crit = RotCriterion::Partial(h, w);
            explicit_method = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["blanks", "blank"]) {
            blanks = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid blanks({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["factors", "fac", "components", "comp"]) {
            factors = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid factors({inner})")))?);
        } else if low == "protect" || low.starts_with("protect(") || low == "random" || low == "seed" || low.starts_with("seed(") || low.starts_with("iterate(") || low.starts_with("tol(") {
            // accepted
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    if oblique && !explicit_method {
        crit = RotCriterion::Oblimin(0.0);
    }
    Ok((crit, oblique, kaiser, norotation, clear, blanks, factors))
}

pub(super) fn exec_rotate_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (_, options) = split_comma(rest.trim());
    let cmd = match interp.e_results.get("cmd") {
        Some(Cell::String(c)) => c.clone(),
        _ => return Err(rc_err(301, "last estimates not found")),
    };
    if cmd != "factor" && cmd != "pca" {
        return Err(rc_err(321, format!("rotate not valid after {cmd}")));
    }
    let unrot_sm = interp
        .e_matrices
        .get("L")
        .cloned()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let a_full = stata_to_mat(&unrot_sm);
    let p = a_full.len();
    let k_full = a_full.first().map_or(0, Vec::len);
    let (crit, oblique, kaiser, norotation, clear, blanks, fac_opt) =
        parse_rotation_options(interp, options, p, k_full)?;
    if clear {
        for key in ["r_L", "r_T", "r_Ev", "r_Phi"] {
            interp.e_matrices.remove(key);
        }
        for key in ["r_f", "r_class", "r_criterion", "r_ctitle", "r_normalization"] {
            interp.e_results.remove(key);
        }
        if let Some(ref mut ff) = interp.mv_state.last_factor_fit {
            ff.rot_l = None;
            ff.rot_t = None;
            ff.rot_phi = None;
            ff.rot_label = None;
            ff.rot_class = None;
        }
        if let Some(ref mut pf) = interp.mv_state.last_pca {
            pf.rot_l = None;
            pf.rot_t = None;
            pf.rot_ev = None;
            pf.rot_phi = None;
            pf.rot_label = None;
            pf.rot_class = None;
        }
        if !quiet {
            println!("(rotation cleared)");
        }
        return Ok(());
    }
    let k = fac_opt.unwrap_or(k_full).min(k_full).max(1);
    let a: Mat = (0..p).map(|i| (0..k).map(|j| a_full[i][j]).collect()).collect();
    let (mut at, mut t, mut phi, _fval, _iter) = gp_rotate(&a, &crit, oblique, kaiser, 1000)?;
    let class_str = if oblique { "oblique" } else { "orthogonal" };
    let crit_name = crit.name();
    // Explained variance per rotated factor/component.
    // For PCA, e(L) holds unit-norm eigenvectors, so rotated component variances are diag(L_r' C L_r),
    // sorted in decreasing order per Stata 19 [MV] pca postestimation.
    let mut ev_rot = vec![0.0; k];
    if cmd == "pca" {
        let c_mat = interp
            .mv_state
            .last_pca
            .as_ref()
            .filter(|pf| pf.corr_cov.len() == p)
            .map(|pf| pf.corr_cov.clone())
            .or_else(|| interp.e_matrices.get("C").map(stata_to_mat))
            .unwrap_or_else(|| eye(p));
        let lcl = matmul(&matmul(&transpose(&at), &c_mat), &at);
        for j in 0..k {
            ev_rot[j] = lcl[j][j];
        }
        // Sort rotated components in decreasing order of variance.
        let mut order: Vec<usize> = (0..k).collect();
        order.sort_by(|&i, &j| ev_rot[j].total_cmp(&ev_rot[i]));
        let at_s: Mat = (0..p).map(|r| order.iter().map(|&c| at[r][c]).collect()).collect();
        let t_s: Mat = (0..k).map(|r| order.iter().map(|&c| t[r][c]).collect()).collect();
        let phi_s: Mat = order.iter().map(|&r| order.iter().map(|&c| phi[r][c]).collect()).collect();
        let ev_s: Vec<f64> = order.iter().map(|&c| ev_rot[c]).collect();
        at = at_s;
        t = t_s;
        phi = phi_s;
        ev_rot = ev_s;
    } else {
        for j in 0..k {
            ev_rot[j] = (0..p).map(|i| at[i][j] * at[i][j]).sum();
        }
    }
    let cnames: Vec<String> = (1..=k)
        .map(|j| {
            unrot_sm
                .col_names
                .get(j - 1)
                .cloned()
                .unwrap_or_else(|| if cmd == "pca" { format!("Comp{j}") } else { format!("Factor{j}") })
        })
        .collect();
    let rnames: Vec<String> = if unrot_sm.row_names.len() >= p {
        unrot_sm.row_names[..p].to_vec()
    } else {
        (1..=p).map(|i| format!("c{i}")).collect()
    };
    let mut at_mat = to_stata_matrix(p, k, &at);
    at_mat.row_names = rnames.clone();
    at_mat.col_names = cnames.clone();
    let mut t_mat = to_stata_matrix(k, k, &t);
    t_mat.row_names = cnames.clone();
    t_mat.col_names = cnames.clone();
    let mut phi_mat = to_stata_matrix(k, k, &phi);
    phi_mat.row_names = cnames.clone();
    phi_mat.col_names = cnames.clone();
    let mut ev_mat = StataMatrix::new(1, k, ev_rot.clone());
    ev_mat.col_names = cnames.clone();

    // Store in Stata 19 `e(r_*)` matrices/macros (preserving unrotated `e(L)`!).
    interp.e_matrices.insert("r_L".to_string(), at_mat.clone());
    interp.e_matrices.insert("r_T".to_string(), t_mat.clone());
    interp.e_matrices.insert("r_Phi".to_string(), phi_mat.clone());
    interp.e_matrices.insert("r_Ev".to_string(), ev_mat);
    interp.e_results.insert("r_f".to_string(), Cell::Number(k as f64));
    interp.e_results.insert("r_class".to_string(), Cell::String(class_str.to_string()));
    interp.e_results.insert("r_criterion".to_string(), Cell::String(crit_name.to_string()));
    interp.e_results.insert("r_ctitle".to_string(), Cell::String(crit_name.to_string()));
    interp.e_results.insert(
        "r_normalization".to_string(),
        Cell::String(if kaiser { "kaiser" } else { "none" }.to_string()),
    );
    // Update active MV state so predict/estat/replay use rotated loadings.
    if cmd == "factor" {
        if let Some(ref mut ff) = interp.mv_state.last_factor_fit {
            ff.rot_l = Some(at.clone());
            ff.rot_t = Some(t.clone());
            ff.rot_phi = Some(phi);
            ff.rot_label = Some(format!("{class_str} {crit_name}"));
            ff.rot_class = Some(class_str.to_string());
        }
    } else if cmd == "pca" {
        if let Some(ref mut pf) = interp.mv_state.last_pca {
            pf.rot_l = Some(at.clone());
            pf.rot_t = Some(t.clone());
            pf.rot_ev = Some(ev_rot.clone());
            pf.rot_phi = Some(phi);
            pf.rot_label = Some(format!(
                "{class_str} {crit_name} ({})",
                if kaiser { "Kaiser on" } else { "Kaiser off" }
            ));
            pf.rot_class = Some(class_str.to_string());
        }
    }
    if !quiet {
        if cmd == "pca" {
            let trace = interp.mv_state.last_pca.as_ref().map(|pf| pf.trace).unwrap_or(1.0);
            println!(
                "Principal components ({class_str} {crit_name}, {})",
                if kaiser { "Kaiser on" } else { "Kaiser off" }
            );
            if class_str == "oblique" {
                println!("      Component        Variance     Proportion");
                for j in 0..k {
                    let prop = if trace > 0.0 { ev_rot[j] / trace } else { 0.0 };
                    println!("      {:>9}      {:>10.5}     {:>9.4}", cnames[j], ev_rot[j], prop);
                }
                println!("  (Note: rotated components are correlated)");
            } else {
                println!("      Component        Variance     Difference           Proportion    Cumulative");
                let mut cum = 0.0;
                for j in 0..k {
                    let diff = if j + 1 < k { format!("{:.6}", ev_rot[j] - ev_rot[j + 1]) } else { ".".to_string() };
                    let prop = if trace > 0.0 { ev_rot[j] / trace } else { 0.0 };
                    cum += prop;
                    println!("      {:>9}      {:>10.5}     {:>10}           {:>9.4}     {:>9.4}", cnames[j], ev_rot[j], diff, prop, cum);
                }
            }
            println!();
        }
        println!(
            "Rotated {} ({class_str} {crit_name}{})",
            if cmd == "pca" { "components" } else { "factor loadings (pattern matrix)" },
            if kaiser { ", Kaiser on" } else { "" }
        );
        print!("    {:>14}", "Variable");
        for cn in &cnames {
            print!("   {:>9}", cn);
        }
        println!();
        for i in 0..p {
            print!("    {:>14}", rnames[i]);
            for j in 0..k {
                let v = at[i][j];
                if let Some(b) = blanks {
                    if v.abs() < b {
                        print!("            ");
                        continue;
                    }
                }
                print!("   {:>9.4}", v);
            }
            println!();
        }
        if !norotation {
            println!();
            println!("Rotation matrix (T)");
            for i in 0..k {
                print!("    {:>14}", cnames[i]);
                for j in 0..k {
                    print!("   {:>9.4}", t[i][j]);
                }
                println!();
            }
        }
    }
    Ok(())
}

pub(super) fn exec_rotatemat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest.trim());
    let mname = strip_quotes(main.trim()).to_string();
    if mname.is_empty() {
        return Err(rc_err(198, "rotatemat requires a matrix name"));
    }
    let sm = interp
        .eval_matrix_expr(&mname)
        .or_else(|_| interp.matrices.get(&mname).cloned().ok_or_else(|| rc_err(111, format!("matrix {mname} not found"))))?;
    let a = stata_to_mat(&sm);
    let p = a.len();
    let k = a.first().map_or(0, Vec::len);
    let (crit, oblique, kaiser, norotation, _clear, blanks, _fac) =
        parse_rotation_options(interp, options, p, k)?;
    let (at, t, _phi, fval, iters) = gp_rotate(&a, &crit, oblique, kaiser, 1000)?;
    let class_str = if oblique { "oblique" } else { "orthogonal" };
    let crit_name = crit.name();
    let rnames: Vec<String> = if sm.row_names.len() >= p {
        sm.row_names[..p].to_vec()
    } else {
        (1..=p).map(|i| format!("r{i}")).collect()
    };
    let cnames: Vec<String> = if sm.col_names.len() >= k {
        sm.col_names[..k].to_vec()
    } else {
        (1..=k).map(|j| format!("c{j}")).collect()
    };
    let mut at_mat = to_stata_matrix(p, k, &at);
    at_mat.row_names = rnames.clone();
    at_mat.col_names = cnames.clone();
    let mut t_mat = to_stata_matrix(k, k, &t);
    t_mat.row_names = cnames.clone();
    t_mat.col_names = cnames.clone();
    interp.r_results.clear();
    interp.r_matrices.clear();
    interp.r_matrices.insert("AT".to_string(), at_mat);
    interp.r_matrices.insert("T".to_string(), t_mat);
    interp.r_results.insert("class".to_string(), Cell::String(class_str.to_string()));
    interp.r_results.insert("criterion".to_string(), Cell::String(crit_name.to_string()));
    interp.r_results.insert("f".to_string(), Cell::Number(fval));
    interp.r_results.insert("iter".to_string(), Cell::Number(iters as f64));
    if !quiet && !interp.options.quiet {
        println!("Rotated matrix ({class_str} {crit_name})");
        print!("    {:>14}", "");
        for cn in &cnames {
            print!("   {:>9}", cn);
        }
        println!();
        for i in 0..p {
            print!("    {:>14}", rnames[i]);
            for j in 0..k {
                let v = at[i][j];
                if let Some(b) = blanks {
                    if v.abs() < b {
                        print!("            ");
                        continue;
                    }
                }
                print!("   {:>9.4}", v);
            }
            println!();
        }
        if !norotation {
            println!();
            println!("Rotation matrix");
            for i in 0..k {
                print!("    {:>14}", cnames[i]);
                for j in 0..k {
                    print!("   {:>9.4}", t[i][j]);
                }
                println!();
            }
        }
    }
    Ok(())
}
