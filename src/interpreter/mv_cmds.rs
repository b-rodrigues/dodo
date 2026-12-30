//! Stata `[MV]` multivariate statistics command adapters.
//!
//! Each command parses Stata syntax, delegates the numerical work to
//! `crate::mv`, prints a Stata-like report, and stores `r()`/`e()` results.

use super::*;
use crate::output::{print, println};
use crate::mv::*;
use crate::matrix::StataMatrix;

#[derive(Clone, Default)]
pub(super) struct MvState {
    pub last_alpha: Option<AlphaState>,
    pub last_pca: Option<super::mv_models::PcaFit>,
    pub last_canon: Option<super::mv_models::CanonFit>,
    pub last_manova: Option<super::mv_models::ManovaFit>,
    pub last_procrustes: Option<super::mv_models::ProcrustesFit>,
    pub cluster: super::mv_cluster::ClusterStore,
    pub last_ca: Option<super::mv_ca::CaFit>,
    pub last_mca: Option<super::mv_ca::McaFit>,
    pub last_mds: Option<super::mv_mds::MdsFit>,
    pub last_discrim: Option<super::mv_discrim::DiscrimFit>,
}

#[derive(Clone)]
pub(super) struct AlphaState {
    pub names: Vec<String>,
    pub labels: Vec<String>,
    pub signs: Vec<f64>,
    pub std: bool,
    pub corr: Mat,
    pub cov: Mat,
    pub n_ij: Mat,
    pub mean_ij: Mat,
    pub avg: f64,
    pub alpha: f64,
    pub item_test: Vec<f64>,
    pub item_rest: Vec<f64>,
    pub avg_item: Vec<f64>,
    pub alpha_item: Vec<f64>,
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

pub(super) fn row_key(cells: &[Cell], cols: &[usize]) -> Option<String> {
    let mut parts = Vec::with_capacity(cols.len());
    for &c in cols {
        match cells.get(c) {
            Some(Cell::Missing) | Some(Cell::ExtendedMissing(_)) | None => return None,
            Some(cell) => parts.push(crate::regression::cell_key_string(cell)),
        }
    }
    Some(parts.join("\u{1f}"))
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
                min_obs = inner.trim().parse::<usize>().ok();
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
            if !mask[r] {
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
            if cnt > 0 {
                scale_all[r] = s / cnt as f64;
                scale_valid[r] = true;
            }
        }
        let item_test: Vec<f64> = (0..k)
            .map(|j| corr_between(&cols_data[j], &scale_all, &scale_valid).unwrap_or(f64::NAN))
            .collect();
        let mut item_rest = vec![f64::NAN; k];
        let mut avg_item = vec![f64::NAN; k];
        let mut alpha_item = vec![f64::NAN; k];
        for j in 0..k {
            let others: Vec<usize> = (0..k).filter(|&x| x != j).collect();
            let (rb_j, cb_j, vb_j) = avg_for_subset(&others);
            if std_items {
                avg_item[j] = rb_j;
                alpha_item[j] = (others.len() as f64) * rb_j
                    / (1.0 + ((others.len() - 1) as f64) * rb_j);
            } else {
                avg_item[j] = cb_j;
                alpha_item[j] = (others.len() as f64) * cb_j
                    / (vb_j + ((others.len() - 1) as f64) * cb_j);
            }
            // Item-rest scale excluding item j
            let mut rest_scale = vec![0.0; n_rows];
            let mut rest_valid = vec![false; n_rows];
            for r in 0..n_rows {
                if !mask[r] {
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
            item_rest[j] =
                corr_between(&cols_data[j], &rest_scale, &rest_valid).unwrap_or(f64::NAN);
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
                        "", "", "", "correlation", "correlation", "correlation", ""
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
            r_map.insert("rho".to_string(), Cell::Number(avg));
        } else {
            r_map.insert("cov".to_string(), Cell::Number(avg));
        }
        self.r_results = r_map;
        let set_row = |m: &mut HashMap<String, StataMatrix>, name: &str, vals: &[f64]| {
            let sm = StataMatrix::new(1, vals.len(), vals.to_vec());
            m.insert(name.to_string(), sm);
        };
        set_row(&mut self.r_matrices, "Alpha", &alpha_item);
        set_row(&mut self.r_matrices, "ItemTestCorr", &item_test);
        set_row(&mut self.r_matrices, "ItemRestCorr", &item_rest);
        set_row(&mut self.r_matrices, "MeanInterItemCov", &[cbar]);
        set_row(&mut self.r_matrices, "MeanInterItemCorr", &[rbar]);
        self.mv_state.last_alpha = Some(AlphaState {
            names,
            labels,
            signs,
            std: std_items,
            corr,
            cov,
            n_ij,
            mean_ij: zeros(k, k),
            avg,
            alpha: alpha_val,
            item_test,
            item_rest,
            avg_item,
            alpha_item,
        });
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
                    if !mask[r] {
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
                return Err("hotelling by() requires exactly 2 groups".to_string());
            }
            let mut stats = Vec::new();
            for g in &group_rows {
                let mut means = vec![0.0; k];
                let mut n = 0usize;
                for &r in g {
                    if data.iter().all(|c| c[r].is_some()) {
                        n += 1;
                        for j in 0..k {
                            means[j] += data[j][r].unwrap();
                        }
                    }
                }
                for m in &mut means {
                    *m /= n as f64;
                }
                let mut sds = vec![0.0; k];
                let mut mins = vec![f64::INFINITY; k];
                let mut maxs = vec![f64::NEG_INFINITY; k];
                for &r in g {
                    if data.iter().all(|c| c[r].is_some()) {
                        for j in 0..k {
                            let v = data[j][r].unwrap();
                            sds[j] += (v - means[j]).powi(2);
                            mins[j] = mins[j].min(v);
                            maxs[j] = maxs[j].max(v);
                        }
                    }
                }
                for j in 0..k {
                    sds[j] = (sds[j] / ((n.saturating_sub(1)).max(1)) as f64).sqrt();
                }
                stats.push((n, means, sds, mins, maxs));
            }
            if !notable {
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
            // Pooled covariance of means difference
            let mut s_pool = zeros(k, k);
            let rows1 = &group_rows[0];
            let rows2 = &group_rows[1];
            for (gi, rows_g) in [rows1, rows2].iter().enumerate() {
                let n = if gi == 0 { n1f } else { n2f };
                let means = if gi == 0 { m1 } else { m2 };
                let mut s = zeros(k, k);
                for &r in rows_g.iter() {
                    if data.iter().all(|c| c[r].is_some()) {
                        for a in 0..k {
                            let da = data[a][r].unwrap() - means[a];
                            for b in 0..k {
                                let db = data[b][r].unwrap() - means[b];
                                s[a][b] += da * db;
                            }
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
            self.r_results.insert("k".to_string(), Cell::Number(k as f64));
            self.r_results.insert("T2".to_string(), Cell::Number(t2));
            self.r_results.insert("df".to_string(), Cell::Number(df_r));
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
        if !notable {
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
        self.r_results.insert("df".to_string(), Cell::Number(df_r));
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
            for g in &groups {
                let mut s = zeros(k, k);
                let gi = gmeans.len();
                let _ = gi;
                // compute group covariance SSCP
                let mut gm = vec![0.0; k];
                for &r in g {
                    for j in 0..k {
                        gm[j] += data[j][r].unwrap();
                    }
                }
                for v in &mut gm {
                    *v /= g.len() as f64;
                }
                for &r in g {
                    for a in 0..k {
                        let da = data[a][r].unwrap() - gm[a];
                        for b in 0..k {
                            s[a][b] += da * data[b][r].unwrap() - da * gm[b];
                        }
                    }
                }
                // the expression above is da*(data[b]-gm[b]); recalc cleanly
                let mut s2 = zeros(k, k);
                for &r in g {
                    for a in 0..k {
                        let da = data[a][r].unwrap() - gm[a];
                        for b in 0..k {
                            let db = data[b][r].unwrap() - gm[b];
                            s2[a][b] += da * db;
                        }
                    }
                }
                gcps.push(s2);
                let _ = s;
            }
            let mut e = zeros(k, k);
            let mut h = zeros(k, k);
            for (gi, g) in groups.iter().enumerate() {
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
            let m = if m.len() == 1 && m.first().map_or(0, Vec::len) == k {
                m
            } else if m.len() == k && m[0].len() == 1 {
                m.iter().map(|r| vec![r[0]]).collect()
            } else {
                m
            };
            let b: Vec<f64> = m.iter().map(|r| r[0]).collect();
            (
                format!("Test that means equal vector {}", nm),
                eye(k),
                b,
            )
        } else if zero {
            ("Test that means are zero".to_string(), eye(k), vec![0.0; k])
        } else if let Some((nm, m)) = linear_mat {
            let kp1 = if m.first().map_or(0, Vec::len) == k + 1 {
                true
            } else {
                false
            };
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
            // Krishnamoorthy & Yu modification of Nel-Van der Merwe (KV)
            let n1 = groups[0].len() as f64;
            let n2 = groups[1].len() as f64;
            let s1 = scale(&gcov[0], 1.0 / (n1 - 1.0));
            let s2 = scale(&gcov[1], 1.0 / (n2 - 1.0));
            let st = add(&s1, &s2);
            let st_inv = inverse(&st)?;
            let diff: Vec<f64> = (0..k).map(|j| gmean[0][j] - gmean[1][j]).collect();
            let t2 = diff
                .iter()
                .zip(&matvec(&st_inv, &diff))
                .map(|(x, y)| x * y)
                .sum::<f64>();
            let a1 = {
                let p = matmul(&matmul(&s1, &st_inv), &matmul(&s1, &st_inv));
                let q = scale(&matmul(&s1, &st_inv), 1.0);
                (trace(&p) + trace(&q).powi(2) - 2.0 * trace(&q)) / (n1 - 1.0)
            };
            let a2 = {
                let p = matmul(&matmul(&s2, &st_inv), &matmul(&s2, &st_inv));
                let q = scale(&matmul(&s2, &st_inv), 1.0);
                (trace(&p) + trace(&q).powi(2) - 2.0 * trace(&q)) / (n2 - 1.0)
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
            // Fit common mean iteratively (Mardia-Kent-Bibby) and compute LR.
            let njs: Vec<f64> = groups.iter().map(|g| g.len() as f64).collect();
            let mut covs: Vec<Mat> = gcov.clone();
            let mut mu: Vec<f64> = gmean[0].clone();
            let mut chi2 = f64::NAN;
            for _ in 0..200 {
                let mut new_covs = Vec::new();
                for (j, gc) in gcov.iter().enumerate() {
                    let d: Vec<f64> = (0..k).map(|t| gmean[j][t] - mu[t]).collect();
                    new_covs.push(add(gc, &outer(&d, &d)));
                }
                let mut num = vec![0.0; k];
                let mut den = zeros(k, k);
                for (j, cj) in new_covs.iter().enumerate() {
                    let inv = inverse(cj)?;
                    let w = scale(&inv, njs[j]);
                    den = add(&den, &w);
                    let t = matvec(&w, &gmean[j]);
                    for t_i in 0..k {
                        num[t_i] += t[t_i];
                    }
                }
                let new_mu = matvec(&inverse(&den)?, &num);
                let delta: f64 = new_mu
                    .iter()
                    .zip(&mu)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0, f64::max);
                mu = new_mu;
                covs = new_covs;
                if delta < 1e-12 {
                    break;
                }
            }
            chi2 = 0.0;
            for j in 0..m {
                let d: Vec<f64> = (0..k).map(|t| gmean[j][t] - mu[t]).collect();
                let inv = inverse(&covs[j])?;
                let quad = d
                    .iter()
                    .zip(&matvec(&inv, &d))
                    .map(|(a, b)| a * b)
                    .sum::<f64>();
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
            return Ok(());
        }
        // More than 2 groups: Wald / James
        if groups.iter().any(|g| g.len() <= k) {
            return Err("singular covariance matrix".to_string());
        }
        let mut wsum = zeros(k, k);
        let mut wins: Vec<Mat> = Vec::new();
        for j in 0..m {
            let inv = inverse(&gcov[j])?;
            wins.push(inv.clone());
            wsum = add(&wsum, &inv);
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
        // James upper quantile inversion: find c such that P(T > tstat) = p.
        let p_chi2 = chi2_sf(tstat, r);
        // Solve tstat = chi2_r(p) * (a + b*chi2_r(p)) for p via bisection
        let mut lo = 1e-12_f64;
        let mut hi = 1.0 - 1e-12_f64;
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            let q = chi2_sf(tstat / (a + b * tstat.min(1e9)), r).max(0.0);
            // Instead compare tstat against adjusted critical value at p=mid.
            let crit0 = chi2_ppf(1.0 - mid, r);
            let crit = crit0 * (a + b * crit0);
            if crit < tstat {
                hi = mid;
            } else {
                lo = mid;
            }
            let _ = q;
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
        self.r_results.insert("p_chi2".to_string(), Cell::Number(p_james));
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
                let tr = trace(&cov);
                let b = (nf - 1.0) - (2.0 * k as f64 * k as f64 + k as f64 + 2.0) / (6.0 * k as f64);
                let c = b * (k as f64 * (tr / k as f64).ln() - log_det(&cov) - k as f64 * (k as f64).ln());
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
                    sum_log += log_det(&submat);
                }
                let c = factor * (sum_log - log_det(&cov));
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
        let njs: Vec<f64> = groups.iter().map(|g| g.len() as f64).collect();
        let n_total: f64 = njs.iter().sum();
        let mut covs_n: Vec<Mat> = Vec::new();
        let mut covs_u: Vec<Mat> = Vec::new();
        for g in &groups {
            let rows: Vec<Vec<f64>> = g
                .iter()
                .map(|&r| (0..k).map(|j| data[j][r].unwrap()).collect())
                .collect();
            let (_, cu) = moment_mean_cov(&rows);
            let cn = scale(&cu, (g.len() - 1) as f64 / g.len() as f64);
            covs_u.push(cu);
            covs_n.push(cn);
        }
        let mut spool = zeros(k, k);
        for j in 0..m {
            let w = njs[j] / (n_total - m as f64);
            for a in 0..k {
                for b in 0..k {
                    spool[a][b] += w * covs_n[j][a][b];
                }
            }
        }
        let mut log_m = 0.0;
        let mut neg2lm = -(n_total - m as f64) * log_det(&spool);
        for j in 0..m {
            let sj_scaled = scale(&covs_u[j], njs[j] / (njs[j] - 1.0));
            log_m += (njs[j] - 1.0) * log_det(&sj_scaled);
            let _ = log_m;
            neg2lm += (njs[j] - 1.0) * log_det(&sj_scaled);
        }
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
        let a2 = (a1 + 2.0) / (c2 - c1 * c1).abs();
        let b1 = (1.0 - c1 - a1 / a2) / a1;
        let b2 = (1.0 - c1 + 2.0 / a2) / a2;
        let (f_box, df1, df2) = if c2 > c1 * c1 {
            (-2.0 * b1 * log_m, a1, a2)
        } else {
            let d1 = a2;
            let d2 = a1;
            (
                2.0 * d2 * b2 * log_m / (d1 * (1.0 + 2.0 * b2 * log_m)),
                d1,
                d2,
            )
        };
        let p_chi2 = chi2_sf(chi2, a1);
        let p_f = f_sf(f_box.abs(), df1, df2);
        if !quiet {
            println!(
                "Test of equality of covariance matrices across {} samples",
                m
            );
            println!("       Modified LR chi2 = {:>10.4}", neg2lm);
            println!(
                "      Box F({},{}) = {:>10.2}         Prob > F = {:>10.4}",
                df1, fmt(df2, 1), f_box.abs(), p_f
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
        self.r_results.insert("F_Box".to_string(), Cell::Number(f_box.abs()));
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
            let c = 0.5 * (trace(&zz) - quad);
            (
                format!("Test that correlation matrix equals specified pattern {}", nm),
                c,
                k * (k - 1) / 2,
            )
        } else {
            let _ = compound;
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
            chi2 += 0.5 * (trace(&zz) - quad);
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
        let _ = (want_skew, want_kurt);
        if stats_all {
            want_hz = true;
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
        let mskew = mardia_skewness(&rows, &mean, &cov_n);
        let mkurt = mardia_kurtosis(&rows, &mean, &cov_n);
        let df_skew = (k * (k + 1) * (k + 2)) / 6;
        let z1 = (nf + 1.0) * (k as f64 + 1.0) * (nf + 3.0) / 6.0
            / ((nf + 1.0) * (k as f64 + 1.0) - 6.0)
            * mskew;
        let p_skew = chi2_sf(z1, df_skew as f64);
        let z2 = (mkurt - k as f64 * (k as f64 + 2.0)) / (8.0 * k as f64 * (k as f64 + 2.0) / nf).sqrt();
        let chi2_kurt = z2 * z2;
        let p_kurt = chi2_sf(chi2_kurt, 1.0);
        let (hz, p_hz, e_hz, v_hz, z_hz) = henze_zirkler(&rows, &mean, &cov_n);
        let (dh_chi2, df_dh, p_dh, u_dh) = doornik_hansen(&rows);
        if !quiet {
            println!();
            println!("Test for multivariate normality");
            println!(
                "     Mardia mSkewness = {:>11.6}      chi2({}) = {:>11.3}   Prob>chi2 = {:>7.4}",
                mskew, df_skew, z1, p_skew
            );
            println!(
                "     Mardia mKurtosis = {:>11.5}       chi2(1) = {:>11.3}   Prob>chi2 = {:>7.4}",
                mkurt, chi2_kurt, p_kurt
            );
            println!(
                "     Henze-Zirkler    = {:>11.7}       chi2(1) = {:>11.3}   Prob>chi2 = {:>7.4}",
                hz, z_hz * z_hz, p_hz
            );
            println!(
                "     Doornik-Hansen                       chi2({}) = {:>11.3}   Prob>chi2 = {:>7.4}",
                df_dh, dh_chi2, p_dh
            );
        }
        self.r_results.clear();
        for (k_, v) in [
            ("mskew", mskew),
            ("chi2_mskew", z1),
            ("df_mskew", df_skew as f64),
            ("p_mskew", p_skew),
            ("mkurt", mkurt),
            ("chi2_mkurt", chi2_kurt),
            ("z_mkurt", z2),
            ("p_mkurt", p_kurt),
            ("hz", hz),
            ("z_hz", z_hz),
            ("E_hz", e_hz),
            ("V_hz", v_hz),
            ("p_hz", p_hz),
            ("chi2_dh", dh_chi2),
            ("df_dh", df_dh as f64),
            ("p_dh", p_dh),
        ] {
            self.r_results.insert(k_.to_string(), Cell::Number(v));
        }
        self.r_matrices
            .insert("U_dh".to_string(), to_stata_matrix(k, 4, &u_dh));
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

#[derive(Clone)]
pub(super) struct QuartetStat {
    pub name: &'static str,
    pub stat: f64,
    pub df1: f64,
    pub df2: f64,
    pub f: f64,
    pub p: f64,
    pub kind: &'static str,
}

/// Compute Wilks, Pillai, Lawley-Hotelling, and Roy statistics and their
/// approximate/exact F transformations.
pub(super) fn manova_quartet(h: &Mat, e: &Mat, p: f64, df_h: f64, df_e: f64) -> (Vec<f64>, Vec<QuartetStat>) {
    let e_inv = inverse(e).unwrap_or_else(|_| eye(e.len()));
    let eh = matmul(&e_inv, h);
    // symmetrize for eigen (E^-1 H has real eigenvalues; use B^{-1/2} formulation)
    let (evals, _) = generalized_eigen_symmetric(h, e);
    let lambdas: Vec<f64> = evals.into_iter().filter(|&v| v > 1e-12).collect();
    let s = p.min(df_h);
    let wilks: f64 = (0..lambdas.len()).map(|i| 1.0 / (1.0 + lambdas[i])).product();
    let pillai: f64 = lambdas.iter().map(|l| l / (1.0 + l)).sum();
    let lh: f64 = lambdas.iter().sum();
    let roy = lambdas.first().copied().unwrap_or(0.0);
    let _ = eh;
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
        QuartetStat { name: "W", stat: wilks, df1: df1_w, df2: df2_w, f: f_w, p: p_w, kind: kind_w },
        QuartetStat { name: "P", stat: pillai, df1: df1_p, df2: df2_p, f: f_p, p: p_p, kind: kind_p },
        QuartetStat { name: "L", stat: lh, df1: df1_l, df2: df2_l, f: f_l, p: p_l, kind: kind_l },
        QuartetStat { name: "R", stat: roy, df1: df1_r, df2: df2_r, f: f_r, p: p_r, kind: kind_r },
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
            .find(|(k, _)| *k == s.name)
            .map(|(_, l)| *l)
            .unwrap_or(s.name);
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
            let key = match s.name {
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
    let t = t1 / (n * n)
        - 2.0 * (1.0 + beta2).powf(-(k as f64) / 2.0) * t2 / n
        + (1.0 + 2.0 * beta2).powf(-(k as f64) / 2.0);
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
    let vz = (1.0 + var_t / (e_t * e_t)).ln().max(0.0).sqrt();
    let ez = e_t.ln() - vz / 2.0;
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
    let mut u = zeros(k, 4);
    let mut chi2 = 0.0;
    let nf = n as f64;
    for j in 0..k {
        // transform rows to orthonormal coordinates: y = (Xc/sd) * H_j * lambda_j^{-1/2}
        let lam = evals[j].max(1e-30).sqrt();
        let mut y = vec![0.0; n];
        for (ri, r) in rows.iter().enumerate() {
            let mut s = 0.0;
            for t in 0..k {
                let z = (r[t] - mean[t]) / sd[t].max(1e-30);
                s += z * h[t][j];
            }
            y[ri] = s / lam;
        }
        let m2 = 1.0;
        let m3 = y.iter().map(|v| v.powi(3)).sum::<f64>() / nf;
        let m4 = y.iter().map(|v| v.powi(4)).sum::<f64>() / nf;
        let b1 = m3 * m3; // squared skewness? D'Agostino uses sqrt(b1) = m3
        let sqrt_b1 = m3;
        let b2 = m4 / m2;
        // skewness z1
        let y_skew = sqrt_b1
            * ((nf + 1.0) * (nf + 3.0) / (6.0 * (nf - 2.0))).sqrt();
        let beta2 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
            / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
        let omega2 = -1.0 + (2.0 * (beta2 - 1.0)).sqrt();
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

pub(super) fn exec_mv_plot(interp: &mut Interpreter, name: &str, rest: &str, quiet: bool) -> Result<(), String> {
    let _ = rest;
    if !quiet && !interp.options.quiet {
        println!("[dodo] skipping GUI/graph command: {name}");
    }
    Ok(())
}

pub(super) fn exec_rotate_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest.trim());
    let opt_low = options.to_ascii_lowercase();
    let _ = main;
    let normalize = opt_low.contains("normalize") || opt_low.contains("normal");
    let a = if let Some(sm) = interp.e_matrices.get("L") {
        stata_to_mat(sm)
    } else if let Some((name, sm)) = interp.r_matrices.iter().next() {
        let _ = name;
        stata_to_mat(sm)
    } else {
        return Err(rc_err(301, "last estimates not found"));
    };
    let p = a.len();
    let k = a.first().map_or(0, Vec::len);
    let (mut at, t) = varimax_rotation(&a, normalize);
    // Normalize sign convention: make largest absolute loading in each column positive.
    for j in 0..k {
        let mut best_i = 0;
        for i in 0..p {
            if at[i][j].abs() > at[best_i][j].abs() { best_i = i; }
        }
        if at[best_i][j] < 0.0 {
            for i in 0..p { at[i][j] = -at[i][j]; }
        }
    }
    let flat_at: Vec<f64> = at.iter().flatten().copied().collect();
    let flat_t: Vec<f64> = t.iter().flatten().copied().collect();
    let old_names = interp.e_matrices.get("L").map(|sm| (sm.row_names.clone(), sm.col_names.clone()));
    let mut at_mat = StataMatrix::new(p, k, flat_at);
    if let Some((rn, cn)) = &old_names {
        at_mat.row_names = rn.clone();
        at_mat.col_names = cn.clone();
    }
    if at_mat.row_names.len() < p { at_mat.row_names = (1..=p).map(|i| format!("c{i}")).collect(); }
    if at_mat.col_names.len() < k { at_mat.col_names = (1..=k).map(|j| format!("Factor{j}")).collect(); }
    let mut t_mat = StataMatrix::new(k, k, flat_t);
    t_mat.row_names = at_mat.col_names.clone();
    t_mat.col_names = at_mat.col_names.clone();
    interp.e_matrices.insert("L".to_string(), at_mat.clone());
    interp.r_matrices.insert("AT".to_string(), at_mat.clone());
    interp.r_matrices.insert("T".to_string(), t_mat);
    interp.e_results.insert("rotation".to_string(), Cell::String("varimax".to_string()));
    if !quiet {
        println!("Factor analysis/correlation                        Rotated");
        print!("  {:14}", "Variable");
        for j in 0..k { print!("   Factor{:>2}", j + 1); }
        println!();
        for i in 0..p {
            print!("  {:14}", at_mat.row_names.get(i).cloned().unwrap_or_else(|| format!("c{}", i + 1)));
            for j in 0..k { print!("   {:>8.4}", at[i][j]); }
            println!();
        }
    }
    Ok(())
}

fn varimax_rotation(loadings: &Mat, normalize: bool) -> (Mat, Mat) {
    let p = loadings.len();
    let k = loadings.first().map_or(0, Vec::len);
    let mut a: Vec<Vec<f64>> = loadings.clone();
    let mut norms = vec![1.0; p];
    if normalize {
        for i in 0..p {
            let ss: f64 = a[i].iter().map(|v| v * v).sum();
            norms[i] = if ss > 1e-12 { ss.sqrt() } else { 1.0 };
            for j in 0..k { a[i][j] /= norms[i]; }
        }
    }
    let mut t = eye(k);
    if k >= 2 {
        for _iter in 0..100 {
            let mut max_rot = 0.0f64;
            for r in 0..k {
                for c in (r + 1)..k {
                    let mut a_sum = 0.0; let mut b_sum = 0.0; let mut c_sum = 0.0; let mut d_sum = 0.0;
                    for i in 0..p {
                        let x = a[i][r]; let y = a[i][c];
                        let u2 = x * x - y * y;
                        let v2 = 2.0 * x * y;
                        a_sum += u2;
                        b_sum += v2;
                        c_sum += u2 * u2 - v2 * v2;
                        d_sum += 2.0 * u2 * v2;
                    }
                    let phi = 0.25 * (d_sum - 2.0 * a_sum * b_sum / p as f64).atan2(c_sum - (a_sum * a_sum - b_sum * b_sum) / p as f64);
                    let ang = phi;
                    if ang.abs() > max_rot { max_rot = ang.abs(); }
                    let cs = ang.cos();
                    let sn = ang.sin();
                    if ang.abs() > 1e-12 {
                        for i in 0..p {
                            let x = a[i][r];
                            let y = a[i][c];
                            a[i][r] = cs * x + sn * y;
                            a[i][c] = -sn * x + cs * y;
                        }
                        for i in 0..k {
                            let x = t[i][r];
                            let y = t[i][c];
                            t[i][r] = cs * x + sn * y;
                            t[i][c] = -sn * x + cs * y;
                        }
                    }
                }
            }
            if max_rot < 1e-10 { break; }
        }
    }
    if normalize {
        for i in 0..p { for j in 0..k { a[i][j] *= norms[i]; } }
    }
    (a, t)
}

pub(super) fn exec_rotatemat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest.trim());
    let mname = strip_quotes(main.trim()).to_string();
    if mname.is_empty() {
        return Err(rc_err(198, "rotatemat requires a matrix name"));
    }
    let sm = interp.eval_matrix_expr(&mname)
        .or_else(|_| interp.matrices.get(&mname).cloned().ok_or_else(|| format!("matrix {mname} not found")))?;
    let a = stata_to_mat(&sm);
    let opt_low = options.to_ascii_lowercase();
    let normalize = opt_low.contains("normalize");
    let (at, t) = varimax_rotation(&a, normalize);
    let p = a.len();
    let k = a.first().map_or(0, Vec::len);
    let flat_at: Vec<f64> = at.iter().flatten().copied().collect();
    let flat_t: Vec<f64> = t.iter().flatten().copied().collect();
    let mut at_mat = StataMatrix::new(p, k, flat_at);
    at_mat.row_names = sm.row_names.clone();
    at_mat.col_names = sm.col_names.clone();
    if at_mat.row_names.len() < p { at_mat.row_names = (0..p).map(|i| format!("r{}", i + 1)).collect(); }
    if at_mat.col_names.len() < k { at_mat.col_names = (0..k).map(|j| format!("c{}", j + 1)).collect(); }
    let mut t_mat = StataMatrix::new(k, k, flat_t);
    t_mat.row_names = at_mat.col_names.clone();
    t_mat.col_names = at_mat.col_names.clone();
    interp.r_matrices.insert("AT".to_string(), at_mat);
    interp.r_matrices.insert("T".to_string(), t_mat);
    if !quiet && !interp.options.quiet {
        println!("Rotation matrix");
    }
    Ok(())
}
