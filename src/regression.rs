use std::collections::{BTreeSet, HashMap};

use crate::dataset::{Cell, Dataset};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VceMode {
    Ols,
    Robust,
    Cluster(String),
}

#[derive(Debug, Clone)]
pub enum DesignTerm {
    Continuous(usize),
    Indicator { col: usize, level: f64 },
    Product(Vec<DesignTerm>),
}

impl DesignTerm {
    pub fn eval(&self, row: &[Cell]) -> Option<f64> {
        match self {
            DesignTerm::Continuous(col) => row.get(*col).and_then(Cell::as_number),
            DesignTerm::Indicator { col, level } => {
                let v = row.get(*col).and_then(Cell::as_number)?;
                Some(if (v - *level).abs() == 0.0 { 1.0 } else { 0.0 })
            }
            DesignTerm::Product(parts) => {
                let mut prod = 1.0;
                for part in parts {
                    prod *= part.eval(row)?;
                }
                Some(prod)
            }
        }
    }
}

#[derive(Debug, Clone)]
pub struct FittedRegression {
    pub depvar_col: usize,
    pub depvar_name: String,
    pub term_names: Vec<String>,
    pub terms: Vec<DesignTerm>,
    pub coefs: Vec<f64>,
    pub ses: Vec<f64>,
    pub noconstant: bool,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub df_m: usize,
    pub df_r: usize,
    pub mss: f64,
    pub rss: f64,
    pub r2: f64,
    pub r2_a: f64,
    pub rmse: f64,
    pub f_stat: Option<f64>,
    pub rank: usize,
    pub vce: VceMode,
    pub n_clust: Option<usize>,
}

impl FittedRegression {
    pub fn predict_xb(&self, dataset: &Dataset, row: usize) -> Option<f64> {
        let cells = dataset.rows.get(row)?;
        let mut pred = 0.0;
        for (idx, term) in self.terms.iter().enumerate() {
            let x = term.eval(cells)?;
            pred += x * self.coefs[idx];
        }
        if !self.noconstant {
            pred += *self.coefs.last().unwrap_or(&0.0);
        }
        Some(pred)
    }

    pub fn predict_residual(&self, dataset: &Dataset, row: usize) -> Option<f64> {
        let y = dataset.rows.get(row)?.get(self.depvar_col)?.as_number()?;
        let xb = self.predict_xb(dataset, row)?;
        Some(y - xb)
    }

    pub fn to_e_results(&self) -> HashMap<String, Cell> {
        let mut map = HashMap::new();
        map.insert("N".to_string(), Cell::Number(self.n_obs as f64));
        map.insert("df_m".to_string(), Cell::Number(self.df_m as f64));
        map.insert("df_r".to_string(), Cell::Number(self.df_r as f64));
        map.insert("mss".to_string(), Cell::Number(self.mss));
        map.insert("rss".to_string(), Cell::Number(self.rss));
        map.insert("r2".to_string(), Cell::Number(self.r2));
        map.insert("r2_a".to_string(), Cell::Number(self.r2_a));
        map.insert("rmse".to_string(), Cell::Number(self.rmse));
        map.insert("rank".to_string(), Cell::Number(self.rank as f64));
        if let Some(f) = self.f_stat {
            map.insert("F".to_string(), Cell::Number(f));
        }
        map.insert("cmd".to_string(), Cell::String("regress".to_string()));
        map.insert("depvar".to_string(), Cell::String(self.depvar_name.clone()));
        map.insert("model".to_string(), Cell::String("ols".to_string()));
        match &self.vce {
            VceMode::Ols => {
                map.insert("vce".to_string(), Cell::String("ols".to_string()));
            }
            VceMode::Robust => {
                map.insert("vce".to_string(), Cell::String("robust".to_string()));
                map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            VceMode::Cluster(cvar) => {
                map.insert("vce".to_string(), Cell::String("cluster".to_string()));
                map.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
                map.insert("clustvar".to_string(), Cell::String(cvar.clone()));
                if let Some(g) = self.n_clust {
                    map.insert("N_clust".to_string(), Cell::Number(g as f64));
                }
            }
        }
        map
    }

    pub fn coef_map(&self) -> HashMap<String, f64> {
        let mut map = HashMap::new();
        for (idx, name) in self.term_names.iter().enumerate() {
            map.insert(name.clone(), self.coefs[idx]);
        }
        if !self.noconstant {
            if let Some(&cons) = self.coefs.last() {
                map.insert("_cons".to_string(), cons);
            }
        }
        map
    }

    pub fn se_map(&self) -> HashMap<String, f64> {
        let mut map = HashMap::new();
        for (idx, name) in self.term_names.iter().enumerate() {
            map.insert(name.clone(), self.ses[idx]);
        }
        if !self.noconstant {
            if let Some(&cons) = self.ses.last() {
                map.insert("_cons".to_string(), cons);
            }
        }
        map
    }
}

pub fn fit_ols(
    dataset: &Dataset,
    depvar: &str,
    rhs_tokens: &[String],
    mask: &[bool],
    noconstant: bool,
    vce: VceMode,
) -> Result<FittedRegression, String> {
    let depvar_col = dataset.column_index(depvar)?;
    let depvar_name = dataset.variables[depvar_col].name.clone();
    let cluster_col = match &vce {
        VceMode::Cluster(cvar) => Some(dataset.column_index(cvar)?),
        _ => None,
    };

    // First identify rows where mask is true and all referenced variables are non-missing.
    let referenced_cols = collect_referenced_columns(dataset, rhs_tokens)?;
    let mut est_rows = Vec::new();
    let mut sample_mask = vec![false; dataset.row_count()];
    for (row_idx, row) in dataset.rows.iter().enumerate() {
        if !mask[row_idx] {
            continue;
        }
        if row[depvar_col].as_number().is_none() {
            continue;
        }
        if let Some(ccol) = cluster_col {
            if row[ccol].is_missing() {
                continue;
            }
        }
        if referenced_cols
            .iter()
            .any(|&col| row[col].as_number().is_none())
        {
            continue;
        }
        est_rows.push(row_idx);
        sample_mask[row_idx] = true;
    }

    let n = est_rows.len();
    if n == 0 {
        return Err("no observations".to_string());
    }

    // Expand RHS tokens (including i.var, c.a#c.b, c.a##i.b, etc.) using est_rows levels.
    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = expand_rhs_token(dataset, token, &est_rows)?;
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }

    let p = terms.len() + if noconstant { 0 } else { 1 };
    if p == 0 {
        return Err("regress requires at least one regressor or constant".to_string());
    }
    if n < p {
        return Err(format!("insufficient observations ({n}) for {p} parameters"));
    }

    // Build design matrix A (row-major n x p) and response y (length n).
    let mut a = vec![vec![0.0_f64; p]; n];
    let mut y = vec![0.0_f64; n];
    for (i, &row_idx) in est_rows.iter().enumerate() {
        let row = &dataset.rows[row_idx];
        y[i] = row[depvar_col].as_number().unwrap();
        for (j, term) in terms.iter().enumerate() {
            a[i][j] = term.eval(row).unwrap();
        }
        if !noconstant {
            a[i][p - 1] = 1.0;
        }
    }

    let (coefs, r_mat, rank) = solve_ols_qr(a.clone(), y.clone());

    // Compute fitted values, residuals, RSS, TSS, MSS, R^2, adj R^2, RMSE, F, and SEs.
    let mut rss = 0.0;
    let y_mean = y.iter().sum::<f64>() / (n as f64);
    let mut tss = 0.0;
    let mut resids = Vec::with_capacity(n);
    for i in 0..n {
        let mut xb = 0.0;
        for j in 0..p {
            xb += a[i][j] * coefs[j];
        }
        let resid = y[i] - xb;
        resids.push(resid);
        rss += resid * resid;
        if noconstant {
            tss += y[i] * y[i];
        } else {
            let dy = y[i] - y_mean;
            tss += dy * dy;
        }
    }
    let mss = (tss - rss).max(0.0);
    let df_m = if noconstant { rank } else { rank.saturating_sub(1) };
    let df_r = n.saturating_sub(rank);
    let r2 = if tss > 0.0 { mss / tss } else { 0.0 };
    let r2_a = if df_r > 0 {
        let denom_df = if noconstant { n } else { n.saturating_sub(1) };
        if denom_df > 0 {
            1.0 - (1.0 - r2) * (denom_df as f64) / (df_r as f64)
        } else {
            r2
        }
    } else {
        f64::NAN
    };
    let rmse = if df_r > 0 {
        (rss / (df_r as f64)).sqrt()
    } else {
        0.0
    };
    let f_stat = if df_m > 0 && df_r > 0 && rss > 0.0 {
        Some((mss / (df_m as f64)) / (rss / (df_r as f64)))
    } else {
        None
    };

    let (ses, n_clust) = match &vce {
        VceMode::Ols => (compute_standard_errors(&r_mat, p, rmse), None),
        VceMode::Robust => {
            let scale = if df_r > 0 { (n as f64) / (df_r as f64) } else { 1.0 };
            let mut meat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let e2 = resids[i] * resids[i];
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += e2 * a[i][j] * a[i][k];
                    }
                }
            }
            (compute_sandwich_ses(&r_mat, &meat, p, scale), None)
        }
        VceMode::Cluster(_) => {
            let ccol = cluster_col.unwrap();
            let mut cluster_scores: HashMap<String, Vec<f64>> = HashMap::new();
            for (i, &row_idx) in est_rows.iter().enumerate() {
                let ckey = match &dataset.rows[row_idx][ccol] {
                    Cell::Number(v) => format!("{v}"),
                    Cell::String(s) => s.clone(),
                    _ => String::new(),
                };
                let score = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for j in 0..p {
                    score[j] += resids[i] * a[i][j];
                }
            }
            let g = cluster_scores.len();
            if g < 2 {
                return Err("vce(cluster) requires at least 2 clusters".to_string());
            }
            let mut meat = vec![vec![0.0; p]; p];
            for u in cluster_scores.values() {
                for j in 0..p {
                    for k in 0..p {
                        meat[j][k] += u[j] * u[k];
                    }
                }
            }
            let scale = if df_r > 0 {
                ((g as f64) / ((g - 1) as f64)) * (((n - 1) as f64) / (df_r as f64))
            } else {
                1.0
            };
            (compute_sandwich_ses(&r_mat, &meat, p, scale), Some(g))
        }
    };

    Ok(FittedRegression {
        depvar_col,
        depvar_name,
        term_names,
        terms,
        coefs,
        ses,
        noconstant,
        sample_mask,
        n_obs: n,
        df_m,
        df_r,
        mss,
        rss,
        r2,
        r2_a,
        rmse,
        f_stat,
        rank,
        vce,
        n_clust,
    })
}

fn collect_referenced_columns(
    dataset: &Dataset,
    rhs_tokens: &[String],
) -> Result<Vec<usize>, String> {
    let mut cols = Vec::new();
    for token in rhs_tokens {
        for part in token.split('#').filter(|s| !s.is_empty()) {
            let var_name = strip_factor_prefix(part).1;
            let idx = dataset.column_index(var_name)?;
            if !cols.contains(&idx) {
                cols.push(idx);
            }
        }
    }
    Ok(cols)
}

fn strip_factor_prefix(part: &str) -> (bool, &str) {
    if let Some(rest) = part.strip_prefix("i.").or_else(|| part.strip_prefix("I.")) {
        (true, rest)
    } else if let Some(rest) = part.strip_prefix("c.").or_else(|| part.strip_prefix("C.")) {
        (false, rest)
    } else {
        (false, part)
    }
}

fn expand_single_factor(
    dataset: &Dataset,
    part: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    let (is_factor, var_name) = strip_factor_prefix(part);
    let col = dataset.column_index(var_name)?;
    let canon = dataset.variables[col].name.clone();
    if !is_factor {
        return Ok(vec![(canon, DesignTerm::Continuous(col))]);
    }
    let mut level_bits: BTreeSet<u64> = BTreeSet::new();
    let mut levels: Vec<f64> = Vec::new();
    for &row_idx in est_rows {
        if let Some(val) = dataset.rows[row_idx][col].as_number() {
            let norm = if val == 0.0 { 0.0 } else { val };
            if level_bits.insert(norm.to_bits()) {
                levels.push(norm);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    // Omit lowest level as Stata's default base category.
    let mut out = Vec::new();
    for level in levels.into_iter().skip(1) {
        let label = if level.fract() == 0.0 {
            format!("{level:.0}.{canon}")
        } else {
            format!("{level}.{canon}")
        };
        out.push((label, DesignTerm::Indicator { col, level }));
    }
    Ok(out)
}

fn expand_rhs_token(
    dataset: &Dataset,
    token: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    if token.contains("##") {
        let parts: Vec<&str> = token.split("##").collect();
        if parts.len() != 2 {
            return Err(format!("only two-way ## interactions are supported: {token}"));
        }
        let left = expand_single_factor(dataset, parts[0], est_rows)?;
        let right = expand_single_factor(dataset, parts[1], est_rows)?;
        let mut out = Vec::new();
        out.extend(left.clone());
        out.extend(right.clone());
        for (ln, lt) in &left {
            for (rn, rt) in &right {
                out.push((
                    format!("{ln}#{rn}"),
                    DesignTerm::Product(vec![lt.clone(), rt.clone()]),
                ));
            }
        }
        return Ok(out);
    }
    if token.contains('#') {
        let parts: Vec<&str> = token.split('#').collect();
        let mut acc: Vec<(String, Vec<DesignTerm>)> = vec![(String::new(), Vec::new())];
        for part in parts {
            let expanded = expand_single_factor(dataset, part, est_rows)?;
            let mut next = Vec::new();
            for (acc_name, acc_terms) in &acc {
                for (en, et) in &expanded {
                    let name = if acc_name.is_empty() {
                        en.clone()
                    } else {
                        format!("{acc_name}#{en}")
                    };
                    let mut combined = acc_terms.clone();
                    combined.push(et.clone());
                    next.push((name, combined));
                }
            }
            acc = next;
        }
        return Ok(acc
            .into_iter()
            .map(|(name, terms)| (name, DesignTerm::Product(terms)))
            .collect());
    }
    expand_single_factor(dataset, token, est_rows)
}

/// Householder QR least-squares solver for `min ||A b - y||_2`.
/// Returns `(coefs, R_upper_p_by_p, rank)`.
fn solve_ols_qr(mut a: Vec<Vec<f64>>, mut y: Vec<f64>) -> (Vec<f64>, Vec<Vec<f64>>, usize) {
    let n = a.len();
    let p = a[0].len();

    for k in 0..p.min(n) {
        let mut norm_sq = 0.0;
        for row in a.iter().take(n).skip(k) {
            norm_sq += row[k] * row[k];
        }
        let norm = norm_sq.sqrt();
        if norm < 1e-14 {
            continue;
        }
        let sign = if a[k][k] >= 0.0 { 1.0 } else { -1.0 };
        let u0 = a[k][k] + sign * norm;
        let mut v = vec![0.0; n - k];
        v[0] = u0;
        for i in 1..(n - k) {
            v[i] = a[k + i][k];
        }
        let v_norm_sq: f64 = v.iter().map(|x| x * x).sum();
        if v_norm_sq < 1e-30 {
            continue;
        }
        let beta = 2.0 / v_norm_sq;

        // Apply reflector to remaining columns k..p
        #[allow(clippy::needless_range_loop)]
        for j in k..p {
            let mut dot = 0.0;
            for i in 0..(n - k) {
                dot += v[i] * a[k + i][j];
            }
            let scale = beta * dot;
            for i in 0..(n - k) {
                a[k + i][j] -= scale * v[i];
            }
        }

        // Apply reflector to y
        let mut dot_y = 0.0;
        for i in 0..(n - k) {
            dot_y += v[i] * y[k + i];
        }
        let scale_y = beta * dot_y;
        for i in 0..(n - k) {
            y[k + i] -= scale_y * v[i];
        }
    }

    let mut r_mat = vec![vec![0.0; p]; p];
    let mut rank = 0usize;
    for i in 0..p {
        for j in i..p {
            r_mat[i][j] = a[i][j];
        }
        if r_mat[i][i].abs() > 1e-10 {
            rank += 1;
        }
    }

    // Back-substitution for R b = Q^T y
    let mut coefs = vec![0.0; p];
    for i in (0..p).rev() {
        if r_mat[i][i].abs() <= 1e-10 {
            coefs[i] = 0.0;
            continue;
        }
        let mut sum = y[i];
        for j in (i + 1)..p {
            sum -= r_mat[i][j] * coefs[j];
        }
        coefs[i] = sum / r_mat[i][i];
    }

    (coefs, r_mat, rank)
}

fn compute_standard_errors(r_mat: &[Vec<f64>], p: usize, rmse: f64) -> Vec<f64> {
    let xtx_inv = compute_xtx_inv(r_mat, p);
    let mut ses = vec![0.0; p];
    for i in 0..p {
        ses[i] = rmse * xtx_inv[i][i].max(0.0).sqrt();
    }
    ses
}

fn compute_sandwich_ses(r_mat: &[Vec<f64>], meat: &[Vec<f64>], p: usize, scale: f64) -> Vec<f64> {
    let bread = compute_xtx_inv(r_mat, p);
    // V_ii = scale * sum_{j,k} bread[i][j] * meat[j][k] * bread[k][i]
    let mut ses = vec![0.0; p];
    for i in 0..p {
        let mut var_i = 0.0;
        for j in 0..p {
            let bij = bread[i][j];
            for k in 0..p {
                var_i += bij * meat[j][k] * bread[k][i];
            }
        }
        ses[i] = (scale * var_i).max(0.0).sqrt();
    }
    ses
}

fn compute_xtx_inv(r_mat: &[Vec<f64>], p: usize) -> Vec<Vec<f64>> {
    // Solve R * r_inv = I via back-substitution; (X'X)^-1 = r_inv * r_inv^T.
    let mut r_inv = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for col in 0..p {
        for i in (0..=col).rev() {
            if r_mat[i][i].abs() <= 1e-10 {
                continue;
            }
            let mut sum = if i == col { 1.0 } else { 0.0 };
            for j in (i + 1)..=col {
                sum -= r_mat[i][j] * r_inv[j][col];
            }
            r_inv[i][col] = sum / r_mat[i][i];
        }
    }
    let mut xtx_inv = vec![vec![0.0; p]; p];
    #[allow(clippy::needless_range_loop)]
    for i in 0..p {
        for j in 0..p {
            let mut sum = 0.0;
            for k in 0..p {
                sum += r_inv[i][k] * r_inv[j][k];
            }
            xtx_inv[i][j] = sum;
        }
    }
    xtx_inv
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qr_solves_exact_linear_system() {
        // y = 2 + 3*x
        let a = vec![
            vec![1.0, 1.0],
            vec![2.0, 1.0],
            vec![3.0, 1.0],
            vec![4.0, 1.0],
        ];
        let y = vec![5.0, 8.0, 11.0, 14.0];
        let (coefs, _, rank) = solve_ols_qr(a, y);
        assert_eq!(rank, 2);
        assert!((coefs[0] - 3.0).abs() < 1e-12);
        assert!((coefs[1] - 2.0).abs() < 1e-12);
    }
}
