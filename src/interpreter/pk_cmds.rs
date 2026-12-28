//! Pharmacokinetic commands: `pkexamine`, `pkcollapse`, `pkshape`, `pkcross`,
//! `pkequiv`, and `pksumm`.

use std::collections::{BTreeMap, BTreeSet, HashMap};

use super::*;

type FactorCodeMaps = Result<(HashMap<String, Vec<String>>, HashMap<String, Vec<usize>>), String>;

#[derive(Debug, Clone, Copy)]
struct PkMeasures {
    auc: f64,
    auc_line: f64,
    auc_exp: f64,
    auc_ln: f64,
    half: f64,
    ke: f64,
    cmax: f64,
    tmax: f64,
    tomc: f64,
    /// Linear tail regression coefficients (intercept, slope) for plotting.
    lin_fit: Option<(f64, f64)>,
    /// Exponential AFT tail regression coefficients (intercept, slope) for plotting.
    exp_fit: Option<(f64, f64)>,
}

const PK_ALL_STATS: [&str; 9] = [
    "auc", "aucline", "aucexp", "auclog", "half", "ke", "cmax", "tomc", "tmax",
];

impl PkMeasures {
    fn get(self, name: &str) -> Option<f64> {
        match name {
            "auc" => Some(self.auc),
            "aucline" => Some(self.auc_line),
            "aucexp" => Some(self.auc_exp),
            "auclog" => Some(self.auc_ln),
            "half" => Some(self.half),
            "ke" => Some(self.ke),
            "cmax" => Some(self.cmax),
            "tmax" => Some(self.tmax),
            "tomc" => Some(self.tomc),
            _ => None,
        }
    }
}

/// Average concentration values across duplicate time points (assumes sorted by time).
fn unique_sorted_time_conc(mut pairs: Vec<(f64, f64)>) -> (Vec<f64>, Vec<f64>) {
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut ux = Vec::with_capacity(pairs.len());
    let mut uy = Vec::with_capacity(pairs.len());
    let mut i = 0;
    while i < pairs.len() {
        let t0 = pairs[i].0;
        let mut sum_c = pairs[i].1;
        let mut cnt = 1usize;
        i += 1;
        while i < pairs.len() && (pairs[i].0 - t0).abs() == 0.0 {
            sum_c += pairs[i].1;
            cnt += 1;
            i += 1;
        }
        ux.push(t0);
        uy.push(sum_c / (cnt as f64));
    }
    (ux, uy)
}

/// Integrate (x, y) using clamped cubic splines with 3-point quadratic endpoint
/// derivatives (matching Stata's `integ` and `pkexamine` default).
fn integrate_auc(xs: &[f64], ys: &[f64], trapezoid: bool) -> f64 {
    let m = xs.len();
    if m < 2 {
        return f64::NAN;
    }
    if trapezoid || m < 3 {
        let mut s = 0.0;
        for i in 0..(m - 1) {
            let h = xs[i + 1] - xs[i];
            s += 0.5 * h * (ys[i] + ys[i + 1]);
        }
        return s;
    }
    let yp1 = (ys[0] - ys[1]) / (xs[0] - xs[1])
        + (ys[0] - ys[2]) / (xs[0] - xs[2])
        - (ys[1] - ys[2]) / (xs[1] - xs[2]);
    let ypn = (ys[m - 1] - ys[m - 2]) / (xs[m - 1] - xs[m - 2])
        + (ys[m - 1] - ys[m - 3]) / (xs[m - 1] - xs[m - 3])
        - (ys[m - 2] - ys[m - 3]) / (xs[m - 2] - xs[m - 3]);

    let mut sub = vec![0.0; m];
    let mut diag = vec![0.0; m];
    let mut sup = vec![0.0; m];
    let mut rhs = vec![0.0; m];

    let h0 = xs[1] - xs[0];
    diag[0] = h0 / 3.0;
    sup[0] = h0 / 6.0;
    rhs[0] = (ys[1] - ys[0]) / h0 - yp1;
    for i in 1..(m - 1) {
        let hp = xs[i] - xs[i - 1];
        let hn = xs[i + 1] - xs[i];
        sub[i] = hp / 6.0;
        diag[i] = (hp + hn) / 3.0;
        sup[i] = hn / 6.0;
        rhs[i] = (ys[i + 1] - ys[i]) / hn - (ys[i] - ys[i - 1]) / hp;
    }
    let hm = xs[m - 1] - xs[m - 2];
    sub[m - 1] = hm / 6.0;
    diag[m - 1] = hm / 3.0;
    rhs[m - 1] = ypn - (ys[m - 1] - ys[m - 2]) / hm;

    for i in 1..m {
        let w = sub[i] / diag[i - 1];
        diag[i] -= w * sup[i - 1];
        rhs[i] -= w * rhs[i - 1];
    }
    let mut y2 = vec![0.0; m];
    y2[m - 1] = rhs[m - 1] / diag[m - 1];
    for i in (0..(m - 1)).rev() {
        y2[i] = (rhs[i] - sup[i] * y2[i + 1]) / diag[i];
    }
    let mut sum = 0.0;
    for i in 0..(m - 1) {
        let h = xs[i + 1] - xs[i];
        sum += 0.5 * h * (ys[i] + ys[i + 1]) - (h * h * h / 24.0) * (y2[i] + y2[i + 1]);
    }
    sum
}

/// Simple OLS of y on x returning (intercept, slope).
fn ols_simple(xs: &[f64], ys: &[f64]) -> Option<(f64, f64)> {
    let n = xs.len();
    if n < 2 || n != ys.len() {
        return None;
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        sxx += dx * dx;
        sxy += dx * (y - my);
    }
    if sxx <= 1e-18 {
        return None;
    }
    let b1 = sxy / sxx;
    let b0 = my - b1 * mx;
    if b0.is_finite() && b1.is_finite() {
        Some((b0, b1))
    } else {
        None
    }
}

/// Exponential AFT regression (c_i ~ Exp(mu_i), mu_i = exp(b0 + b1 * t_i))
/// via Newton-Raphson with backtracking line search.
fn fit_exp_aft(xs: &[f64], ys: &[f64]) -> Option<(f64, f64)> {
    let pos_x: Vec<f64> = xs
        .iter()
        .zip(ys.iter())
        .filter(|(_, &y)| y > 0.0 && y.is_finite())
        .map(|(&x, _)| x)
        .collect();
    let pos_y: Vec<f64> = ys
        .iter()
        .copied()
        .filter(|&y| y > 0.0 && y.is_finite())
        .collect();
    if pos_x.len() < 2 {
        return None;
    }
    let lny: Vec<f64> = pos_y.iter().map(|&y| y.ln()).collect();
    let (mut b0, mut b1) = ols_simple(&pos_x, &lny)?;

    // Center x for numerical conditioning during Newton-Raphson.
    let mx = pos_x.iter().sum::<f64>() / (pos_x.len() as f64);
    let cx: Vec<f64> = pos_x.iter().map(|&x| x - mx).collect();
    let mut a0 = b0 + b1 * mx;
    let mut a1 = b1;

    let loglik = |a0: f64, a1: f64| -> f64 {
        let mut ll = 0.0;
        for (&x, &y) in cx.iter().zip(pos_y.iter()) {
            let eta = (a0 + a1 * x).clamp(-50.0, 50.0);
            ll += -eta - y * (-eta).exp();
        }
        ll
    };

    let mut cur_ll = loglik(a0, a1);
    for _ in 0..100 {
        let mut g0 = 0.0;
        let mut g1 = 0.0;
        let mut h00 = 0.0;
        let mut h01 = 0.0;
        let mut h11 = 0.0;
        for (&x, &y) in cx.iter().zip(pos_y.iter()) {
            let eta = (a0 + a1 * x).clamp(-50.0, 50.0);
            let r = y * (-eta).exp();
            let d = r - 1.0;
            g0 += d;
            g1 += x * d;
            h00 += r;
            h01 += x * r;
            h11 += x * x * r;
        }
        let det = h00 * h11 - h01 * h01;
        if !det.is_finite() || det.abs() < 1e-18 {
            break;
        }
        let step0 = (h11 * g0 - h01 * g1) / det;
        let step1 = (-h01 * g0 + h00 * g1) / det;
        if !step0.is_finite() || !step1.is_finite() {
            break;
        }
        if step0.abs().max(step1.abs()) < 1e-12 {
            break;
        }
        let mut alpha = 1.0;
        let mut accepted = false;
        while alpha >= 1e-6 {
            let na0 = a0 + alpha * step0;
            let na1 = a1 + alpha * step1;
            let nll = loglik(na0, na1);
            if nll.is_finite() && nll >= cur_ll - 1e-12 {
                a0 = na0;
                a1 = na1;
                cur_ll = nll;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }

    b1 = a1;
    b0 = a0 - a1 * mx;
    if b0.is_finite() && b1.is_finite() {
        Some((b0, b1))
    } else {
        None
    }
}

fn compute_pk_measures(pairs: Vec<(f64, f64)>, fit_n: usize, trapezoid: bool) -> Result<PkMeasures, String> {
    if pairs.len() < 2 {
        return Err(rc_err(2000, "insufficient observations (need at least 2)"));
    }
    let (ts, cs) = unique_sorted_time_conc(pairs);
    let k = ts.len();
    if k < 2 {
        return Err(rc_err(2000, "insufficient distinct time values (need at least 2)"));
    }
    let mut cmax = f64::NEG_INFINITY;
    let mut tomc = ts[0];
    for (&t, &c) in ts.iter().zip(cs.iter()) {
        if c > cmax {
            cmax = c;
            tomc = t;
        }
    }
    let tmax = ts[k - 1];
    let clast = cs[k - 1];
    let auc = integrate_auc(&ts, &cs, trapezoid);

    let f = fit_n.clamp(2, k);
    let tf = &ts[k - f..k];
    let cf = &cs[k - f..k];

    // Linear fit of log(concentration) on time for ke, half-life, and log AUC extension.
    let mut pos_t = Vec::with_capacity(f);
    let mut pos_lnc = Vec::with_capacity(f);
    for (&t, &c) in tf.iter().zip(cf.iter()) {
        if c > 0.0 && c.is_finite() {
            pos_t.push(t);
            pos_lnc.push(c.ln());
        }
    }
    let (ke, half, auc_ln) = if let Some((_, slope)) = ols_simple(&pos_t, &pos_lnc) {
        let ke = -slope;
        let half = if ke > 0.0 { std::f64::consts::LN_2 / ke } else { f64::NAN };
        let auc_ln = if ke > 0.0 && clast > 0.0 {
            auc + clast / ke
        } else {
            f64::NAN
        };
        (ke, half, auc_ln)
    } else {
        (f64::NAN, f64::NAN, f64::NAN)
    };

    // Linear regression of concentration on time for linear AUC extension.
    let lin_fit = ols_simple(tf, cf);
    let auc_line = match lin_fit {
        Some((a0, a1)) if a1 < 0.0 && clast > 0.0 => {
            let x_int = -a0 / a1;
            if x_int > tmax {
                auc + 0.5 * clast * (x_int - tmax)
            } else {
                auc
            }
        }
        _ => f64::NAN,
    };

    // Exponential AFT fit for exponential AUC extension.
    let exp_fit = fit_exp_aft(tf, cf);
    let auc_exp = match exp_fit {
        Some((b0, b1)) if b1 < 0.0 => auc + (b0 + b1 * tmax).exp() / (-b1),
        _ => f64::NAN,
    };

    Ok(PkMeasures {
        auc,
        auc_line,
        auc_exp,
        auc_ln,
        half,
        ke,
        cmax,
        tmax,
        tomc,
        lin_fit,
        exp_fit,
    })
}

fn fmt_pk_num(x: f64, decimals: usize) -> String {
    if !x.is_finite() {
        ".".to_string()
    } else {
        format!("{x:.decimals$}")
    }
}

fn fmt_pk_clean(x: f64) -> String {
    if !x.is_finite() {
        return ".".to_string();
    }
    if x == 0.0 {
        return "0".to_string();
    }
    coef_table::fmt_g(x, 9)
}

fn fmt_limit_pct(x: f64) -> String {
    if !x.is_finite() {
        return ".".to_string();
    }
    if (x - x.round()).abs() < 1e-9 {
        format!("{}", x.round() as i64)
    } else {
        format!("{x:.3}")
    }
}

fn central_t_cdf(t: f64, df: f64) -> f64 {
    if !t.is_finite() || !df.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    let p2 = crate::regression::t_two_sided_p(t.abs(), df);
    if t >= 0.0 {
        1.0 - 0.5 * p2
    } else {
        0.5 * p2
    }
}

/// D'Agostino-Pearson skewness/kurtosis normality test with Royston (1991c)
/// adjustment — identical to Stata's `sktest` (used by `pksumm`).
fn sktest_p_value(vals: &[f64]) -> Option<f64> {
    let n = vals.len();
    if n < 8 {
        return None;
    }
    let nf = n as f64;
    let mean = vals.iter().sum::<f64>() / nf;
    let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / nf;
    if !m2.is_finite() || m2 <= 0.0 {
        return None;
    }
    let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / nf;
    let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / nf;
    let g1 = m3 / m2.powf(1.5);
    let b2 = m4 / (m2 * m2);

    // Skewness Z1 (D'Agostino, Belanger & D'Agostino 1990)
    let y = g1 * (((nf + 1.0) * (nf + 3.0)) / (6.0 * (nf - 2.0))).sqrt();
    let beta2_g1 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
        / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
    let w2 = -1.0 + (2.0 * (beta2_g1 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w2.ln()).sqrt();
    let alpha = (2.0 / (w2 - 1.0)).sqrt();
    let ya = y / alpha;
    let z1 = delta * (ya + (ya * ya + 1.0).sqrt()).ln();

    // Kurtosis Z2 (Anscombe & Glynn 1983 / D'Agostino 1990)
    let e_b2 = 3.0 * (nf - 1.0) / (nf + 1.0);
    let var_b2 = (24.0 * nf * (nf - 2.0) * (nf - 3.0))
        / ((nf + 1.0).powi(2) * (nf + 3.0) * (nf + 5.0));
    let x_k = (b2 - e_b2) / var_b2.sqrt();
    let sqrt_beta1 = (6.0 * (nf * nf - 5.0 * nf + 2.0) / ((nf + 7.0) * (nf + 9.0)))
        * ((6.0 * (nf + 3.0) * (nf + 5.0)) / (nf * (nf - 2.0) * (nf - 3.0))).sqrt();
    let a_k = 6.0
        + (8.0 / sqrt_beta1)
            * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
    let inner = (1.0 - 2.0 / a_k) / (1.0 + x_k * (2.0 / (a_k - 4.0)).sqrt());
    let cbrt_inner = inner.signum() * inner.abs().powf(1.0 / 3.0);
    let z2 = ((1.0 - 2.0 / (9.0 * a_k)) - cbrt_inner) / (2.0 / (9.0 * a_k)).sqrt();

    let k2_raw = z1 * z1 + z2 * z2;
    let p_raw = (-0.5 * k2_raw).exp().clamp(1e-300, 1.0 - 1e-16);
    let zc = -normal_inv_cdf(p_raw);
    let lnn = nf.ln();
    let zt = 0.55 * nf.powf(0.2) - 0.21;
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
    let p_adj = (1.0 - normal_cdf(z_adj)).clamp(1e-300, 1.0);
    if p_adj.is_finite() {
        Some(p_adj)
    } else {
        None
    }
}

fn is_pk_stat_name(s: &str) -> bool {
    PK_ALL_STATS.contains(&s)
}

fn cell_sort_key(cell: &Cell) -> String {
    cell_group_key(cell)
}

fn format_cell_label(ds: &Dataset, col: usize, cell: &Cell) -> String {
    match cell {
        Cell::String(s) => s.clone(),
        Cell::Number(v) => {
            let code_str = if (v - v.round()).abs() < 1e-9 {
                format!("{}", v.round() as i64)
            } else {
                coef_table::fmt_g(*v, 10)
            };
            coef_table::lookup_value_label(Some(ds), &ds.variables[col].name, &code_str)
                .unwrap_or(code_str)
        }
        Cell::Missing => ".".to_string(),
        Cell::ExtendedMissing(m) => m.to_string(),
    }
}

fn make_empty_dataset(release: Release, byte_order: ByteOrder) -> Dataset {
    Dataset {
        release,
        byte_order,
        dataset_label: String::new(),
        timestamp: None,
        variables: Vec::new(),
        rows: Vec::new(),
        value_labels: Vec::new(),
        characteristics: Vec::new(),
        sort_order: Vec::new(),
        sort_preserve_tags: Vec::new(),
    }
}

/// Group rows matching `mask` by `id_col`, returning groups sorted by `id_col` value.
fn group_rows_by_id(ds: &Dataset, id_col: usize, mask: &[bool]) -> Vec<(Cell, Vec<usize>)> {
    let mut groups: Vec<(Cell, Vec<usize>)> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cell = &ds.rows[r][id_col];
        if cell.is_missing() {
            continue;
        }
        let key = cell_sort_key(cell);
        if let Some(&gi) = index.get(&key) {
            groups[gi].1.push(r);
        } else {
            let gi = groups.len();
            index.insert(key, gi);
            groups.push((cell.clone(), vec![r]));
        }
    }
    groups.sort_by(|a, b| compare_cells(&a.0, &b.0));
    groups
}

/// Build an ANOVA design matrix for `terms` (with left-to-right collinearity
/// elimination matching Stata's `anova` / `pkcross`), returning:
/// - `total_ss`, `total_df`
/// - `rss`, `df_r`
/// - per-term `(name, partial_ss, partial_df, seq_ss, seq_df)`
struct AnovaTermResult {
    name: String,
    partial_ss: f64,
    partial_df: usize,
    seq_ss: f64,
    seq_df: usize,
}

struct AnovaFit {
    n_obs: usize,
    total_ss: f64,
    total_df: usize,
    model_ss: f64,
    model_df: usize,
    rss: f64,
    df_r: usize,
    terms: Vec<AnovaTermResult>,
}

/// Encode a single term (bare var, `a#b` interaction, or `a|b` nested) as
/// indicator columns (omitting the first level of each bare factor, or the
/// first level within each nest group for `a|b`).
fn encode_anova_term_cols(
    term: &str,
    n: usize,
    factor_levels: &HashMap<String, Vec<String>>,
    row_codes: &HashMap<String, Vec<usize>>,
) -> Result<Vec<Vec<f64>>, String> {
    let t = term.trim();
    if let Some((child, parent)) = t.split_once('|') {
        let child_k = child.trim().to_ascii_lowercase();
        let parent_k = parent.trim().to_ascii_lowercase();
        let c_codes = row_codes
            .get(&child_k)
            .ok_or_else(|| rc_err(111, format!("variable {child} not found")))?;
        let p_codes = row_codes
            .get(&parent_k)
            .ok_or_else(|| rc_err(111, format!("variable {parent} not found")))?;
        let mut by_parent: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
        for r in 0..n {
            by_parent.entry(p_codes[r]).or_default().insert(c_codes[r]);
        }
        let mut cols = Vec::new();
        for (pv, cset) in by_parent {
            let mut clist: Vec<usize> = cset.into_iter().collect();
            if clist.len() <= 1 {
                continue;
            }
            // Drop first child level within each parent level (Stata base coding).
            for cv in clist.drain(1..) {
                let mut col = vec![0.0; n];
                for r in 0..n {
                    if p_codes[r] == pv && c_codes[r] == cv {
                        col[r] = 1.0;
                    }
                }
                cols.push(col);
            }
        }
        return Ok(cols);
    }

    if t.contains('#') {
        let parts: Vec<String> = t
            .split('#')
            .map(|p| p.trim().to_ascii_lowercase())
            .collect();
        let mut per_part_cols: Vec<Vec<Vec<f64>>> = Vec::with_capacity(parts.len());
        for pk in &parts {
            let levels = factor_levels
                .get(pk)
                .ok_or_else(|| rc_err(111, format!("variable {pk} not found")))?;
            let codes = row_codes
                .get(pk)
                .ok_or_else(|| rc_err(111, format!("variable {pk} not found")))?;
            let mut pcols = Vec::new();
            for lv in 1..levels.len() {
                let mut col = vec![0.0; n];
                for r in 0..n {
                    if codes[r] == lv {
                        col[r] = 1.0;
                    }
                }
                pcols.push(col);
            }
            per_part_cols.push(pcols);
        }
        let mut acc: Vec<Vec<f64>> = vec![vec![1.0; n]];
        for pcols in per_part_cols {
            let mut next = Vec::new();
            for a in &acc {
                for b in &pcols {
                    let prod: Vec<f64> = a.iter().zip(b.iter()).map(|(&u, &v)| u * v).collect();
                    next.push(prod);
                }
            }
            acc = next;
        }
        return Ok(acc);
    }

    let pk = t.to_ascii_lowercase();
    let levels = factor_levels
        .get(&pk)
        .ok_or_else(|| rc_err(111, format!("variable {t} not found")))?;
    let codes = row_codes
        .get(&pk)
        .ok_or_else(|| rc_err(111, format!("variable {t} not found")))?;
    let mut cols = Vec::with_capacity(levels.len().saturating_sub(1));
    for lv in 1..levels.len() {
        let mut col = vec![0.0; n];
        for r in 0..n {
            if codes[r] == lv {
                col[r] = 1.0;
            }
        }
        cols.push(col);
    }
    Ok(cols)
}

/// Orthogonalize candidate columns against an orthonormal basis `q`,
/// returning the kept column indices and their residual sum of squares for `y`.
fn select_independent_cols(
    all_cols: &[Vec<f64>],
    n: usize,
) -> (Vec<usize>, Vec<Vec<f64>>) {
    let mut kept = Vec::new();
    let mut q_basis: Vec<Vec<f64>> = Vec::new();
    for (idx, col) in all_cols.iter().enumerate() {
        let norm0: f64 = col.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm0 < 1e-12 {
            continue;
        }
        let mut v = col.clone();
        // Two passes of Modified Gram-Schmidt for numerical stability.
        for _ in 0..2 {
            for q in &q_basis {
                let dot: f64 = v.iter().zip(q.iter()).map(|(&a, &b)| a * b).sum();
                for r in 0..n {
                    v[r] -= dot * q[r];
                }
            }
        }
        let norm_r: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm_r > 1e-9 * norm0 {
            let inv = 1.0 / norm_r;
            for x in &mut v {
                *x *= inv;
            }
            q_basis.push(v);
            kept.push(idx);
        }
    }
    (kept, q_basis)
}

fn rss_from_basis(q_basis: &[Vec<f64>], y: &[f64]) -> f64 {
    let mut r = y.to_vec();
    for q in q_basis {
        let dot: f64 = r.iter().zip(q.iter()).map(|(&a, &b)| a * b).sum();
        for (ri, &qi) in r.iter_mut().zip(q.iter()) {
            *ri -= dot * qi;
        }
    }
    r.iter().map(|v| v * v).sum()
}

fn fit_anova_model(
    y: &[f64],
    term_names: &[String],
    term_cols: &[Vec<Vec<f64>>],
) -> Result<AnovaFit, String> {
    let n = y.len();
    if n < 2 {
        return Err(rc_err(2000, "insufficient observations"));
    }
    let ymean = y.iter().sum::<f64>() / (n as f64);
    let total_ss: f64 = y.iter().map(|&v| (v - ymean).powi(2)).sum();
    let total_df = n - 1;

    // Build [intercept, term_0_cols..., term_1_cols..., ...].
    let mut all_cols: Vec<Vec<f64>> = vec![vec![1.0; n]];
    let mut col_term: Vec<Option<usize>> = vec![None];
    for (ti, cols) in term_cols.iter().enumerate() {
        for c in cols {
            all_cols.push(c.clone());
            col_term.push(Some(ti));
        }
    }

    // Sequential SS (Type I): add one term block at a time.
    let mut seq_ss = vec![0.0; term_names.len()];
    let mut seq_df = vec![0usize; term_names.len()];
    let mut running_cols: Vec<Vec<f64>> = vec![vec![1.0; n]];
    let (_, prev_q) = select_independent_cols(&running_cols, n);
    let mut prev_rss = rss_from_basis(&prev_q, y);
    let mut prev_rank = prev_q.len();
    for (ti, cols) in term_cols.iter().enumerate() {
        running_cols.extend(cols.iter().cloned());
        let (_, cur_q) = select_independent_cols(&running_cols, n);
        let cur_rss = rss_from_basis(&cur_q, y);
        let cur_rank = cur_q.len();
        seq_ss[ti] = (prev_rss - cur_rss).max(0.0);
        seq_df[ti] = cur_rank.saturating_sub(prev_rank);
        prev_rss = cur_rss;
        prev_rank = cur_rank;
    }

    // Full reduced model (left-to-right collinearity elimination).
    let (kept_idx, full_q) = select_independent_cols(&all_cols, n);
    let rss = rss_from_basis(&full_q, y).max(0.0);
    let rank = kept_idx.len();
    let model_df = rank.saturating_sub(1);
    let model_ss = (total_ss - rss).max(0.0);
    let df_r = n.saturating_sub(rank);

    // Partial SS (Type III): for each term, drop that term's kept columns from
    // the full reduced model and take (RSS_reduced - RSS_full).
    let mut partial_ss = vec![0.0; term_names.len()];
    let mut partial_df = vec![0usize; term_names.len()];
    for ti in 0..term_names.len() {
        let reduced_cols: Vec<Vec<f64>> = kept_idx
            .iter()
            .filter(|&&idx| col_term[idx] != Some(ti))
            .map(|&idx| all_cols[idx].clone())
            .collect();
        let (_, red_q) = select_independent_cols(&reduced_cols, n);
        let red_rss = rss_from_basis(&red_q, y);
        partial_df[ti] = rank.saturating_sub(red_q.len());
        partial_ss[ti] = (red_rss - rss).max(0.0);
    }

    let terms = term_names
        .iter()
        .enumerate()
        .map(|(ti, name)| AnovaTermResult {
            name: name.clone(),
            partial_ss: partial_ss[ti],
            partial_df: partial_df[ti],
            seq_ss: seq_ss[ti],
            seq_df: seq_df[ti],
        })
        .collect();

    Ok(AnovaFit {
        n_obs: n,
        total_ss,
        total_df,
        model_ss,
        model_df,
        rss,
        df_r,
        terms,
    })
}

/// Prepare factor levels & integer codes for all referenced variables in `terms`.
fn prepare_factor_codes(
    ds: &Dataset,
    rows: &[usize],
    terms: &[String],
) -> FactorCodeMaps {
    let mut var_names: BTreeSet<String> = BTreeSet::new();
    for term in terms {
        for part in term.split(&['|', '#'][..]) {
            let p = part.trim();
            if !p.is_empty() {
                var_names.insert(p.to_string());
            }
        }
    }
    let mut levels_map: HashMap<String, Vec<String>> = HashMap::new();
    let mut codes_map: HashMap<String, Vec<usize>> = HashMap::new();
    for vname in var_names {
        let col = ds.column_index(&vname)?;
        let key_lc = vname.to_ascii_lowercase();
        let mut uniq: Vec<(Cell, String)> = Vec::new();
        let mut seen: HashMap<String, ()> = HashMap::new();
        for &r in rows {
            let c = &ds.rows[r][col];
            let sk = cell_sort_key(c);
            if !seen.contains_key(&sk) {
                seen.insert(sk.clone(), ());
                uniq.push((c.clone(), sk));
            }
        }
        uniq.sort_by(|a, b| compare_cells(&a.0, &b.0));
        let mut lv_idx: HashMap<String, usize> = HashMap::new();
        let mut lv_names = Vec::with_capacity(uniq.len());
        for (i, (_, sk)) in uniq.into_iter().enumerate() {
            lv_idx.insert(sk.clone(), i);
            lv_names.push(sk);
        }
        let codes: Vec<usize> = rows
            .iter()
            .map(|&r| lv_idx[&cell_sort_key(&ds.rows[r][col])])
            .collect();
        levels_map.insert(key_lc.clone(), lv_names);
        codes_map.insert(key_lc, codes);
    }
    Ok((levels_map, codes_map))
}

/// Omnibus measure of separability of treatment and carryover: `100 * (1 - V)`
/// where `V` is Cramér's V on the design `(carry, treat)` contingency table
/// (one entry per unique `(sequence, period)` pair when `seq_col` and `per_col`
/// are supplied, so the measure reflects the study design rather than unequal
/// subject counts per sequence).
fn compute_separability(
    ds: &Dataset,
    rows: &[usize],
    treat_col: usize,
    carry_col: usize,
    seq_col: Option<usize>,
    per_col: Option<usize>,
) -> Option<f64> {
    let mut row_keys: BTreeSet<String> = BTreeSet::new();
    let mut col_keys: BTreeSet<String> = BTreeSet::new();
    let mut counts: HashMap<(String, String), usize> = HashMap::new();
    let mut seen_design: std::collections::HashSet<(String, String)> =
        std::collections::HashSet::new();
    let mut n = 0usize;
    for &r in rows {
        let tc = &ds.rows[r][treat_col];
        let cc = &ds.rows[r][carry_col];
        if tc.is_missing() || cc.is_missing() {
            continue;
        }
        if let (Some(sc), Some(pc)) = (seq_col, per_col) {
            let s_cell = &ds.rows[r][sc];
            let p_cell = &ds.rows[r][pc];
            if s_cell.is_missing() || p_cell.is_missing() {
                continue;
            }
            if !seen_design.insert((cell_sort_key(s_cell), cell_sort_key(p_cell))) {
                continue;
            }
        }
        let rk = cell_sort_key(cc);
        let ck = cell_sort_key(tc);
        row_keys.insert(rk.clone());
        col_keys.insert(ck.clone());
        *counts.entry((rk, ck)).or_insert(0) += 1;
        n += 1;
    }
    let nr = row_keys.len();
    let nc = col_keys.len();
    if n == 0 || nr < 2 || nc < 2 {
        return None;
    }
    let mut r_tot: HashMap<&String, usize> = HashMap::new();
    let mut c_tot: HashMap<&String, usize> = HashMap::new();
    for rk in &row_keys {
        let s: usize = col_keys
            .iter()
            .map(|ck| *counts.get(&(rk.clone(), ck.clone())).unwrap_or(&0))
            .sum();
        r_tot.insert(rk, s);
    }
    for ck in &col_keys {
        let s: usize = row_keys
            .iter()
            .map(|rk| *counts.get(&(rk.clone(), ck.clone())).unwrap_or(&0))
            .sum();
        c_tot.insert(ck, s);
    }
    let nf = n as f64;
    let mut chi2 = 0.0;
    for rk in &row_keys {
        for ck in &col_keys {
            let obs = *counts.get(&(rk.clone(), ck.clone())).unwrap_or(&0) as f64;
            let exp = (r_tot[rk] as f64) * (c_tot[ck] as f64) / nf;
            if exp > 0.0 {
                chi2 += (obs - exp).powi(2) / exp;
            }
        }
    }
    let df_min = (nr - 1).min(nc - 1) as f64;
    let v = (chi2 / (nf * df_min)).sqrt();
    Some(100.0 * (1.0 - v))
}

fn format_anova_row(label: &str, ss: f64, df: usize, ms_res: Option<f64>, df_res: Option<usize>) {
    let ms = if df > 0 { ss / (df as f64) } else { f64::NAN };
    match (ms_res, df_res) {
        (Some(mr), Some(dr)) if df > 0 && dr > 0 && mr > 0.0 && ms.is_finite() => {
            let f_val = ms / mr;
            let p_val = f_sf(f_val, df as f64, dr as f64);
            println!(
                "{label:>25}  {ss:>12.2} {df:>6} {ms:>12.2} {f_val:>9.2} {p_val:>10.4}"
            );
        }
        _ => {
            println!("{label:>25}  {ss:>12.2} {df:>6} {ms:>12.2}");
        }
    }
}

fn parse_stat_list(raw: &str) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in raw.split_whitespace() {
        let low = tok.to_ascii_lowercase();
        if !is_pk_stat_name(&low) {
            return Err(rc_err(198, format!("invalid statistic '{tok}' in stat()")));
        }
        if !out.contains(&low) {
            out.push(low);
        }
    }
    if out.is_empty() {
        return Err(rc_err(198, "stat() requires at least one measure"));
    }
    Ok(out)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PkEquivMode {
    Log,
    Classic,
    Fieller,
    Symmetric,
}

#[derive(Debug, Clone)]
struct BePair {
    y1: f64,
    y2: f64,
    /// `true` if sequence is RT (ref in period 1, test in period 2); `false` if TR.
    is_rt: bool,
}

struct BeStats {
    n1: usize,
    n2: usize,
    df: f64,
    sd_d: f64,
    se: f64,
    mu_r: f64,
    #[allow(dead_code)]
    mu_t: f64,
    diff: f64,
}

fn compute_be_stats(pairs: &[BePair], use_log: bool) -> Result<BeStats, String> {
    let mut rt_y1 = Vec::new();
    let mut rt_y2 = Vec::new();
    let mut rt_d = Vec::new();
    let mut tr_y1 = Vec::new();
    let mut tr_y2 = Vec::new();
    let mut tr_d = Vec::new();
    for p in pairs {
        let (a, b) = if use_log {
            if p.y1 <= 0.0 || p.y2 <= 0.0 {
                return Err(rc_err(
                    411,
                    "nonpositive values encountered; cannot take natural log",
                ));
            }
            (p.y1.ln(), p.y2.ln())
        } else {
            (p.y1, p.y2)
        };
        let d = 0.5 * (b - a);
        if p.is_rt {
            rt_y1.push(a);
            rt_y2.push(b);
            rt_d.push(d);
        } else {
            tr_y1.push(a);
            tr_y2.push(b);
            tr_d.push(d);
        }
    }
    let n1 = rt_d.len();
    let n2 = tr_d.len();
    if n1 == 0 || n2 == 0 || n1 + n2 < 3 {
        return Err(rc_err(2000, "insufficient observations in each sequence"));
    }
    let df = (n1 + n2 - 2) as f64;
    let m_rt1 = rt_y1.iter().sum::<f64>() / (n1 as f64);
    let m_rt2 = rt_y2.iter().sum::<f64>() / (n1 as f64);
    let m_tr1 = tr_y1.iter().sum::<f64>() / (n2 as f64);
    let m_tr2 = tr_y2.iter().sum::<f64>() / (n2 as f64);
    let md_rt = rt_d.iter().sum::<f64>() / (n1 as f64);
    let md_tr = tr_d.iter().sum::<f64>() / (n2 as f64);
    let ss_rt: f64 = rt_d.iter().map(|&v| (v - md_rt).powi(2)).sum();
    let ss_tr: f64 = tr_d.iter().map(|&v| (v - md_tr).powi(2)).sum();
    let sd_d = ((ss_rt + ss_tr) / df).sqrt();
    let se = sd_d * (1.0 / (n1 as f64) + 1.0 / (n2 as f64)).sqrt();
    let mu_r = 0.5 * (m_rt1 + m_tr2);
    let mu_t = 0.5 * (m_rt2 + m_tr1);
    let diff = mu_t - mu_r;
    Ok(BeStats {
        n1,
        n2,
        df,
        sd_d,
        se,
        mu_r,
        mu_t,
        diff,
    })
}

/// Solve symmetric (Westlake) CI half-width `delta` such that
/// `L_D = -delta`, `U_D = delta`, and `P(L_D <= diff_hat <= U_D) = level/100`.
fn solve_symmetric_delta(diff: f64, se: f64, df: f64, alpha: f64) -> f64 {
    let target = 1.0 - 2.0 * alpha;
    if se <= 0.0 || !se.is_finite() {
        return diff.abs();
    }
    let shift = 2.0 * diff / se;
    let g = |k1: f64| -> f64 {
        let k2 = k1 + shift;
        central_t_cdf(k1, df) - central_t_cdf(-k2, df)
    };
    let mut lo = (-shift * 0.5) - 1.0;
    let mut hi = (-shift * 0.5).abs() + 4.0;
    while g(lo) > target && lo > -1e6 {
        lo -= (hi - lo).max(1.0);
    }
    while g(hi) < target && hi < 1e6 {
        hi += (hi - lo).max(1.0);
    }
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if g(mid) < target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let k1 = 0.5 * (lo + hi);
    (k1 * se + diff).abs()
}

/// Exact Fieller (Locke 1984) confidence interval for ratio of arithmetic means.
fn compute_fieller_ci(pairs: &[BePair], tcrit: f64) -> Result<(f64, f64, f64), String> {
    let mut rt_r = Vec::new();
    let mut rt_t = Vec::new();
    let mut tr_r = Vec::new();
    let mut tr_t = Vec::new();
    for p in pairs {
        if p.is_rt {
            rt_r.push(p.y1);
            rt_t.push(p.y2);
        } else {
            tr_t.push(p.y1);
            tr_r.push(p.y2);
        }
    }
    let n1 = rt_r.len();
    let n2 = tr_r.len();
    if n1 == 0 || n2 == 0 || n1 + n2 < 3 {
        return Err(rc_err(2000, "insufficient observations in each sequence"));
    }
    let df = (n1 + n2 - 2) as f64;
    let mr1 = rt_r.iter().sum::<f64>() / (n1 as f64);
    let mt1 = rt_t.iter().sum::<f64>() / (n1 as f64);
    let mr2 = tr_r.iter().sum::<f64>() / (n2 as f64);
    let mt2 = tr_t.iter().sum::<f64>() / (n2 as f64);
    let mu_r = 0.5 * (mr1 + mr2);
    let mu_t = 0.5 * (mt1 + mt2);
    let mut s_rr = 0.0;
    let mut s_tt = 0.0;
    let mut s_rt = 0.0;
    for (&r, &t) in rt_r.iter().zip(rt_t.iter()) {
        s_rr += (r - mr1).powi(2);
        s_tt += (t - mt1).powi(2);
        s_rt += (r - mr1) * (t - mt1);
    }
    for (&r, &t) in tr_r.iter().zip(tr_t.iter()) {
        s_rr += (r - mr2).powi(2);
        s_tt += (t - mt2).powi(2);
        s_rt += (r - mr2) * (t - mt2);
    }
    let k = 0.25 * (1.0 / (n1 as f64) + 1.0 / (n2 as f64)) / df;
    let v_rr = k * s_rr;
    let v_tt = k * s_tt;
    let v_rt = k * s_rt;
    let t2 = tcrit * tcrit;
    let a = mu_r * mu_r - t2 * v_rr;
    let b = 2.0 * (t2 * v_rt - mu_r * mu_t);
    let c = mu_t * mu_t - t2 * v_tt;
    let disc = b * b - 4.0 * a * c;
    let est = (mu_t / mu_r) * 100.0;
    if a > 0.0 && disc >= 0.0 {
        let sqrt_d = disc.sqrt();
        let lo = ((-b - sqrt_d) / (2.0 * a)) * 100.0;
        let hi = ((-b + sqrt_d) / (2.0 * a)) * 100.0;
        Ok((lo, hi, est))
    } else {
        Ok((f64::NAN, f64::NAN, est))
    }
}

impl Interpreter {
    /// `[R] pkexamine`: calculate pharmacokinetic measures for concentration-time data.
    pub(super) fn exec_pkexamine(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&var_str);
        if tokens.len() != 2 {
            return Err(rc_err(
                198,
                "pkexamine syntax: pkexamine time concentration [if] [in] [, options]",
            ));
        }
        let time_var = tokens[0].clone();
        let conc_var = tokens[1].clone();

        let mut fit_n: usize = 3;
        let mut trapezoid = false;
        let mut want_graph = false;
        let mut want_line = false;
        let mut want_log = false;
        let mut exp_max: Option<f64> = None;

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["fit"]) {
                let f = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid fit({inner})")))?;
                if f < 2 {
                    return Err(rc_err(198, "fit() must be at least 2"));
                }
                fit_n = f;
            } else if matches!(
                low.as_str(),
                "trapezoid" | "trapezoi" | "trapezo" | "trapez" | "trape" | "trap"
            ) {
                trapezoid = true;
            } else if matches!(low.as_str(), "graph" | "grap" | "gra" | "gr") {
                want_graph = true;
            } else if low == "line" {
                want_line = true;
            } else if low == "log" {
                want_log = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["exp"]) {
                let v = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid exp({inner})")))?;
                if !v.is_finite() || v < 0.0 {
                    return Err(rc_err(198, "exp() must be nonnegative"));
                }
                exp_max = Some(v);
            }
        }
        if exp_max.is_some() && (want_line || want_log) {
            return Err(rc_err(198, "exp() may not be combined with line or log"));
        }

        let (gopts, saving) = self.parse_graph_options(opts_str);

        let (pairs, time_label, conc_label) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let t_col = ds.column_index(&time_var)?;
            let c_col = ds.column_index(&conc_var)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pairs = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let (Some(t), Some(c)) =
                    (ds.rows[r][t_col].as_number(), ds.rows[r][c_col].as_number())
                {
                    if t.is_finite() && c.is_finite() {
                        pairs.push((t, c));
                    }
                }
            }
            let tl = if ds.variables[t_col].label.is_empty() {
                ds.variables[t_col].name.clone()
            } else {
                ds.variables[t_col].label.clone()
            };
            let cl = if ds.variables[c_col].label.is_empty() {
                ds.variables[c_col].name.clone()
            } else {
                ds.variables[c_col].label.clone()
            };
            (pairs, tl, cl)
        };

        let pk = compute_pk_measures(pairs.clone(), fit_n, trapezoid)?;

        if want_graph {
            let (xs, ys) = unique_sorted_time_conc(pairs);
            let mut series = vec![crate::graphics::Series {
                label: conc_label.clone(),
                kind: crate::graphics::PlotKind::Connected,
                xs: xs.clone(),
                ys: ys.clone(),
            }];
            let last_t = *xs.last().unwrap_or(&0.0);
            let last_c = *ys.last().unwrap_or(&0.0);
            if want_line {
                if let Some((a0, a1)) = pk.lin_fit {
                    if a1 < 0.0 {
                        let x_int = -a0 / a1;
                        if x_int > last_t {
                            series.push(crate::graphics::Series {
                                label: "Linear fit".to_string(),
                                kind: crate::graphics::PlotKind::Line,
                                xs: vec![last_t, x_int],
                                ys: vec![last_c, 0.0],
                            });
                        }
                    }
                }
            }
            if want_log && pk.ke > 0.0 && pk.ke.is_finite() {
                let t_end = last_t + 2.0 * pk.half.max(1.0);
                let steps = 40usize;
                let mut ex = Vec::with_capacity(steps + 1);
                let mut ey = Vec::with_capacity(steps + 1);
                for i in 0..=steps {
                    let t = last_t + (t_end - last_t) * (i as f64) / (steps as f64);
                    ex.push(t);
                    ey.push(last_c * (-pk.ke * (t - last_t)).exp());
                }
                series.push(crate::graphics::Series {
                    label: "Log fit".to_string(),
                    kind: crate::graphics::PlotKind::Line,
                    xs: ex,
                    ys: ey,
                });
            }
            if let Some(em) = exp_max {
                if let Some((b0, b1)) = pk.exp_fit {
                    if b1 < 0.0 {
                        let t_end = if em == 0.0 {
                            pk.lin_fit
                                .filter(|&(_, a1)| a1 < 0.0)
                                .map(|(a0, a1)| -a0 / a1)
                                .unwrap_or(last_t + 2.0 * pk.half.max(1.0))
                        } else {
                            em
                        };
                        if t_end > last_t {
                            let steps = 40usize;
                            let mut ex = Vec::with_capacity(steps + 1);
                            let mut ey = Vec::with_capacity(steps + 1);
                            for i in 0..=steps {
                                let t = last_t + (t_end - last_t) * (i as f64) / (steps as f64);
                                ex.push(t);
                                ey.push((b0 + b1 * t).exp());
                            }
                            series.push(crate::graphics::Series {
                                label: "Exponential fit".to_string(),
                                kind: crate::graphics::PlotKind::Line,
                                xs: ex,
                                ys: ey,
                            });
                        }
                    }
                }
            }
            let mut pk_gopts = gopts;
            if pk_gopts.ytitle.is_none() {
                pk_gopts.ytitle = Some(conc_label);
            }
            let svg = crate::graphics::render_twoway_svg(&series, &time_label, &pk_gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        if !quiet {
            println!(
                "{:>60} = {:>9}",
                "Maximum concentration",
                fmt_pk_clean(pk.cmax)
            );
            println!(
                "{:>60} = {:>9}",
                "Time of maximum concentration",
                fmt_pk_clean(pk.tomc)
            );
            println!(
                "{:>60} = {:>9}",
                "Time of last observation (Tmax)",
                fmt_pk_clean(pk.tmax)
            );
            println!(
                "{:>60} = {:>9}",
                "Elimination rate",
                fmt_pk_num(pk.ke, 4)
            );
            println!(
                "{:>60} = {:>9}",
                "Half life",
                fmt_pk_num(pk.half, 4)
            );
            println!("  Area under the curve");
            println!();
            println!(
                "                                   AUC [0, inf.)       AUC [0, inf.)    AUC [0, inf.)"
            );
            println!(
                "    AUC [0, Tmax]               Linear of log conc.      Linear fit    Exponential fit"
            );
            println!();
            let auc_s = if pk.auc.is_finite() {
                format!("{:.2}", pk.auc)
            } else {
                ".".to_string()
            };
            println!(
                "    {:>10}                     {:>14}   {:>14}   {:>14}",
                auc_s,
                fmt_pk_num(pk.auc_ln, 3),
                fmt_pk_num(pk.auc_line, 3),
                fmt_pk_num(pk.auc_exp, 3)
            );
            println!();
            println!("  Fit based on last {fit_n} points.");
        }

        self.r_results.clear();
        let insert_num = |map: &mut HashMap<String, Cell>, k: &str, v: f64| {
            if v.is_finite() {
                map.insert(k.to_string(), Cell::Number(v));
            } else {
                map.insert(k.to_string(), Cell::Missing);
            }
        };
        insert_num(&mut self.r_results, "auc", pk.auc);
        insert_num(&mut self.r_results, "half", pk.half);
        insert_num(&mut self.r_results, "ke", pk.ke);
        insert_num(&mut self.r_results, "tmax", pk.tmax);
        insert_num(&mut self.r_results, "cmax", pk.cmax);
        insert_num(&mut self.r_results, "tomc", pk.tomc);
        insert_num(&mut self.r_results, "auc_line", pk.auc_line);
        insert_num(&mut self.r_results, "auc_exp", pk.auc_exp);
        insert_num(&mut self.r_results, "auc_ln", pk.auc_ln);
        Ok(())
    }

    /// `[R] pkcollapse`: generate pharmacokinetic measurement dataset by subject ID.
    pub(super) fn exec_pkcollapse(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let mut id_var: Option<String> = None;
        let mut stat_raw: Option<String> = None;
        let mut keep_raw: Option<String> = None;
        let mut trapezoid = false;
        let mut fit_n: usize = 3;
        let mut force = false;
        let mut nodots = false;

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["id"]) {
                id_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["stat", "stats"]) {
                stat_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["keep"]) {
                keep_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["fit"]) {
                let f = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid fit({inner})")))?;
                if f < 2 {
                    return Err(rc_err(198, "fit() must be at least 2"));
                }
                fit_n = f;
            } else if matches!(
                low.as_str(),
                "trapezoid" | "trapezoi" | "trapezo" | "trapez" | "trape" | "trap"
            ) {
                trapezoid = true;
            } else if low == "force" {
                force = true;
            } else if low == "nodots" {
                nodots = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let id_var = id_var.ok_or_else(|| rc_err(198, "option id() required"))?;
        let stats = match stat_raw {
            Some(ref s) => parse_stat_list(s)?,
            None => PK_ALL_STATS.iter().map(|s| (*s).to_string()).collect(),
        };

        let new_ds = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let var_cols = expand_varlist_columns(ds, &var_str)?;
            if var_cols.len() < 2 {
                return Err(rc_err(
                    198,
                    "pkcollapse requires time and at least one concentration variable",
                ));
            }
            let time_col = var_cols[0];
            let conc_cols = &var_cols[1..];
            let id_col = ds.column_index(&id_var)?;
            let keep_cols: Vec<usize> = match keep_raw {
                Some(ref kr) => expand_varlist_columns(ds, kr)?
                    .into_iter()
                    .filter(|&c| c != id_col)
                    .collect(),
                None => Vec::new(),
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let groups = group_rows_by_id(ds, id_col, &mask);
            if groups.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            // Validate keep() variables are constant within each ID unless force is set.
            if !force {
                for &kc in &keep_cols {
                    for (_, rows) in &groups {
                        let first = &ds.rows[rows[0]][kc];
                        for &r in &rows[1..] {
                            if compare_cells(first, &ds.rows[r][kc]) != std::cmp::Ordering::Equal {
                                return Err(rc_err(
                                    459,
                                    format!(
                                        "variable {} is not constant within {}",
                                        ds.variables[kc].name, ds.variables[id_col].name
                                    ),
                                ));
                            }
                        }
                    }
                }
            }

            let mut out = make_empty_dataset(ds.release, ds.byte_order);
            out.value_labels = ds.value_labels.clone();
            out.variables.push(ds.variables[id_col].clone());
            for &kc in &keep_cols {
                out.variables.push(ds.variables[kc].clone());
            }
            for st in &stats {
                for &cc in conc_cols {
                    let cname = &ds.variables[cc].name;
                    let mut vname = format!("{st}_{cname}");
                    if vname.len() > 32 {
                        vname.truncate(32);
                    }
                    out.variables.push(VariableMeta {
                        name: vname,
                        storage_type: VariableType::Double,
                        format: "%9.0g".to_string(),
                        label: format!("{st}({cname})"),
                        value_label: String::new(),
                    });
                }
            }

            let show_dots = !quiet && !nodots;
            for (id_cell, rows) in &groups {
                let mut out_row = Vec::with_capacity(out.variables.len());
                out_row.push(id_cell.clone());
                for &kc in &keep_cols {
                    out_row.push(ds.rows[rows[0]][kc].clone());
                }
                let mut per_conc: Vec<Option<PkMeasures>> = Vec::with_capacity(conc_cols.len());
                for &cc in conc_cols {
                    let mut pairs = Vec::with_capacity(rows.len());
                    for &r in rows {
                        if let (Some(t), Some(c)) =
                            (ds.rows[r][time_col].as_number(), ds.rows[r][cc].as_number())
                        {
                            if t.is_finite() && c.is_finite() {
                                pairs.push((t, c));
                            }
                        }
                    }
                    if show_dots {
                        print!(".");
                    }
                    per_conc.push(compute_pk_measures(pairs, fit_n, trapezoid).ok());
                }
                for st in &stats {
                    for pk_opt in &per_conc {
                        let cell = pk_opt
                            .and_then(|pk| pk.get(st))
                            .filter(|v| v.is_finite())
                            .map(Cell::Number)
                            .unwrap_or(Cell::Missing);
                        out_row.push(cell);
                    }
                }
                out.rows.push(out_row);
            }
            if show_dots {
                println!();
            }
            out
        };

        self.dataset = Some(new_ds);
        self.data_changed = true;
        Ok(())
    }

    /// `[R] pkshape`: reshape wide Latin-square / crossover data to long format.
    pub(super) fn exec_pkshape(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let mut order_raw: Option<String> = None;
        let mut out_outcome = "outcome".to_string();
        let mut out_treat = "treat".to_string();
        let mut out_carry = "carry".to_string();
        let mut out_seq = "sequence".to_string();
        let mut out_period = "period".to_string();

        for opt in split_option_tokens(opts_str) {
            if let Some(inner) = parse_paren_option(&opt, &["order"]) {
                order_raw = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["outcome"]) {
                out_outcome = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["treatment", "treat"]) {
                out_treat = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["carryover", "carry"]) {
                out_carry = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["sequence", "seq"]) {
                out_seq = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["period"]) {
                out_period = inner.trim().to_string();
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let new_ds = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let cols = expand_varlist_columns(ds, main.trim())?;
            if cols.len() < 4 {
                return Err(rc_err(
                    198,
                    "pkshape syntax: pkshape id sequence period1 period2 [periodlist] [, options]",
                ));
            }
            let id_col = cols[0];
            let seq_col = cols[1];
            let period_cols = &cols[2..];
            let n_periods = period_cols.len();

            let seq_is_string = matches!(
                ds.variables[seq_col].storage_type,
                VariableType::FixedString(_) | VariableType::LongString
            );

            // Build sequence string list and row -> 1-based sequence index.
            let mut seq_strings: Vec<String> = Vec::new();
            let mut row_seq_idx: Vec<usize> = Vec::with_capacity(ds.rows.len());

            if seq_is_string {
                if order_raw.is_some() {
                    return Err(rc_err(
                        198,
                        "order() may not be specified with a string sequence variable",
                    ));
                }
                let mut seen: HashMap<String, usize> = HashMap::new();
                for row in &ds.rows {
                    let s = match &row[seq_col] {
                        Cell::String(s) => s.trim().to_string(),
                        _ => {
                            return Err(rc_err(198, "invalid string sequence value"));
                        }
                    };
                    if s.chars().count() != n_periods {
                        return Err(rc_err(
                            198,
                            format!(
                                "sequence '{s}' has length {} but {n_periods} period variables were specified",
                                s.chars().count()
                            ),
                        ));
                    }
                    let idx = if let Some(&existing) = seen.get(&s) {
                        existing
                    } else {
                        seq_strings.push(s.clone());
                        let ni = seq_strings.len();
                        seen.insert(s, ni);
                        ni
                    };
                    row_seq_idx.push(idx);
                }
            } else {
                let order_str = order_raw.ok_or_else(|| {
                    rc_err(
                        198,
                        "order() is required when sequence variable is numeric",
                    )
                })?;
                let tokens: Vec<String> = order_str
                    .split_whitespace()
                    .map(|s| s.to_string())
                    .collect();
                if tokens.is_empty() {
                    return Err(rc_err(198, "order() cannot be empty"));
                }
                for tok in &tokens {
                    if tok.chars().count() != n_periods {
                        return Err(rc_err(
                            198,
                            format!(
                                "order entry '{tok}' has length {} but {n_periods} period variables were specified",
                                tok.chars().count()
                            ),
                        ));
                    }
                }
                seq_strings = tokens;
                for row in &ds.rows {
                    let code = row[seq_col]
                        .as_number()
                        .ok_or_else(|| rc_err(198, "missing sequence value"))?;
                    let idx = code.round() as i64;
                    if idx < 1 || (idx as usize) > seq_strings.len() {
                        return Err(rc_err(
                            198,
                            format!(
                                "sequence value {idx} out of range for order() of length {}",
                                seq_strings.len()
                            ),
                        ));
                    }
                    row_seq_idx.push(idx as usize);
                }
            }

            // Build treatlbl: 0 -> "0", then sorted unique non-'0' chars -> 1, 2, ...
            let mut treat_chars: BTreeSet<char> = BTreeSet::new();
            for s in &seq_strings {
                for ch in s.chars() {
                    if ch != '0' {
                        treat_chars.insert(ch);
                    }
                }
            }
            let mut treat_code: HashMap<char, i32> = HashMap::new();
            treat_code.insert('0', 0);
            let mut treat_label_entries: Vec<(i32, String)> = vec![(0, "0".to_string())];
            for (i, ch) in treat_chars.into_iter().enumerate() {
                let code = (i + 1) as i32;
                treat_code.insert(ch, code);
                treat_label_entries.push((code, ch.to_string()));
            }
            let seq_label_entries: Vec<(i32, String)> = seq_strings
                .iter()
                .enumerate()
                .map(|(i, s)| ((i + 1) as i32, s.clone()))
                .collect();

            let extra_cols: Vec<usize> = (0..ds.variables.len())
                .filter(|c| !cols.contains(c))
                .collect();

            let mut out = make_empty_dataset(ds.release, ds.byte_order);
            out.value_labels = ds.value_labels.clone();
            out.variables.push(ds.variables[id_col].clone());
            out.variables.push(VariableMeta {
                name: out_seq.clone(),
                storage_type: VariableType::Long,
                format: "%9.0g".to_string(),
                label: "Sequence".to_string(),
                value_label: "seqlbl".to_string(),
            });
            out.variables.push(VariableMeta {
                name: out_outcome,
                storage_type: VariableType::Double,
                format: "%9.0g".to_string(),
                label: "Outcome".to_string(),
                value_label: String::new(),
            });
            out.variables.push(VariableMeta {
                name: out_treat.clone(),
                storage_type: VariableType::Long,
                format: "%9.0g".to_string(),
                label: "Treatment".to_string(),
                value_label: "treatlbl".to_string(),
            });
            out.variables.push(VariableMeta {
                name: out_carry.clone(),
                storage_type: VariableType::Long,
                format: "%9.0g".to_string(),
                label: "Carryover".to_string(),
                value_label: "treatlbl".to_string(),
            });
            out.variables.push(VariableMeta {
                name: out_period,
                storage_type: VariableType::Long,
                format: "%9.0g".to_string(),
                label: "Period".to_string(),
                value_label: String::new(),
            });
            for &ec in &extra_cols {
                out.variables.push(ds.variables[ec].clone());
            }

            out.define_value_label("seqlbl", &seq_label_entries, false);
            out.define_value_label("treatlbl", &treat_label_entries, false);

            for (p_idx, &p_col) in period_cols.iter().enumerate() {
                let period_num = (p_idx + 1) as f64;
                for (r, row) in ds.rows.iter().enumerate() {
                    let s_idx = row_seq_idx[r];
                    let seq_chars: Vec<char> = seq_strings[s_idx - 1].chars().collect();
                    let t_ch = seq_chars[p_idx];
                    let c_ch = if p_idx == 0 { '0' } else { seq_chars[p_idx - 1] };
                    let t_num = treat_code[&t_ch] as f64;
                    let c_num = treat_code[&c_ch] as f64;
                    let mut out_row = Vec::with_capacity(6 + extra_cols.len());
                    out_row.push(row[id_col].clone());
                    out_row.push(Cell::Number(s_idx as f64));
                    out_row.push(row[p_col].clone());
                    out_row.push(Cell::Number(t_num));
                    out_row.push(Cell::Number(c_num));
                    out_row.push(Cell::Number(period_num));
                    for &ec in &extra_cols {
                        out_row.push(row[ec].clone());
                    }
                    out.rows.push(out_row);
                }
            }
            out
        };

        self.dataset = Some(new_ds);
        self.data_changed = true;
        Ok(())
    }

    /// `[R] pkcross`: analyze crossover experiments.
    pub(super) fn exec_pkcross(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&var_str);
        if tokens.len() != 1 {
            return Err(rc_err(
                198,
                "pkcross syntax: pkcross outcome [if] [in] [, options]",
            ));
        }
        let outcome_var = tokens[0].clone();

        let mut seq_var = "sequence".to_string();
        let mut treat_var = "treat".to_string();
        let mut period_var = "period".to_string();
        let mut id_var = "id".to_string();
        let mut carry_var: Option<String> = Some("carry".to_string());
        let mut model_str: Option<String> = None;
        let mut sequential = false;
        let mut param: usize = 3;

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["sequence", "seq"]) {
                seq_var = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["treatment", "treat"]) {
                treat_var = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["period"]) {
                period_var = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["id"]) {
                id_var = inner.trim().to_string();
            } else if let Some(inner) = parse_paren_option(&opt, &["carryover", "carry"]) {
                let c = inner.trim();
                if c.eq_ignore_ascii_case("none") {
                    carry_var = None;
                } else {
                    carry_var = Some(c.to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["model"]) {
                model_str = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["param"]) {
                let p = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid param({inner})")))?;
                if !(1..=4).contains(&p) {
                    return Err(rc_err(198, "param() must be 1, 2, 3, or 4"));
                }
                param = p;
            } else if low == "sequential" || low == "seq" {
                sequential = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let y_col = ds.column_index(&outcome_var)?;
        let mask = self.selected_mask(ds, &qualifiers)?;

        // Custom model() path.
        if let Some(mstr) = model_str {
            let terms: Vec<String> = mstr
                .split_whitespace()
                .filter(|t| *t != "/")
                .map(|t| t.to_string())
                .collect();
            if terms.is_empty() {
                return Err(rc_err(198, "model() cannot be empty"));
            }
            let mut dep_cols = vec![y_col];
            for term in &terms {
                for part in term.split(&['|', '#'][..]) {
                    if !part.trim().is_empty() {
                        dep_cols.push(ds.column_index(part.trim())?);
                    }
                }
            }
            let rows: Vec<usize> = (0..ds.row_count())
                .filter(|&r| mask[r] && dep_cols.iter().all(|&c| !ds.rows[r][c].is_missing()))
                .collect();
            let y: Vec<f64> = rows
                .iter()
                .filter_map(|&r| ds.rows[r][y_col].as_number())
                .collect();
            let (levels, codes) = prepare_factor_codes(ds, &rows, &terms)?;
            let mut term_cols = Vec::with_capacity(terms.len());
            for term in &terms {
                term_cols.push(encode_anova_term_cols(term, rows.len(), &levels, &codes)?);
            }
            let fit = fit_anova_model(&y, &terms, &term_cols)?;
            if !quiet {
                let r2 = if fit.total_ss > 0.0 {
                    fit.model_ss / fit.total_ss
                } else {
                    0.0
                };
                let ms_r = if fit.df_r > 0 {
                    fit.rss / (fit.df_r as f64)
                } else {
                    f64::NAN
                };
                let ms_t = if fit.total_df > 0 {
                    fit.total_ss / (fit.total_df as f64)
                } else {
                    f64::NAN
                };
                let r2_a = if ms_t > 0.0 && ms_r.is_finite() {
                    1.0 - ms_r / ms_t
                } else {
                    0.0
                };
                let rmse = if ms_r.is_finite() { ms_r.sqrt() } else { f64::NAN };
                println!(
                    "                         Number of obs = {:>10}     R-squared     = {:>9.4}",
                    fit.n_obs, r2
                );
                println!(
                    "                         Root MSE      = {:>10}     Adj R-squared = {:>9.4}",
                    coef_table::fmt_g(rmse, 8),
                    r2_a
                );
                let ss_hdr = if sequential { "Seq. SS" } else { "Partial SS" };
                println!(
                    "                   Source  {:>12} {:>6} {:>12} {:>9} {:>10}",
                    ss_hdr, "df", "MS", "F", "Prob > F"
                );
                println!();
                let print_model_row =
                    |lbl: &str, ss: f64, df: usize, mr: Option<f64>, dr: Option<usize>| {
                        let ms = if df > 0 { ss / (df as f64) } else { f64::NAN };
                        let ss_s = coef_table::fmt_g(ss, 11);
                        let ms_s = coef_table::fmt_g(ms, 11);
                        match (mr, dr) {
                            (Some(mrv), Some(drv)) if df > 0 && drv > 0 && mrv > 0.0 && ms.is_finite() => {
                                let fv = ms / mrv;
                                let pv = f_sf(fv, df as f64, drv as f64);
                                println!(
                                    "{lbl:>25}  {ss_s:>12} {df:>6} {ms_s:>12} {fv:>9.2} {pv:>10.4}"
                                );
                            }
                            _ => {
                                println!("{lbl:>25}  {ss_s:>12} {df:>6} {ms_s:>12}");
                            }
                        }
                    };
                print_model_row("Model", fit.model_ss, fit.model_df, Some(ms_r), Some(fit.df_r));
                println!();
                for tr in &fit.terms {
                    let (ss, df) = if sequential {
                        (tr.seq_ss, tr.seq_df)
                    } else {
                        (tr.partial_ss, tr.partial_df)
                    };
                    print_model_row(&tr.name, ss, df, Some(ms_r), Some(fit.df_r));
                }
                println!();
                print_model_row("Residual", fit.rss, fit.df_r, None, None);
                println!();
                print_model_row("Total", fit.total_ss, fit.total_df, None, None);
                if let (Ok(tc), Some(cv)) = (ds.column_index(&treat_var), carry_var.as_ref()) {
                    if let Ok(cc) = ds.column_index(cv) {
                        let sc = ds.column_index(&seq_var).ok();
                        let pc = ds.column_index(&period_var).ok();
                        if let Some(sep) = compute_separability(ds, &rows, tc, cc, sc, pc) {
                            println!(
                                "      Omnibus measure of separability of treatment and carryover = {sep:.4}%"
                            );
                        }
                    }
                }
            }
            return Ok(());
        }

        // Standard crossover ANOVA.
        let seq_col = ds.column_index(&seq_var)?;
        let per_col = ds.column_index(&period_var)?;
        let trt_col = ds.column_index(&treat_var)?;
        let id_col = ds.column_index(&id_var)?;
        let car_col = match carry_var.as_deref() {
            Some(cv) => Some(ds.column_index(cv)?),
            None => None,
        };

        let mut req_cols = vec![y_col, seq_col, per_col, trt_col, id_col];
        if let Some(cc) = car_col {
            req_cols.push(cc);
        }
        let rows: Vec<usize> = (0..ds.row_count())
            .filter(|&r| mask[r] && req_cols.iter().all(|&c| !ds.rows[r][c].is_missing()))
            .collect();
        if rows.len() < 3 {
            return Err(rc_err(2000, "insufficient observations"));
        }
        let y: Vec<f64> = rows
            .iter()
            .filter_map(|&r| ds.rows[r][y_col].as_number())
            .collect();

        let count_levels = |col: usize| -> usize {
            let mut s: BTreeSet<String> = BTreeSet::new();
            for &r in &rows {
                s.insert(cell_sort_key(&ds.rows[r][col]));
            }
            s.len()
        };
        let n_seq = count_levels(seq_col);
        let n_per = count_levels(per_col);
        let n_trt = count_levels(trt_col);
        let is_2x2 = n_seq == 2 && n_per == 2 && n_trt == 2;

        let ss_hdr = if sequential { "SS" } else { "Partial SS" };
        let print_header = || {
            println!("{:>58} = {seq_var}", "Sequence variable");
            println!("{:>58} = {period_var}", "Period variable");
            println!("{:>58} = {treat_var}", "Treatment variable");
            if let Some(ref cv) = carry_var {
                println!("{:>58} = {cv}", "Carryover variable");
            }
            println!("{:>58} = {id_var}", "ID variable");
            if is_2x2 {
                println!("Analysis of variance (ANOVA) for a 2x2 crossover study");
            } else {
                println!("Analysis of variance (ANOVA) for a crossover study");
            }
            println!(
                "      Source of variation  {:>12} {:>6} {:>12} {:>9} {:>10}",
                ss_hdr, "df", "MS", "F", "Prob > F"
            );
            println!();
        };

        let print_sep = || {
            if let Some(cc) = car_col {
                if let Some(sep) =
                    compute_separability(ds, &rows, trt_col, cc, Some(seq_col), Some(per_col))
                {
                    println!(
                        "      Omnibus measure of separability of treatment and carryover = {sep:.4}%"
                    );
                }
            }
        };

        if is_2x2 && param != 3 {
            let terms: Vec<String> = match param {
                1 => {
                    let cv = carry_var
                        .clone()
                        .ok_or_else(|| rc_err(198, "param(1) requires carryover variable"))?;
                    vec![treat_var.clone(), period_var.clone(), cv]
                }
                2 => vec![
                    period_var.clone(),
                    treat_var.clone(),
                    format!("{period_var}#{treat_var}"),
                ],
                4 => vec![
                    seq_var.clone(),
                    treat_var.clone(),
                    format!("{seq_var}#{treat_var}"),
                ],
                _ => unreachable!(),
            };
            let labels: Vec<&str> = match param {
                1 => vec!["Treatment effect", "Period effect", "Carryover effect"],
                2 => vec!["Period effect", "Treatment effect", "Period*Treatment"],
                4 => vec!["Sequence effect", "Treatment effect", "Sequence*Treatment"],
                _ => unreachable!(),
            };
            let (levels, codes) = prepare_factor_codes(ds, &rows, &terms)?;
            let mut term_cols = Vec::with_capacity(terms.len());
            for term in &terms {
                term_cols.push(encode_anova_term_cols(term, rows.len(), &levels, &codes)?);
            }
            let fit = fit_anova_model(&y, &terms, &term_cols)?;
            let ms_r = if fit.df_r > 0 {
                fit.rss / (fit.df_r as f64)
            } else {
                f64::NAN
            };
            if !quiet {
                print_header();
                for (tr, lbl) in fit.terms.iter().zip(labels.iter()) {
                    let (ss, df) = if sequential {
                        (tr.seq_ss, tr.seq_df)
                    } else {
                        (tr.partial_ss, tr.partial_df)
                    };
                    format_anova_row(lbl, ss, df, Some(ms_r), Some(fit.df_r));
                }
                println!(
                    "{:>25}  {:>12.2} {:>6} {:>12.2}",
                    "Residuals", fit.rss, fit.df_r, ms_r
                );
                println!();
                println!("{:>25}  {:>12.2} {:>6}", "Total", fit.total_ss, fit.total_df);
                print_sep();
            }
            return Ok(());
        }

        // Standard split-plot crossover ANOVA (2x2 param(3) or higher-order default).
        // Intersubjects: sequence, id|sequence (error term = intrasubject residual MS).
        // Intrasubjects: period/treatment/(carryover for higher-order), residuals.
        let inter_terms = vec![seq_var.clone(), format!("{id_var}|{seq_var}")];
        let mut intra_terms: Vec<(String, &'static str)> = Vec::new();
        if is_2x2 {
            intra_terms.push((treat_var.clone(), "Treatment effect"));
            intra_terms.push((period_var.clone(), "Period effect"));
        } else {
            intra_terms.push((period_var.clone(), "Period effect"));
            intra_terms.push((treat_var.clone(), "Treatment effect"));
            if let Some(ref cv) = carry_var {
                intra_terms.push((cv.clone(), "Carryover effect"));
            }
        }
        let mut all_terms = inter_terms.clone();
        for (tn, _) in &intra_terms {
            all_terms.push(tn.clone());
        }
        let (levels, codes) = prepare_factor_codes(ds, &rows, &all_terms)?;
        let mut all_term_cols = Vec::with_capacity(all_terms.len());
        for term in &all_terms {
            all_term_cols.push(encode_anova_term_cols(term, rows.len(), &levels, &codes)?);
        }
        let full_fit = fit_anova_model(&y, &all_terms, &all_term_cols)?;
        // Also compute intersubject decomposition directly on sequence + id|sequence.
        let inter_cols = vec![all_term_cols[0].clone(), all_term_cols[1].clone()];
        let inter_fit = fit_anova_model(&y, &inter_terms, &inter_cols)?;

        let intra_rss = full_fit.rss;
        let intra_df = full_fit.df_r;
        let intra_ms = if intra_df > 0 {
            intra_rss / (intra_df as f64)
        } else {
            f64::NAN
        };

        let seq_ss = inter_fit.terms[0].seq_ss;
        let seq_df = inter_fit.terms[0].seq_df;
        let seq_ms = if seq_df > 0 {
            seq_ss / (seq_df as f64)
        } else {
            f64::NAN
        };
        let sub_rss = inter_fit.terms[1].seq_ss;
        let sub_df = inter_fit.terms[1].seq_df;
        let sub_ms = if sub_df > 0 {
            sub_rss / (sub_df as f64)
        } else {
            f64::NAN
        };

        if !quiet {
            print_header();
            println!("      Intersubjects");
            let seq_f = if seq_df > 0 && sub_df > 0 && sub_ms > 0.0 {
                seq_ms / sub_ms
            } else {
                f64::NAN
            };
            let seq_p = if seq_f.is_finite() {
                f_sf(seq_f, seq_df as f64, sub_df as f64)
            } else {
                f64::NAN
            };
            println!(
                "{:>25}  {seq_ss:>12.2} {seq_df:>6} {seq_ms:>12.2} {seq_f:>9.2} {seq_p:>10.4}",
                "Sequence effect"
            );
            let mut rem_ss = (full_fit.total_ss - seq_ss - sub_rss).max(0.0);
            let mut rem_df = full_fit.total_df.saturating_sub(seq_df + sub_df);
            let (inter_err_ms, inter_err_df) = if sequential && rem_df > 0 {
                (rem_ss / (rem_df as f64), rem_df)
            } else {
                (intra_ms, intra_df)
            };
            format_anova_row("Residuals", sub_rss, sub_df, Some(inter_err_ms), Some(inter_err_df));
            println!();
            println!("      Intrasubjects");
            for (i, (_, lbl)) in intra_terms.iter().enumerate() {
                let tr = &full_fit.terms[2 + i];
                let (ss, df) = if sequential {
                    (tr.seq_ss, tr.seq_df)
                } else {
                    (tr.partial_ss, tr.partial_df)
                };
                if sequential {
                    rem_ss = (rem_ss - ss).max(0.0);
                    rem_df = rem_df.saturating_sub(df);
                    let err_ms = if rem_df > 0 {
                        rem_ss / (rem_df as f64)
                    } else {
                        f64::NAN
                    };
                    format_anova_row(lbl, ss, df, Some(err_ms), Some(rem_df));
                } else {
                    format_anova_row(lbl, ss, df, Some(intra_ms), Some(intra_df));
                }
            }
            println!(
                "{:>25}  {intra_rss:>12.2} {intra_df:>6} {intra_ms:>12.2}",
                "Residuals"
            );
            println!();
            println!(
                "{:>25}  {:>12.2} {:>6}",
                "Total", full_fit.total_ss, full_fit.total_df
            );
            print_sep();
        }
        Ok(())
    }

    /// `[R] pkequiv`: perform bioequivalence tests for 2x2 crossover designs.
    pub(super) fn exec_pkequiv(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&var_str);
        if tokens.len() != 5 {
            return Err(rc_err(
                198,
                "pkequiv syntax: pkequiv outcome treatment period sequence id [if] [in] [, options]",
            ));
        }
        let outcome_var = tokens[0].clone();
        let treat_var = tokens[1].clone();
        let period_var = tokens[2].clone();
        let seq_var = tokens[3].clone();
        let id_var = tokens[4].clone();

        let mut compare: Option<(f64, f64)> = None;
        let mut limit: f64 = 0.2;
        let mut level: f64 = 90.0;
        let mut mode: Option<PkEquivMode> = None;
        let mut tost_opt: Option<bool> = None;
        let mut anderson = false;
        let mut noboot = false;
        let mut reps_opt: Option<usize> = None;

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["compare"]) {
                let nums: Vec<f64> = inner
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid compare({inner})")))
                    })
                    .collect::<Result<_, _>>()?;
                if nums.len() != 2 {
                    return Err(rc_err(198, "compare() requires two treatment values"));
                }
                compare = Some((nums[0], nums[1]));
            } else if let Some(inner) = parse_paren_option(&opt, &["limit"]) {
                limit = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid limit({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["reps"]) {
                let r = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid reps({inner})")))?;
                if r < 1 {
                    return Err(rc_err(198, "reps() must be positive"));
                }
                reps_opt = Some(r);
            } else if low == "log" {
                if mode.is_some() {
                    return Err(rc_err(198, "only one of log, classic, fieller, symmetric allowed"));
                }
                mode = Some(PkEquivMode::Log);
            } else if low == "classic" {
                if mode.is_some() {
                    return Err(rc_err(198, "only one of log, classic, fieller, symmetric allowed"));
                }
                mode = Some(PkEquivMode::Classic);
            } else if low == "fieller" {
                if mode.is_some() {
                    return Err(rc_err(198, "only one of log, classic, fieller, symmetric allowed"));
                }
                mode = Some(PkEquivMode::Fieller);
            } else if low == "symmetric" {
                if mode.is_some() {
                    return Err(rc_err(198, "only one of log, classic, fieller, symmetric allowed"));
                }
                mode = Some(PkEquivMode::Symmetric);
            } else if low == "tost" {
                tost_opt = Some(true);
            } else if low == "notost" {
                tost_opt = Some(false);
            } else if low == "anderson" {
                anderson = true;
            } else if low == "noboot" {
                noboot = true;
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }

        let mode = mode.unwrap_or(PkEquivMode::Log);
        if !(0.01..=0.99).contains(&limit) {
            return Err(rc_err(198, "limit() must be between 0.01 and 0.99"));
        }
        if !(level > 0.0 && level < 100.0) {
            return Err(rc_err(198, "level() must be between 0 and 100"));
        }
        if anderson && mode != PkEquivMode::Classic {
            return Err(rc_err(198, "anderson may only be combined with classic"));
        }
        if matches!(mode, PkEquivMode::Fieller | PkEquivMode::Symmetric)
            && (tost_opt.is_some() || anderson || noboot || reps_opt.is_some())
        {
            return Err(rc_err(
                198,
                "tost, notost, anderson, noboot, and reps() are not allowed with fieller or symmetric",
            ));
        }
        if noboot && reps_opt.is_some() {
            return Err(rc_err(198, "noboot may not be combined with reps()"));
        }
        let do_tost = tost_opt.unwrap_or(matches!(mode, PkEquivMode::Log | PkEquivMode::Classic));
        let do_boot = matches!(mode, PkEquivMode::Log | PkEquivMode::Classic) && !noboot;
        let reps = reps_opt.unwrap_or(1000);

        let (pairs, ref_val, test_val, ref_label, test_label) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let y_col = ds.column_index(&outcome_var)?;
            let t_col = ds.column_index(&treat_var)?;
            let p_col = ds.column_index(&period_var)?;
            let _s_col = ds.column_index(&seq_var)?;
            let id_col = ds.column_index(&id_var)?;
            let mask = self.selected_mask(ds, &qualifiers)?;

            // Collect valid observations.
            let mut valid_rows = Vec::new();
            let mut treats: Vec<f64> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                if let (Some(y), Some(t), Some(p)) = (
                    ds.rows[r][y_col].as_number(),
                    ds.rows[r][t_col].as_number(),
                    ds.rows[r][p_col].as_number(),
                ) {
                    if !ds.rows[r][id_col].is_missing() && y.is_finite() && t.is_finite() && p.is_finite() {
                        valid_rows.push((r, y, t, p));
                        if !treats.iter().any(|&v| (v - t).abs() < 1e-12) {
                            treats.push(t);
                        }
                    }
                }
            }
            treats.sort_by(|a, b| a.total_cmp(b));
            let (ref_val, test_val) = if let Some((rv, tv)) = compare {
                (rv, tv)
            } else {
                if treats.len() != 2 {
                    return Err(rc_err(
                        198,
                        "more than two treatments found; specify compare(# #)",
                    ));
                }
                (treats[0], treats[1])
            };
            let ref_label = format_cell_label(ds, t_col, &Cell::Number(ref_val));
            let test_label = format_cell_label(ds, t_col, &Cell::Number(test_val));

            // Group observations by subject ID.
            let mut by_id: HashMap<String, Vec<(f64, f64, f64)>> = HashMap::new();
            let mut id_order: Vec<String> = Vec::new();
            for (r, y, t, p) in valid_rows {
                if (t - ref_val).abs() >= 1e-12 && (t - test_val).abs() >= 1e-12 {
                    continue;
                }
                let k = cell_sort_key(&ds.rows[r][id_col]);
                if !by_id.contains_key(&k) {
                    id_order.push(k.clone());
                }
                by_id.entry(k).or_default().push((p, t, y));
            }
            let mut pairs = Vec::new();
            for k in id_order {
                let mut recs = by_id.remove(&k).unwrap_or_default();
                if recs.len() != 2 {
                    continue;
                }
                recs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let t1 = recs[0].1;
                let t2 = recs[1].1;
                let is_rt = if (t1 - ref_val).abs() < 1e-12 && (t2 - test_val).abs() < 1e-12 {
                    true
                } else if (t1 - test_val).abs() < 1e-12 && (t2 - ref_val).abs() < 1e-12 {
                    false
                } else {
                    continue;
                };
                pairs.push(BePair {
                    y1: recs[0].2,
                    y2: recs[1].2,
                    is_rt,
                });
            }
            (pairs, ref_val, test_val, ref_label, test_label)
        };

        let alpha = (100.0 - level) / 200.0;
        let use_log = mode == PkEquivMode::Log;
        let stats = compute_be_stats(&pairs, use_log)?;
        let tcrit = t_inv_two_sided(2.0 * alpha, stats.df);

        let ratio_limit_l = (1.0 - limit) * 100.0;
        let ratio_limit_u = if use_log {
            (1.0 / (1.0 - limit)) * 100.0
        } else {
            (1.0 + limit) * 100.0
        };

        let (ratio, ratio_l, ratio_u): (f64, f64, f64);
        let mut diff_vals: Option<(f64, f64, f64, f64, f64)> = None; // (ll, lu, dl, du, est)
        let mut delta_opt: Option<f64> = None;
        let mut tost_vals: Option<(f64, f64, f64, f64)> = None; // (t_u, p_u, t_l, p_l)
        let mut ah_vals: Option<(f64, f64, f64)> = None; // (t_ah, ncp, p_ah)

        match mode {
            PkEquivMode::Log => {
                let l_d = (1.0 - limit).ln();
                let u_d = -l_d;
                let dl = stats.diff - tcrit * stats.se;
                let du = stats.diff + tcrit * stats.se;
                ratio = stats.diff.exp() * 100.0;
                ratio_l = dl.exp() * 100.0;
                ratio_u = du.exp() * 100.0;
                if do_tost {
                    let t_l = (stats.diff - l_d) / stats.se;
                    let t_u = (stats.diff - u_d) / stats.se;
                    let p_l = 1.0 - central_t_cdf(t_l, stats.df);
                    let p_u = central_t_cdf(t_u, stats.df);
                    tost_vals = Some((t_u, p_u, t_l, p_l));
                }
            }
            PkEquivMode::Classic => {
                let l_d = -limit * stats.mu_r;
                let u_d = limit * stats.mu_r;
                let dl = stats.diff - tcrit * stats.se;
                let du = stats.diff + tcrit * stats.se;
                ratio = (stats.diff / stats.mu_r + 1.0) * 100.0;
                ratio_l = (dl / stats.mu_r + 1.0) * 100.0;
                ratio_u = (du / stats.mu_r + 1.0) * 100.0;
                diff_vals = Some((l_d, u_d, dl, du, stats.diff));
                if do_tost {
                    let t_l = (stats.diff - l_d) / stats.se;
                    let t_u = (stats.diff - u_d) / stats.se;
                    let p_l = 1.0 - central_t_cdf(t_l, stats.df);
                    let p_u = central_t_cdf(t_u, stats.df);
                    tost_vals = Some((t_u, p_u, t_l, p_l));
                }
                if anderson {
                    let t_ah = (stats.diff - 0.5 * (l_d + u_d)) / stats.se;
                    let ncp = (u_d - l_d) / (2.0 * stats.se);
                    let p_ah = (central_t_cdf(t_ah.abs() - ncp, stats.df)
                        - central_t_cdf(-t_ah.abs() - ncp, stats.df))
                    .clamp(0.0, 1.0);
                    ah_vals = Some((t_ah, ncp, p_ah));
                }
            }
            PkEquivMode::Fieller => {
                let (lo, hi, est) = compute_fieller_ci(&pairs, tcrit)?;
                ratio_l = lo;
                ratio_u = hi;
                ratio = est;
            }
            PkEquivMode::Symmetric => {
                let l_d = -limit * stats.mu_r;
                let u_d = limit * stats.mu_r;
                let delta = solve_symmetric_delta(stats.diff, stats.se, stats.df, alpha);
                let dl = -delta;
                let du = delta;
                delta_opt = Some(delta);
                ratio = (stats.diff / stats.mu_r + 1.0) * 100.0;
                ratio_l = (dl / stats.mu_r + 1.0) * 100.0;
                ratio_u = (du / stats.mu_r + 1.0) * 100.0;
                diff_vals = Some((l_d, u_d, dl, du, stats.diff));
            }
        }

        // Cluster bootstrap by subject ID using Stata's MT19937-64 RNG state.
        let boot_prob = if do_boot {
            let n = pairs.len();
            let mut within = 0usize;
            let mut valid = 0usize;
            let mut sample = Vec::with_capacity(n);
            for _ in 0..reps {
                sample.clear();
                for _ in 0..n {
                    let u = (self.rng_state.borrow_mut().next_u64() >> 11) as f64
                        / ((1u64 << 53) as f64);
                    let idx = (u * (n as f64)) as usize;
                    sample.push(pairs[idx.min(n - 1)].clone());
                }
                if let Ok(bs) = compute_be_stats(&sample, use_log) {
                    let bt = t_inv_two_sided(2.0 * alpha, bs.df);
                    let ok = if use_log {
                        let l_d = (1.0 - limit).ln();
                        let u_d = -l_d;
                        let bl = bs.diff - bt * bs.se;
                        let bu = bs.diff + bt * bs.se;
                        bl > l_d && bu < u_d
                    } else {
                        let l_d = -limit * bs.mu_r;
                        let u_d = limit * bs.mu_r;
                        let bl = bs.diff - bt * bs.se;
                        let bu = bs.diff + bt * bs.se;
                        bl > l_d && bu < u_d
                    };
                    if ok {
                        within += 1;
                    }
                    valid += 1;
                }
            }
            if valid > 0 {
                Some((within as f64) / (valid as f64))
            } else {
                None
            }
        } else {
            None
        };

        if !quiet {
            match mode {
                PkEquivMode::Log => {
                    println!("Log-transformed confidence interval for bioequivalence");
                    println!("Outcome:    ln({outcome_var})");
                }
                PkEquivMode::Classic => {
                    println!("Classic confidence interval for bioequivalence");
                    println!("Outcome:    {outcome_var}");
                }
                PkEquivMode::Fieller => {
                    println!("Confidence interval for bioequivalence based on Fieller's theorem");
                    println!("Outcome:    {outcome_var}");
                }
                PkEquivMode::Symmetric => {
                    println!("Symmetric confidence interval for bioequivalence");
                    println!("Outcome:    {outcome_var}");
                }
            }
            println!("Treatment: {treat_var} = {ref_label} (reference)");
            println!("           {treat_var} = {test_label} (test)");
            println!("Period:     {period_var}");
            println!("Sequence:   {seq_var}");
            println!("Subject ID: {id_var}");
            println!();
            let lvl_s = coef_table::fmt_level(level);
            println!(
                "                     [Equivalence limits]        [{lvl_s}% conf. interval]        Estimate"
            );
            println!();
            match mode {
                PkEquivMode::Log => {
                    println!("Geometric mean");
                    println!(
                        "      ratio (%) {:>10} {:>12} {:>13.3} {:>11.3} {:>14.3}",
                        fmt_limit_pct(ratio_limit_l),
                        fmt_limit_pct(ratio_limit_u),
                        ratio_l,
                        ratio_u,
                        ratio
                    );
                }
                PkEquivMode::Classic | PkEquivMode::Symmetric => {
                    println!("Arithmetic mean");
                    if let Some((ll, lu, dl, du, dest)) = diff_vals {
                        println!(
                            "     difference {:>10.3} {:>12.3} {:>13.3} {:>11.3} {:>14.3}",
                            ll, lu, dl, du, dest
                        );
                    }
                    println!(
                        "      ratio (%) {:>10} {:>12} {:>13.3} {:>11.3} {:>14.3}",
                        fmt_limit_pct(ratio_limit_l),
                        fmt_limit_pct(ratio_limit_u),
                        ratio_l,
                        ratio_u,
                        ratio
                    );
                }
                PkEquivMode::Fieller => {
                    println!("Arithmetic mean");
                    println!(
                        "      ratio (%) {:>10} {:>12} {:>13.3} {:>11.3} {:>14.3}",
                        fmt_limit_pct(ratio_limit_l),
                        fmt_limit_pct(ratio_limit_u),
                        ratio_l,
                        ratio_u,
                        ratio
                    );
                }
            }
            if let Some(bp) = boot_prob {
                println!();
                println!(
                    "Bootstrap prob. that confidence interval is within equivalence limits = {bp:.3}"
                );
            }
            if let Some((t_u, p_u, t_l, p_l)) = tost_vals {
                println!("Schuirmann's two one-sided tests");
                println!(
                    "    t statistics: Upper = {t_u:>6.3}                                     p-value = {p_u:.4}"
                );
                println!(
                    "                  Lower = {t_l:>6.3}                                     p-value = {p_l:.4}"
                );
            }
            if let Some((t_ah, ncp, p_ah)) = ah_vals {
                println!("Anderson and Hauck's test");
                println!(
                    "    t statistic = {t_ah:>6.3}     ncp = {ncp:>6.3}     p-value = {p_ah:.4}"
                );
            }
        }

        self.r_results.clear();
        self.r_matrices.clear();
        let insert_num = |map: &mut HashMap<String, Cell>, k: &str, v: f64| {
            map.insert(
                k.to_string(),
                if v.is_finite() {
                    Cell::Number(v)
                } else {
                    Cell::Missing
                },
            );
        };
        insert_num(&mut self.r_results, "ratio", ratio);
        insert_num(&mut self.r_results, "ratio_l", ratio_l);
        insert_num(&mut self.r_results, "ratio_u", ratio_u);
        insert_num(&mut self.r_results, "ratio_limit_l", ratio_limit_l);
        insert_num(&mut self.r_results, "ratio_limit_u", ratio_limit_u);
        if let Some((ll, lu, dl, du, dest)) = diff_vals {
            insert_num(&mut self.r_results, "diff", dest);
            insert_num(&mut self.r_results, "diff_l", dl);
            insert_num(&mut self.r_results, "diff_u", du);
            insert_num(&mut self.r_results, "diff_limit_l", ll);
            insert_num(&mut self.r_results, "diff_limit_u", lu);
        }
        if let Some(bp) = boot_prob {
            insert_num(&mut self.r_results, "bootprob", bp);
            insert_num(&mut self.r_results, "reps", reps as f64);
        }
        if let Some((t_u, p_u, t_l, p_l)) = tost_vals {
            insert_num(&mut self.r_results, "tost_l", t_l);
            insert_num(&mut self.r_results, "tost_u", t_u);
            insert_num(&mut self.r_results, "p_tost_l", p_l);
            insert_num(&mut self.r_results, "p_tost_u", p_u);
        }
        if let Some((t_ah, ncp, p_ah)) = ah_vals {
            insert_num(&mut self.r_results, "anderson", t_ah);
            insert_num(&mut self.r_results, "ncp_anderson", ncp);
            insert_num(&mut self.r_results, "p_anderson", p_ah);
        }
        if let Some(delta) = delta_opt {
            insert_num(&mut self.r_results, "delta", delta);
        }
        insert_num(&mut self.r_results, "sd", stats.sd_d);
        insert_num(&mut self.r_results, "limit", limit);
        insert_num(&mut self.r_results, "level", level);
        insert_num(&mut self.r_results, "refval", ref_val);
        insert_num(&mut self.r_results, "testval", test_val);
        self.r_results
            .insert("outcome".to_string(), Cell::String(outcome_var));
        self.r_results
            .insert("treatment".to_string(), Cell::String(treat_var));
        self.r_results
            .insert("period".to_string(), Cell::String(period_var));
        self.r_results
            .insert("sequence".to_string(), Cell::String(seq_var));
        self.r_results
            .insert("id".to_string(), Cell::String(id_var));
        let citype = match mode {
            PkEquivMode::Log => "log",
            PkEquivMode::Classic => "classic",
            PkEquivMode::Fieller => "fieller",
            PkEquivMode::Symmetric => "symmetric",
        };
        self.r_results
            .insert("citype".to_string(), Cell::String(citype.to_string()));
        self.r_results
            .insert("reflab".to_string(), Cell::String(ref_label));
        self.r_results
            .insert("testlab".to_string(), Cell::String(test_label));

        let mut mat = if let Some((ll, lu, dl, du, dest)) = diff_vals {
            StataMatrix::new(
                2,
                5,
                vec![
                    ll, lu, dl, du, dest, ratio_limit_l, ratio_limit_u, ratio_l, ratio_u, ratio,
                ],
            )
        } else {
            StataMatrix::new(
                1,
                5,
                vec![ratio_limit_l, ratio_limit_u, ratio_l, ratio_u, ratio],
            )
        };
        mat.set_col_names(&[
            "limit_l".to_string(),
            "limit_u".to_string(),
            "ci_l".to_string(),
            "ci_u".to_string(),
            "estimate".to_string(),
        ]);
        self.r_matrices.insert("limit_table".to_string(), mat);

        // Touch n1/n2 so struct fields remain explicitly referenced.
        let _ = (stats.n1, stats.n2);
        Ok(())
    }

    /// `[R] pksumm`: summarize pharmacokinetic measures across subjects.
    pub(super) fn exec_pksumm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opts_str) = split_comma(rest);
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let tokens = split_names(&var_str);
        if tokens.len() != 3 {
            return Err(rc_err(
                198,
                "pksumm syntax: pksumm id time concentration [if] [in] [, options]",
            ));
        }
        let id_var = tokens[0].clone();
        let time_var = tokens[1].clone();
        let conc_var = tokens[2].clone();

        let mut trapezoid = false;
        let mut fit_n: usize = 3;
        let mut notimechk = false;
        let mut nodots = false;
        let mut want_graph = false;
        let mut graph_stat = "auc".to_string();

        for opt in split_option_tokens(opts_str) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["fit"]) {
                let f = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid fit({inner})")))?;
                if f < 2 {
                    return Err(rc_err(198, "fit() must be at least 2"));
                }
                fit_n = f;
            } else if let Some(inner) = parse_paren_option(&opt, &["stat"]) {
                let s = inner.trim().to_ascii_lowercase();
                if !is_pk_stat_name(&s) {
                    return Err(rc_err(198, format!("invalid statistic '{inner}' in stat()")));
                }
                graph_stat = s;
            } else if matches!(
                low.as_str(),
                "trapezoid" | "trapezoi" | "trapezo" | "trapez" | "trape" | "trap"
            ) {
                trapezoid = true;
            } else if low == "notimechk" {
                notimechk = true;
            } else if low == "nodots" {
                nodots = true;
            } else if matches!(low.as_str(), "graph" | "grap" | "gra" | "gr") {
                want_graph = true;
            }
        }

        let (mut gopts, saving) = self.parse_graph_options(opts_str);
        // For pksumm, fraction is the default histogram y-axis mode (not density).
        if !opts_str.to_ascii_lowercase().contains("density")
            && !opts_str.to_ascii_lowercase().contains("freq")
            && !opts_str.to_ascii_lowercase().contains("percent")
        {
            gopts.hist_mode = crate::graphics::HistMode::Fraction;
        }

        let (measures, n_subj) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let id_col = ds.column_index(&id_var)?;
            let time_col = ds.column_index(&time_var)?;
            let conc_col = ds.column_index(&conc_var)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let groups = group_rows_by_id(ds, id_col, &mask);
            if groups.is_empty() {
                return Err(rc_err(2000, "no observations"));
            }

            let show_dots = !quiet && !nodots;
            let mut measures = Vec::with_capacity(groups.len());
            let mut first_tmax: Option<f64> = None;
            for (_, rows) in &groups {
                let mut pairs = Vec::with_capacity(rows.len());
                for &r in rows {
                    if let (Some(t), Some(c)) =
                        (ds.rows[r][time_col].as_number(), ds.rows[r][conc_col].as_number())
                    {
                        if t.is_finite() && c.is_finite() {
                            pairs.push((t, c));
                        }
                    }
                }
                if show_dots {
                    print!(".");
                }
                let pk = compute_pk_measures(pairs, fit_n, trapezoid)?;
                if !notimechk {
                    if let Some(ft) = first_tmax {
                        if (pk.tmax - ft).abs() > 1e-9 {
                            if show_dots {
                                println!();
                            }
                            return Err(rc_err(
                                459,
                                "maximum follow-up time is not equal for all subjects; use notimechk to override",
                            ));
                        }
                    } else {
                        first_tmax = Some(pk.tmax);
                    }
                }
                measures.push(pk);
            }
            if show_dots {
                println!();
            }
            let n = measures.len();
            (measures, n)
        };

        if !quiet {
            println!("Summary statistics for the pharmacokinetic measures");
            println!(
                "                                                         Number of observations = {:>9}",
                n_subj
            );
            println!(
                "      Measure          Mean       Median      Variance    Skewness     Kurtosis    p-value"
            );
            println!();
            for name in PK_ALL_STATS {
                let mut vals: Vec<f64> = measures
                    .iter()
                    .filter_map(|m| m.get(name))
                    .filter(|v| v.is_finite())
                    .collect();
                let n = vals.len();
                if n == 0 {
                    println!(
                        "{name:>13}  {:>12} {:>12} {:>13} {:>11} {:>12} {:>10}",
                        ".", ".", ".", ".", ".", "."
                    );
                    continue;
                }
                let nf = n as f64;
                let mean = vals.iter().sum::<f64>() / nf;
                vals.sort_by(|a, b| a.total_cmp(b));
                let median = if n % 2 == 1 {
                    vals[n / 2]
                } else {
                    0.5 * (vals[n / 2 - 1] + vals[n / 2])
                };
                let ss: f64 = vals.iter().map(|&x| (x - mean).powi(2)).sum();
                let var = if n > 1 { ss / ((n - 1) as f64) } else { f64::NAN };
                let m2 = ss / nf;
                let (skew_s, kurt_s) = if m2 > 0.0 && n >= 2 {
                    let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / nf;
                    let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / nf;
                    let skew = m3 / m2.powf(1.5);
                    let kurt = m4 / (m2 * m2);
                    (format!("{skew:.2}"), format!("{kurt:.2}"))
                } else {
                    (".".to_string(), ".".to_string())
                };
                let p_s = sktest_p_value(&vals)
                    .map(|p| format!("{p:.2}"))
                    .unwrap_or_else(|| ".".to_string());
                println!(
                    "{name:>13}  {mean:>12.2} {median:>12.2} {var:>13.2} {skew_s:>11} {kurt_s:>12} {p_s:>10}"
                );
            }
        }

        if want_graph {
            let mut tmp = make_empty_dataset(Release::V118, ByteOrder::LittleEndian);
            let xtitle = match graph_stat.as_str() {
                "auc" => "AUC",
                "aucline" => "Linear fit AUC for AUC 0-inf.",
                "aucexp" => "Exponential fit AUC for AUC 0-inf.",
                "auclog" => "Linear fit to log concentration AUC for AUC 0-inf.",
                "half" => "Half life",
                "ke" => "Elimination rate",
                "cmax" => "Maximum concentration",
                "tmax" => "Time at last concentration",
                "tomc" => "Time of maximum concentration",
                other => other,
            };
            tmp.variables.push(VariableMeta {
                name: graph_stat.clone(),
                storage_type: VariableType::Double,
                format: "%9.0g".to_string(),
                label: xtitle.to_string(),
                value_label: String::new(),
            });
            for m in &measures {
                let cell = m
                    .get(&graph_stat)
                    .filter(|v| v.is_finite())
                    .map(Cell::Number)
                    .unwrap_or(Cell::Missing);
                tmp.rows.push(vec![cell]);
            }
            let mask = vec![true; tmp.rows.len()];
            if gopts.xtitle.is_none() {
                gopts.xtitle = Some(xtitle.to_string());
            }
            let (svg, _) =
                crate::graphics::render_histogram_svg(&tmp, &graph_stat, &mask, &gopts)?;
            self.maybe_save_svg(&svg, saving)?;
            self.last_graph_svg = Some(svg);
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n_subj as f64));
        Ok(())
    }
}
