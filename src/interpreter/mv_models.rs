#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity, dead_code)]
//! Estimation commands for the Stata `[MV]` Multivariate Statistics manual:
//! `pca`/`pcamat`, `canon`, `manova`, `procrustes`, `matrix dissimilarity`,
//! and their stored results / predictions.

use super::*;
use super::mv_cmds::{
    complete_matrix, covariance_to_corr, manova_quartet,
    parse_matrix_arg, print_quartet_lines, put_variable, stata_to_mat, QuartetStat,
};
use crate::mv::*;
use crate::output::{print, println};

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

fn to_stata(r: usize, c: usize, m: &[Vec<f64>]) -> StataMatrix {
    to_stata_matrix(r, c, m)
}

fn with_names(mut sm: StataMatrix, rn: &[String], cn: &[String]) -> StataMatrix {
    sm.row_names = rn.to_vec();
    sm.col_names = cn.to_vec();
    sm
}

fn set_scalar(map: &mut HashMap<String, Cell>, key: &str, v: f64) {
    map.insert(key.to_string(), Cell::Number(v));
}

fn set_str(map: &mut HashMap<String, Cell>, key: &str, v: &str) {
    map.insert(key.to_string(), Cell::String(v.to_string()));
}

/// Sample covariance and full correlation matrix, with optional weights.
/// For `fweight`: effective `N = sum(w)` and divisor `N - 1`.
/// For `aweight`: weights rescaled to sum to `n_obs` and divisor `n_obs - 1`.
fn weighted_sample_cov_corr(
    rows: &[Vec<f64>],
    weights: Option<(&[f64], bool)>,
) -> (Vec<f64>, Vec<f64>, Mat, Mat, usize) {
    let n_obs = rows.len();
    let p = rows.first().map_or(0, Vec::len);
    if n_obs == 0 {
        return (vec![0.0; p], vec![0.0; p], zeros(p, p), zeros(p, p), 0);
    }
    let (eff_w, eff_n, denom): (Vec<f64>, f64, f64) = match weights {
        None => (vec![1.0; n_obs], n_obs as f64, if n_obs > 1 { (n_obs - 1) as f64 } else { 1.0 }),
        Some((ws, true)) => {
            let sw: f64 = ws.iter().sum();
            (ws.to_vec(), sw, (sw - 1.0).max(1.0))
        }
        Some((ws, false)) => {
            let sw: f64 = ws.iter().sum::<f64>().max(1e-30);
            let scaled: Vec<f64> = ws.iter().map(|&w| w * n_obs as f64 / sw).collect();
            (scaled, n_obs as f64, if n_obs > 1 { (n_obs - 1) as f64 } else { 1.0 })
        }
    };
    let wsum: f64 = eff_w.iter().sum::<f64>().max(1e-30);
    let mut means = vec![0.0; p];
    for (r, &w) in rows.iter().zip(&eff_w) {
        for j in 0..p {
            means[j] += w * r[j];
        }
    }
    for v in &mut means {
        *v /= wsum;
    }
    let mut cov = zeros(p, p);
    for (r, &w) in rows.iter().zip(&eff_w) {
        for i in 0..p {
            let di = r[i] - means[i];
            for j in 0..p {
                cov[i][j] += w * di * (r[j] - means[j]);
            }
        }
    }
    for row in cov.iter_mut() {
        for v in row.iter_mut() {
            *v /= denom;
        }
    }
    let sds: Vec<f64> = (0..p).map(|i| cov[i][i].max(0.0).sqrt()).collect();
    let corr = covariance_to_corr(&cov);
    (means, sds, cov, corr, eff_n.round() as usize)
}

fn eval_mv_weights(
    ds: &Dataset,
    weight_clause: Option<&(crate::regression::WeightKind, String)>,
) -> Result<Option<(Vec<f64>, bool)>, String> {
    let Some((wk, wexpr)) = weight_clause else {
        return Ok(None);
    };
    let is_fw = match wk {
        crate::regression::WeightKind::FWeight => true,
        crate::regression::WeightKind::AWeight => false,
        crate::regression::WeightKind::PWeight => {
            return Err(rc_err(101, "pweight weights are not allowed"));
        }
        crate::regression::WeightKind::IWeight => {
            return Err(rc_err(101, "iweight weights are not allowed"));
        }
    };
    let wcol = ds.column_index(wexpr.trim())?;
    let mut out = Vec::with_capacity(ds.row_count());
    for r in 0..ds.row_count() {
        out.push(ds.rows[r][wcol].as_number().unwrap_or(f64::NAN));
    }
    Ok(Some((out, is_fw)))
}

fn sample_cov_corr(rows: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>, Mat, Mat, usize) {
    weighted_sample_cov_corr(rows, None)
}

// ---------------------------------------------------------------------------
// PCA / pcamat
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct PcaFit {
    pub names: Vec<String>,
    pub means: Vec<f64>,
    pub sds: Vec<f64>,
    pub correlation: bool,
    pub evals: Vec<f64>,
    pub evecs: Mat,        // full p x p unrotated eigenvectors
    #[serde(default)]
    pub corr_cov: Mat,     // analyzed p x p matrix C
    pub f_retained: usize, // number of retained components
    #[serde(default)]
    pub rot_l: Option<Mat>,
    #[serde(default)]
    pub rot_t: Option<Mat>,
    #[serde(default)]
    pub rot_ev: Option<Vec<f64>>,
    #[serde(default)]
    pub rot_phi: Option<Mat>,
    #[serde(default)]
    pub rot_label: Option<String>,
    #[serde(default)]
    pub rot_class: Option<String>,
    pub n_obs: usize,
    pub sample_mask: Vec<bool>,
    pub rho: f64,
    pub trace: f64,
    pub vce_normal: bool,
}

/// Compute Anderson (1963) / Girshick (1939) normal-theory `(b, V, col_eqs, col_names)`
/// for eigenvalues and the first `f` eigenvectors of a `p x p` symmetric matrix.
fn compute_pca_vce(
    evals: &[f64],
    evecs: &Mat,
    f: usize,
    n: usize,
    names: &[String],
) -> (Vec<f64>, Mat, Vec<String>, Vec<String>) {
    let p = evals.len();
    let nf = n as f64;
    let dim = f + f * p;
    let mut b = Vec::with_capacity(dim);
    let mut eqs = Vec::with_capacity(dim);
    let mut cnames = Vec::with_capacity(dim);
    for k in 0..f {
        b.push(evals[k]);
        eqs.push("Eigenvalues".to_string());
        cnames.push(format!("Comp{}", k + 1));
    }
    for k in 0..f {
        for i in 0..p {
            b.push(evecs[i][k]);
            eqs.push(format!("Comp{}", k + 1));
            cnames.push(names[i].clone());
        }
    }
    let mut v = zeros(dim, dim);
    // Eigenvalue variances/covariances including Girshick (1939) O(n^{-2}) terms
    for i in 0..f {
        let corr_sum: f64 = (0..p)
            .filter(|&j| j != i && (evals[i] - evals[j]).abs() >= 1e-12)
            .map(|j| {
                let r = evals[j] / (evals[i] - evals[j]);
                r * r
            })
            .sum();
        let var_i = (2.0 * evals[i] * evals[i] / nf) * (1.0 - corr_sum / nf).max(0.0);
        v[i][i] = var_i;
        for j in (i + 1)..f {
            let diff = evals[i] - evals[j];
            if diff.abs() >= 1e-12 {
                let r = (evals[i] * evals[j]) / diff;
                let cov_ij = (2.0 / (nf * nf)) * r * r;
                v[i][j] = cov_ij;
                v[j][i] = cov_ij;
            }
        }
    }
    // Eigenvector blocks: Var(v_i) = (1/n) * sum_{j!=i} (lam_i lam_j / (lam_i - lam_j)^2) v_j v_j'
    // Cov(v_i, v_j) = -(1/n) * (lam_i lam_j / (lam_i - lam_j)^2) v_j v_i'
    for i in 0..f {
        let base_i = f + i * p;
        for j in 0..p {
            if j == i {
                continue;
            }
            let diff = evals[i] - evals[j];
            if diff.abs() < 1e-12 {
                continue;
            }
            let coef = (evals[i] * evals[j]) / (nf * diff * diff);
            for a in 0..p {
                for bb in 0..p {
                    v[base_i + a][base_i + bb] += coef * evecs[a][j] * evecs[bb][j];
                }
            }
        }
        for j in 0..f {
            if j == i {
                continue;
            }
            let diff = evals[i] - evals[j];
            if diff.abs() < 1e-12 {
                continue;
            }
            let coef = -(evals[i] * evals[j]) / (nf * diff * diff);
            let base_j = f + j * p;
            for a in 0..p {
                for bb in 0..p {
                    v[base_i + a][base_j + bb] = coef * evecs[a][j] * evecs[bb][i];
                }
            }
        }
    }
    (b, v, eqs, cnames)
}

pub(super) fn exec_pca_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let mut n_components: Option<usize> = None;
    let mut mineigen: Option<f64> = None;
    let mut covariance = false;
    let mut correlation_opt = false;
    let mut vce_normal = false;
    let mut novce = false;
    let mut means_opt = false;
    let mut blanks: Option<f64> = None;
    let mut norotated = false;
    let mut _tol: Option<f64> = None;
    let mut _ignore = false;
    let mut level = interp.level;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["components", "comp", "compo", "compon", "compone", "componen", "component"]) {
            n_components = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid components({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["factors", "factor", "fac", "fact", "facto"]) {
            n_components = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid factors({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["mineigen", "mineig", "minei"]) {
            mineigen = Some(inner.trim().parse::<f64>().map_err(|_| format!("invalid mineigen({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
            let v = inner.trim().to_ascii_lowercase();
            if v.starts_with("normal") || v == "n" {
                vce_normal = true;
            } else if v.starts_with("none") || v.is_empty() || v == "o" {
                vce_normal = false;
            } else {
                return Err(format!("pca vce({inner}) is not supported"));
            }
        } else if let Some(inner) = parse_paren_option(&opt, &["blanks", "blank"]) {
            blanks = Some(inner.trim().parse::<f64>().map_err(|_| format!("invalid blanks({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["tol"]) {
            _tol = Some(inner.trim().parse::<f64>().map_err(|_| format!("invalid tol({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "lev"]) {
            level = inner.trim().parse::<f64>().map_err(|_| format!("invalid level({inner})"))?;
        } else if low == "covariance" || low == "cov" {
            covariance = true;
        } else if low == "correlation" || low == "corr" {
            correlation_opt = true;
        } else if low == "novce" {
            novce = true;
        } else if low == "means" || low == "mean" {
            means_opt = true;
        } else if low == "norotated" || low == "norot" {
            norotated = true;
        } else if low == "ignore" || low == "ign" {
            _ignore = true;
        } else if low == "vce" || low == "vc" {
            vce_normal = true;
        } else {
            return Err(format!("pca option is not implemented: {opt}"));
        }
    }
    if main.trim().is_empty() {
        // Replay stored results.
        let fit = interp
            .mv_state
            .last_pca
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let show_vce = fit.vce_normal && !novce;
        let f_show = n_components.unwrap_or(fit.f_retained).min(fit.names.len());
        if !quiet {
            print_pca_fit(interp, &fit, f_show, mineigen, blanks, means_opt, covariance, correlation_opt, show_vce, norotated);
        }
        return Ok(());
    }
    let (main_no_w, weight_clause) = split_weight_clause(main)?;
    let (var_part_raw, qualifiers) = split_qualifiers(&main_no_w)?;
    let var_part = var_part_raw.replace(" - ", "-");
    let (names, rows, used, _first) = complete_matrix(interp, &var_part, &qualifiers)?;
    let p = names.len();
    if p == 0 {
        return Err(rc_err(100, "varlist required"));
    }
    let (means, sds, cov, corr, n) = if let Some(ref wc) = weight_clause {
        let ds_w = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
        let w_info = eval_mv_weights(&ds_w, Some(wc))?;
        let (ws_all, is_fw) = w_info.unwrap();
        let mut ws_used = Vec::with_capacity(rows.len());
        let mut rows_w = Vec::with_capacity(rows.len());
        let mut row_pos = 0usize;
        for (ri, &ok) in used.iter().enumerate() {
            if ok {
                let w = ws_all[ri];
                if w.is_finite() && w > 0.0 {
                    ws_used.push(w);
                    rows_w.push(rows[row_pos].clone());
                }
                row_pos += 1;
            }
        }
        weighted_sample_cov_corr(&rows_w, Some((&ws_used, is_fw)))
    } else {
        sample_cov_corr(&rows)
    };
    if n <= 1 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let use_cov = covariance && !correlation_opt;
    let c = if use_cov { cov.clone() } else { corr.clone() };
    let (evals, mut evecs) = eigen_symmetric(&c);
    canonicalize_eigenvectors(&mut evecs);
    let trace: f64 = evals.iter().sum();
    let min_ev = mineigen.unwrap_or(1e-5);
    let mut f = match n_components {
        Some(k) => k.min(p),
        None => evals.iter().filter(|&&v| v >= min_ev).count(),
    };
    if f == 0 {
        f = p.min(1);
    }
    if let Some(k) = n_components {
        f = k.min(p);
    }
    let rho: f64 = if trace > 0.0 {
        evals.iter().take(f).sum::<f64>() / trace
    } else {
        0.0
    };
    let retained: Mat = (0..p).map(|i| (0..f).map(|k| evecs[i][k]).collect()).collect();
    let mut psi = vec![0.0; p];
    for j in 0..p {
        let diag = c[j][j];
        let explained: f64 = (0..f).map(|k| evals[k] * evecs[j][k] * evecs[j][k]).sum();
        psi[j] = if diag > 0.0 { (1.0 - explained / diag).max(0.0) } else { 0.0 };
    }
    let use_vce = vce_normal && !novce;
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "pca");
    set_str(&mut e_map, "cmdline", &format!("pca {rest}"));
    set_str(&mut e_map, "Ctype", if use_cov { "covariance" } else { "correlation" });
    set_str(&mut e_map, "title", "Principal components");
    set_str(&mut e_map, "properties", if use_vce { "b V eigen" } else { "nob noV eigen" });
    set_str(&mut e_map, "predict", "pcapredict");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    if use_vce {
        set_str(&mut e_map, "vce", "normal");
        set_str(&mut e_map, "vcetype", "multivariate normality");
    }
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "f", f as f64);
    set_scalar(&mut e_map, "rho", rho);
    set_scalar(&mut e_map, "trace", trace);
    let lndet = log_det_pd(&c).unwrap_or(f64::NAN);
    set_scalar(&mut e_map, "lndet", lndet);
    let cond = if evals.last().copied().unwrap_or(0.0).abs() > 0.0 {
        evals[0] / evals[evals.len() - 1]
    } else {
        f64::INFINITY
    };
    set_scalar(&mut e_map, "cond", cond);
    // Bartlett independence & sphericity tests on correlation matrix R
    let df_ind = p * (p - 1) / 2;
    let df_sph = (p + 2) * (p - 1) / 2;
    if let Some(ld_r) = log_det_pd(&corr) {
        let chi2_ind = -(n as f64 - 1.0 - (2.0 * p as f64 + 5.0) / 6.0) * ld_r;
        let chi2_sph = -(n as f64 - 1.0 - (2.0 * p as f64 * p as f64 + p as f64 + 2.0) / (6.0 * p as f64)) * ld_r;
        set_scalar(&mut e_map, "chi2_i", chi2_ind);
        set_scalar(&mut e_map, "df_i", df_ind as f64);
        set_scalar(&mut e_map, "p_i", chi2_sf(chi2_ind, df_ind as f64));
        set_scalar(&mut e_map, "chi2_s", chi2_sph);
        set_scalar(&mut e_map, "df_s", df_sph as f64);
        set_scalar(&mut e_map, "p_s", chi2_sf(chi2_sph, df_sph as f64));
    }
    interp.e_results = e_map;
    interp.e_matrices.clear();
    interp.e_matrices.insert("C".to_string(), with_names(to_stata(p, p, &c), &names, &names));
    interp.e_matrices.insert("means".to_string(), with_names(to_stata(1, p, std::slice::from_ref(&means)), &["".to_string()], &names));
    interp.e_matrices.insert("sds".to_string(), with_names(to_stata(1, p, std::slice::from_ref(&sds)), &["".to_string()], &names));
    interp.e_matrices.insert("Ev".to_string(), to_stata(1, p, std::slice::from_ref(&evals)));
    interp.e_matrices.insert("L".to_string(), with_names(to_stata(p, f, &retained), &names, &(0..f).map(|k| format!("Comp{}", k + 1)).collect::<Vec<_>>()));
    interp.e_matrices.insert("Psi".to_string(), with_names(to_stata(1, p, std::slice::from_ref(&psi)), &["".to_string()], &names));
    if use_vce {
        let (b_vec, v_mat, eqs, cnames) = compute_pca_vce(&evals, &evecs, f, n, &names);
        let mut b_sm = StataMatrix::new(1, b_vec.len(), b_vec);
        b_sm.col_eqs = eqs.clone();
        b_sm.col_names = cnames.clone();
        let mut v_sm = to_stata(v_mat.len(), v_mat.len(), &v_mat);
        v_sm.row_eqs = eqs.clone();
        v_sm.col_eqs = eqs;
        v_sm.row_names = cnames.clone();
        v_sm.col_names = cnames;
        interp.e_matrices.insert("b".to_string(), b_sm);
        interp.e_matrices.insert("V".to_string(), v_sm);
    }
    let mut comp_stats = zeros(p, 4);
    let mut cum = 0.0;
    for k in 0..p {
        let prop = if trace > 0.0 { evals[k] / trace } else { 0.0 };
        cum += prop;
        let diff = if k + 1 < p { evals[k] - evals[k + 1] } else { f64::NAN };
        comp_stats[k] = vec![evals[k], diff, prop, cum];
    }
    interp.e_matrices.insert(
        "components".to_string(),
        with_names(
            to_stata(p, 4, &comp_stats),
            &(0..p).map(|k| format!("Comp{}", k + 1)).collect::<Vec<_>>(),
            &["Eigenvalue".to_string(), "Difference".to_string(), "Proportion".to_string(), "Cumulative".to_string()],
        ),
    );
    interp.e_sample = Some(used.clone());
    interp.mv_state.last_pca = Some(PcaFit {
        names: names.clone(),
        means,
        sds,
        correlation: !use_cov,
        evals: evals.clone(),
        evecs,
        corr_cov: c.clone(),
        f_retained: f,
        rot_l: None,
        rot_t: None,
        rot_ev: None,
        rot_phi: None,
        rot_label: None,
        rot_class: None,
        n_obs: n,
        sample_mask: used,
        rho,
        trace,
        vce_normal: use_vce,
    });
    let _ = level;
    if !quiet {
        if use_vce && !use_cov {
            println!("Note: vce(normal) standard errors assume multivariate normality for a covariance matrix.");
        }
        print_pca_fit(interp, interp.mv_state.last_pca.as_ref().unwrap(), f, None, blanks, means_opt, false, false, use_vce, true);
    }
    Ok(())
}

fn print_pca_fit(
    _interp: &Interpreter,
    fit: &PcaFit,
    f: usize,
    _mineigen: Option<f64>,
    blanks: Option<f64>,
    means_opt: bool,
    _cov_flag: bool,
    _corr_flag: bool,
    _estimation: bool,
    norotated: bool,
) {
    let p = fit.names.len();
    let ctype = if fit.correlation { "correlation" } else { "covariance" };
    let use_rot = !norotated && fit.rot_l.is_some();
    let rot_txt = if use_rot {
        fit.rot_label.as_deref().unwrap_or("rotated")
    } else {
        "(unrotated = principal)"
    };
    println!(
        "Principal components/{}                    Number of obs      = {:>9}",
        ctype, fit.n_obs
    );
    println!(
        "                                                   Number of comp.    = {:>9}",
        f
    );
    println!(
        "                                                   Trace              = {:>9.6}",
        fit.trace
    );
    println!(
        "      Rotation: {:<35} Rho                = {:>9.4}",
        rot_txt, fit.rho
    );
    println!();
    if use_rot {
        let rev = fit.rot_ev.as_deref().unwrap_or(&fit.evals);
        let k = rev.len().min(f);
        let is_oblique = fit.rot_class.as_deref() == Some("oblique");
        if is_oblique {
            println!("      Component        Variance           Proportion");
            println!();
            for j in 0..k {
                let ev = rev[j];
                let prop = if fit.trace > 0.0 { ev / fit.trace } else { 0.0 };
                println!(
                    "           Comp{:<2}      {:>10}           {:>9.4}",
                    j + 1,
                    fmt(ev, 6),
                    prop
                );
            }
            println!("  (Note: rotated components are correlated)");
        } else {
            println!("      Component        Variance     Difference           Proportion    Cumulative");
            println!();
            let mut cum = 0.0;
            for j in 0..k {
                let ev = rev[j];
                let diff = if j + 1 < k { format!("{:.6}", ev - rev[j + 1]) } else { ".".to_string() };
                let prop = if fit.trace > 0.0 { ev / fit.trace } else { 0.0 };
                cum += prop;
                println!(
                    "           Comp{:<2}      {:>10}     {:>10}           {:>9.4}     {:>9.4}",
                    j + 1,
                    fmt(ev, 6),
                    diff,
                    prop,
                    cum
                );
            }
        }
        println!();
        println!("      Rotated components");
        println!();
        let rl = fit.rot_l.as_ref().unwrap();
        let kr = rl.first().map_or(0, Vec::len);
        let (ltl_inv, _) = pinv_symmetric(&matmul(&transpose(rl), rl));
        let p_l = matmul(&matmul(rl, &ltl_inv), &transpose(rl));
        let c_mat = if fit.corr_cov.len() == p { fit.corr_cov.clone() } else { eye(p) };
        let expl_mat = matmul(&matmul(&p_l, &c_mat), &p_l);
        print!("               Variable");
        for j in 0..kr {
            print!("   Comp{}", j + 1);
        }
        println!("   Unexplained");
        println!();
        for i in 0..p {
            print!("  {:>18}", fit.names[i]);
            for j in 0..kr {
                let l = rl[i][j];
                if let Some(b) = blanks {
                    if l.abs() < b {
                        print!("        .");
                        continue;
                    }
                }
                print!("   {:>8.4}", l);
            }
            let diag = c_mat[i][i];
            let unexpl = if diag > 0.0 { (1.0 - expl_mat[i][i] / diag).max(0.0) } else { 0.0 };
            println!("      {:>7.4}", unexpl);
        }
    } else {
        println!("      Component       Eigenvalue     Difference           Proportion    Cumulative");
        println!();
        let mut cum = 0.0;
        for k in 0..p {
            let ev = fit.evals[k];
            let diff = if k + 1 < p { format!("{:.6}", ev - fit.evals[k + 1]) } else { ".".to_string() };
            let prop = if fit.trace > 0.0 { ev / fit.trace } else { 0.0 };
            cum += prop;
            println!(
                "           Comp{:<2}      {:>10}     {:>10}           {:>9.4}     {:>9.4}",
                k + 1,
                fmt(ev, 6),
                diff,
                prop,
                cum
            );
        }
        println!();
        println!("      Principal components (eigenvectors)");
        println!();
        print!("               Variable");
        for k in 0..f {
            print!("   Comp{}", k + 1);
        }
        println!("   Unexplained");
        println!();
        for i in 0..p {
            print!("  {:>18}", fit.names[i]);
            let mut explained = 0.0;
            for k in 0..f {
                let l = fit.evecs.get(i).and_then(|r| r.get(k)).copied().unwrap_or(0.0);
                if let Some(b) = blanks {
                    if l.abs() < b {
                        print!("        .");
                    } else {
                        print!("   {:>8.4}", l);
                    }
                } else {
                    print!("   {:>8.4}", l);
                }
                explained += fit.evals[k] * l * l;
            }
            let diag = if fit.correlation { 1.0 } else {
                fit.sds[i] * fit.sds[i]
            };
            let unexpl = if diag > 0.0 { (1.0 - explained / diag).max(0.0) } else { 0.0 };
            println!("      {:>7.4}", unexpl);
        }
    }
    if means_opt {
        println!();
        println!("Means and standard deviations");
        for i in 0..p {
            println!("  {:>14} mean {:>10} sd {:>10}", fit.names[i], fmt(fit.means[i], 6), fmt(fit.sds[i], 6));
        }
    }
}

pub(super) fn exec_pcamat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let toks: Vec<&str> = main.split_whitespace().collect();
    if toks.is_empty() {
        return Err(rc_err(198, "pcamat requires a matrix name"));
    }
    let mat_name = toks[0];
    let mut n_obs: Option<usize> = None;
    let mut shape = "full".to_string();
    let mut names_opt: Option<Vec<String>> = None;
    let mut n_components: Option<usize> = None;
    let mut covariance = false;
    let mut correlation_opt = false;
    let mut vce_normal = false;
    let mut novce = false;
    let mut blanks = None;
    let mut sds_opt: Option<Mat> = None;
    let mut means_opt: Option<Mat> = None;
    let mut forcepsd = false;
    let mut level = interp.level;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["n"]) {
            n_obs = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid n({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["shape"]) {
            shape = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["names", "name"]) {
            names_opt = Some(split_names(strip_quotes(inner.trim())));
        } else if let Some(inner) = parse_paren_option(&opt, &["components", "comp", "compo", "compon", "compone", "componen", "component"]) {
            n_components = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid components({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["factors", "factor", "fac"]) {
            n_components = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid factors({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
            let v = inner.trim().to_ascii_lowercase();
            vce_normal = v.starts_with("normal") || v == "n";
        } else if let Some(inner) = parse_paren_option(&opt, &["blanks", "blank"]) {
            blanks = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid blanks({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "lev"]) {
            level = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
        } else if let Some(inner) = parse_paren_option(&opt, &["sds", "sd"]) {
            let m = parse_matrix_arg(interp, &inner)?;
            sds_opt = Some(m);
        } else if let Some(inner) = parse_paren_option(&opt, &["means", "mean"]) {
            let m = parse_matrix_arg(interp, &inner)?;
            means_opt = Some(m);
        } else if low == "covariance" || low == "cov" {
            covariance = true;
        } else if low == "correlation" || low == "corr" {
            correlation_opt = true;
        } else if low == "novce" {
            novce = true;
        } else if low == "forcepsd" {
            forcepsd = true;
        } else {
            return Err(format!("pcamat option is not implemented: {opt}"));
        }
    }
    let _ = (level, vce_normal, novce);
    let n = n_obs.ok_or_else(|| rc_err(198, "option n() is required with pcamat"))?;
    if n <= 1 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let raw = parse_matrix_arg(interp, mat_name)?;
    let r_raw = raw.len();
    let c_raw = raw.first().map_or(0, Vec::len);
    let is_sq = r_raw == c_raw && r_raw >= 1 && raw.iter().all(|r| r.len() == r_raw);
    let p = if shape == "full" || is_sq {
        r_raw
    } else {
        let len = r_raw * c_raw;
        (((1.0 + 8.0 * len as f64).sqrt() - 1.0) / 2.0).round() as usize
    };
    let mut mat = zeros(p, p);
    if shape == "full" || (is_sq && matches!(shape.as_str(), "lower" | "low" | "upper" | "upp" | "u")) {
        if !is_sq {
            return Err(rc_err(503, "matrix must be square"));
        }
        for i in 0..p {
            for j in 0..p {
                mat[i][j] = match shape.as_str() {
                    "lower" | "low" => if j <= i { raw[i][j] } else { raw[j][i] },
                    "upper" | "upp" | "u" => if j >= i { raw[i][j] } else { raw[j][i] },
                    _ => raw[i][j],
                };
            }
        }
    } else {
        let flat: Vec<f64> = raw.iter().flatten().copied().collect();
        if flat.len() != p * (p + 1) / 2 {
            return Err(rc_err(503, "matrix is not a triangular vector"));
        }
        if shape == "lower" || shape == "low" {
            let mut k = 0;
            for i in 0..p {
                for j in 0..=i {
                    mat[i][j] = flat[k];
                    mat[j][i] = flat[k];
                    k += 1;
                }
            }
        } else if shape == "upper" || shape == "upp" || shape == "u" {
            let mut k = 0;
            for i in 0..p {
                for j in i..p {
                    mat[i][j] = flat[k];
                    mat[j][i] = flat[k];
                    k += 1;
                }
            }
        } else {
            return Err(rc_err(198, format!("invalid shape({shape})")));
        }
    }
    let names: Vec<String> = names_opt.unwrap_or_else(|| (1..=p).map(|i| format!("c{i}")).collect());
    if names.len() != p {
        return Err(rc_err(198, "names() length does not match matrix dimension"));
    }
    if forcepsd {
        let (ev, vv) = eigen_symmetric(&mat);
        let mut rebuilt = zeros(p, p);
        for k in 0..p {
            if ev[k] > 0.0 {
                for i in 0..p {
                    for j in 0..p {
                        rebuilt[i][j] += ev[k] * vv[i][k] * vv[j][k];
                    }
                }
            }
        }
        mat = rebuilt;
    }
    let use_cov = covariance && !correlation_opt;
    let sds_raw: Vec<f64> = if let Some(ref sm) = sds_opt {
        sm.iter().flatten().copied().collect()
    } else {
        (0..p).map(|i| mat[i][i].max(0.0).sqrt()).collect()
    };
    let c = if use_cov {
        if let Some(ref _sd) = sds_opt {
            // Correlation matrix passed with sds() + covariance -> D * R * D
            let mut cov_m = zeros(p, p);
            for i in 0..p {
                for j in 0..p {
                    cov_m[i][j] = mat[i][j] * sds_raw[i] * sds_raw[j];
                }
            }
            cov_m
        } else {
            mat.clone()
        }
    } else if sds_opt.is_some() {
        mat.clone()
    } else {
        covariance_to_corr(&mat)
    };
    let (evals, mut evecs) = eigen_symmetric(&c);
    canonicalize_eigenvectors(&mut evecs);
    let trace: f64 = evals.iter().sum();
    let f = n_components.unwrap_or(p).min(p);
    let rho: f64 = if trace > 0.0 { evals.iter().take(f).sum::<f64>() / trace } else { 0.0 };
    let retained: Mat = (0..p).map(|i| (0..f).map(|k| evecs[i][k]).collect()).collect();
    let means_vec: Vec<f64> = means_opt
        .as_ref()
        .map(|m| m.iter().flatten().copied().collect())
        .unwrap_or_else(|| vec![0.0; p]);
    let use_vce = vce_normal && !novce;
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "pca");
    set_str(&mut e_map, "cmdline", &format!("pcamat {rest}"));
    set_str(&mut e_map, "Ctype", if use_cov { "covariance" } else { "correlation" });
    set_str(&mut e_map, "title", "Principal components");
    set_str(&mut e_map, "properties", if use_vce { "b V eigen" } else { "nob noV eigen" });
    set_str(&mut e_map, "predict", "pcapredict");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "f", f as f64);
    set_scalar(&mut e_map, "rho", rho);
    set_scalar(&mut e_map, "trace", trace);
    set_scalar(&mut e_map, "lndet", log_det_pd(&c).unwrap_or(f64::NAN));
    let cond = if evals.last().copied().unwrap_or(0.0).abs() > 0.0 {
        evals[0] / evals[evals.len() - 1]
    } else {
        f64::INFINITY
    };
    set_scalar(&mut e_map, "cond", cond);
    interp.e_results = e_map;
    interp.e_matrices.clear();
    interp.e_matrices.insert("C".to_string(), with_names(to_stata(p, p, &c), &names, &names));
    interp.e_matrices.insert("means".to_string(), with_names(to_stata(1, p, std::slice::from_ref(&means_vec)), &["".to_string()], &names));
    interp.e_matrices.insert("sds".to_string(), with_names(to_stata(1, p, std::slice::from_ref(&sds_raw)), &["".to_string()], &names));
    interp.e_matrices.insert("Ev".to_string(), to_stata(1, p, std::slice::from_ref(&evals)));
    interp.e_matrices.insert("L".to_string(), with_names(to_stata(p, f, &retained), &names, &(0..f).map(|k| format!("Comp{}", k + 1)).collect::<Vec<_>>()));
    if use_vce {
        let (b_vec, v_mat, eqs, cnames) = compute_pca_vce(&evals, &evecs, f, n, &names);
        let mut b_sm = StataMatrix::new(1, b_vec.len(), b_vec);
        b_sm.col_eqs = eqs.clone();
        b_sm.col_names = cnames.clone();
        let mut v_sm = to_stata(v_mat.len(), v_mat.len(), &v_mat);
        v_sm.row_eqs = eqs.clone();
        v_sm.col_eqs = eqs;
        v_sm.row_names = cnames.clone();
        v_sm.col_names = cnames;
        interp.e_matrices.insert("b".to_string(), b_sm);
        interp.e_matrices.insert("V".to_string(), v_sm);
    }
    interp.e_sample = None;
    let fit = PcaFit {
        names: names.clone(),
        means: means_vec,
        sds: sds_raw,
        correlation: !use_cov,
        evals,
        evecs,
        corr_cov: c.clone(),
        f_retained: f,
        rot_l: None,
        rot_t: None,
        rot_ev: None,
        rot_phi: None,
        rot_label: None,
        rot_class: None,
        n_obs: n,
        sample_mask: Vec::new(),
        rho,
        trace,
        vce_normal: use_vce,
    };
    interp.mv_state.last_pca = Some(fit.clone());
    if !quiet {
        if use_vce && !use_cov {
            println!("Note: vce(normal) standard errors assume multivariate normality for a covariance matrix.");
        }
        print_pca_fit(interp, &fit, f, None, blanks, false, false, false, use_vce, true);
    }
    Ok(())
}

pub(super) fn exec_predict_pca(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_pca
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut raw_vars = split_names(&spec);
    while !raw_vars.is_empty() {
        let low = raw_vars[0].to_ascii_lowercase();
        if matches!(low.as_str(), "double" | "float" | "byte" | "int" | "long") {
            raw_vars.remove(0);
        } else {
            break;
        }
    }
    if raw_vars.is_empty() {
        return Err(rc_err(198, "predict requires a new variable name"));
    }
    let mut mode = "score";
    let mut norotated = false;
    let mut center = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "score" || low == "scores" || low == "sc" {
            mode = "score";
        } else if low == "fit" || low == "fitted" {
            mode = "fit";
        } else if low == "residual" || low == "residuals" || low == "res" {
            mode = "residual";
        } else if low == "rstandard" || low == "rstand" {
            mode = "rstandard";
        } else if low == "q" {
            mode = "q";
        } else if low == "norotated" || low == "norot" {
            norotated = true;
        } else if low == "center" || low == "cent" {
            center = true;
        } else if low == "notable" || low.starts_with("format(") {
            // accepted
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    let p = fit.names.len();
    let f = fit.f_retained.min(p);
    let loadings: Mat = if !norotated {
        if let Some(ref rl) = fit.rot_l {
            rl.clone()
        } else {
            (0..p).map(|i| (0..f).map(|k| fit.evecs[i][k]).collect()).collect()
        }
    } else {
        (0..p).map(|i| (0..f).map(|k| fit.evecs[i][k]).collect()).collect()
    };
    let n_ret = loadings.first().map_or(0, Vec::len);
    // Stata exact OLS projection formula: B = L (L' L)^+, P_L = B L' = L (L' L)^+ L'.
    // Exact for both orthogonal and oblique rotations.
    let (ltl_inv, _) = pinv_symmetric(&matmul(&transpose(&loadings), &loadings));
    let b_score = matmul(&loadings, &ltl_inv); // p x n_ret
    let p_l = matmul(&b_score, &transpose(&loadings)); // p x p
    let c_mat = if fit.corr_cov.len() == p { fit.corr_cov.clone() } else { eye(p) };
    let pl_c_pl = matmul(&matmul(&p_l, &c_mat), &p_l);
    let newvars: Vec<String> = if raw_vars.len() == 1 && raw_vars[0].ends_with('*') {
        let prefix = raw_vars[0].trim_end_matches('*');
        let lim = if mode == "score" { n_ret } else if mode == "q" { 1 } else { p };
        (1..=lim).map(|k| format!("{prefix}{k}")).collect()
    } else {
        raw_vars
    };
    let n_out = match mode {
        "q" => 1,
        "score" => newvars.len().min(n_ret),
        _ => newvars.len().min(p),
    };
    let ds = interp
        .dataset
        .as_ref()
        .ok_or_else(|| "no data in memory".to_string())?
        .clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let col_indices: Vec<usize> = fit.names.iter().map(|nm| ds.column_index(nm)).collect::<Result<_, _>>()?;
    let mut out: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; n_out];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut xs = Vec::with_capacity(p);
        let mut ok = true;
        for (j, &c) in col_indices.iter().enumerate() {
            match ds.rows[r][c].as_number() {
                Some(v) => xs.push(if fit.correlation {
                    (v - fit.means[j]) / fit.sds[j].max(1e-30)
                } else if center || mode != "score" {
                    v - fit.means[j]
                } else {
                    v
                }),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            continue;
        }
        // Stata PC scores: A_hat = Z * B where B = L (L'L)^+ (unit-norm unrotated => B = V_f)
        let scores: Vec<f64> = (0..n_ret)
            .map(|k| (0..p).map(|i| xs[i] * b_score[i][k]).sum())
            .collect();
        match mode {
            "score" => {
                for k in 0..n_out {
                    out[k][r] = Cell::Number(scores[k]);
                }
            }
            "fit" => {
                for j in 0..n_out {
                    let zhat: f64 = (0..n_ret).map(|k| scores[k] * loadings[j][k]).sum();
                    let val = if fit.correlation {
                        fit.means[j] + fit.sds[j] * zhat
                    } else {
                        fit.means[j] + zhat
                    };
                    out[j][r] = Cell::Number(val);
                }
            }
            "residual" => {
                for j in 0..n_out {
                    let zhat: f64 = (0..n_ret).map(|k| scores[k] * loadings[j][k]).sum();
                    let raw_res = if fit.correlation {
                        fit.sds[j] * (xs[j] - zhat)
                    } else {
                        xs[j] - zhat
                    };
                    out[j][r] = Cell::Number(raw_res);
                }
            }
            "rstandard" => {
                for j in 0..n_out {
                    let zhat: f64 = (0..n_ret).map(|k| scores[k] * loadings[j][k]).sum();
                    let psi_j = (c_mat[j][j] - pl_c_pl[j][j]).max(1e-12);
                    let raw_res = xs[j] - zhat;
                    out[j][r] = Cell::Number(raw_res / psi_j.sqrt());
                }
            }
            "q" => {
                let mut q_val = 0.0;
                for j in 0..p {
                    let zhat: f64 = (0..n_ret).map(|k| scores[k] * loadings[j][k]).sum();
                    let d = xs[j] - zhat;
                    q_val += d * d;
                }
                out[0][r] = Cell::Number(q_val);
            }
            _ => {}
        }
    }
    for (k, vals) in out.into_iter().enumerate() {
        put_variable(interp, &newvars[k], VariableType::Float, vals)?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Canonical correlation
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct CanonFit {
    pub u_names: Vec<String>,
    pub v_names: Vec<String>,
    pub u_coefs: Mat, // p x r
    pub v_coefs: Mat, // q x r
    pub u_means: Vec<f64>,
    pub v_means: Vec<f64>,
    pub u_sds: Vec<f64>,
    pub v_sds: Vec<f64>,
    pub cancorr: Vec<f64>,
    pub n_obs: usize,
    pub sample_mask: Vec<bool>,
    pub cond: Vec<Vec<f64>>,
    pub u_loadings: Mat,
    pub v_loadings: Mat,
}

pub(super) fn exec_canon_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let mut stdcoef = false;
    let mut notests = false;
    let mut _noconstant = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "stdcoef" || low == "std" {
            stdcoef = true;
        } else if low == "notests" || low == "notest" {
            notests = true;
        } else if low == "noconstant" || low == "noc" {
            _noconstant = true;
        } else if low == "corr"
            || low == "notable"
            || low == "noheader"
            || low == "vsquish"
            || low == "nofvlabel"
            || low == "baselevels"
            || low == "noci"
            || low == "nopvalues"
        {
            // accepted
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "lev"]) {
            let _ = inner;
        } else {
            return Err(format!("canon option is not implemented: {opt}"));
        }
    }
    if main.trim().is_empty() {
        let fit = interp
            .mv_state
            .last_canon
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if !quiet {
            print_canon_report(
                &fit.u_names,
                &fit.v_names,
                &fit.u_coefs,
                &fit.v_coefs,
                &fit.u_sds,
                &fit.v_sds,
                &fit.cancorr,
                fit.n_obs,
                stdcoef,
                notests,
            );
        }
        return Ok(());
    }
    let (main_no_w, weight_clause) = split_weight_clause(main)?;
    let (spec, qualifiers) = split_qualifiers(&main_no_w)?;
    let find_eq = |s: &str| -> Option<(usize, usize)> {
        let mut depth = 0i32;
        for (i, ch) in s.char_indices() {
            match ch {
                '(' => depth += 1,
                ')' => depth -= 1,
                '=' if depth == 0 => return Some((i, i + 1)),
                _ => {}
            }
        }
        None
    };
    // canon (u vars) (v vars): locate two parenthesized groups.
    let mut groups: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in spec.chars() {
        if ch == '(' {
            depth += 1;
            if depth == 1 {
                cur.clear();
            } else {
                cur.push(ch);
            }
        } else if ch == ')' {
            depth -= 1;
            if depth == 0 {
                groups.push(cur.clone());
            } else {
                cur.push(ch);
            }
        } else if depth > 0 {
            cur.push(ch);
        }
    }
    let _ = find_eq;
    if groups.len() != 2 {
        return Err(format!("canon requires '(varlist1) (varlist2)' syntax, got {spec}"));
    }
    let (u_names, _u_rows_unused, _used_u, _) = complete_matrix(interp, &groups[0], &qualifiers)?;
    let (v_names, _v_rows_unsel, _, _) = complete_matrix(interp, &groups[1], &qualifiers)?;
    // Extract both sets on the combined complete rows.
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let w_info = eval_mv_weights(&ds, weight_clause.as_ref())?;
    let u_cols = expand_varlist_columns(&ds, &groups[0])?;
    let v_cols = expand_varlist_columns(&ds, &groups[1])?;
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let mut rows_u = Vec::new();
    let mut rows_v = Vec::new();
    let mut ws_used = Vec::new();
    let mut used_all = vec![false; ds.row_count()];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut u = Vec::with_capacity(u_cols.len());
        let mut v = Vec::with_capacity(v_cols.len());
        let mut ok = true;
        for &c in &u_cols {
            match ds.rows[r][c].as_number() {
                Some(x) => u.push(x),
                None => {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            for &c in &v_cols {
                match ds.rows[r][c].as_number() {
                    Some(x) => v.push(x),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            if let Some((ref ws, _)) = w_info {
                let w = ws[r];
                if !w.is_finite() || w <= 0.0 {
                    continue;
                }
                ws_used.push(w);
            }
            rows_u.push(u);
            rows_v.push(v);
            used_all[r] = true;
        }
    }
    let w_slice = w_info.as_ref().map(|(_, is_fw)| (ws_used.as_slice(), *is_fw));
    let (means_u, sds_u, cov_u, _corr_u, n) = weighted_sample_cov_corr(&rows_u, w_slice);
    let (means_v, sds_v, cov_v, _corr_v, _nv) = weighted_sample_cov_corr(&rows_v, w_slice);
    let p = rows_u.first().map_or(0, Vec::len);
    let q = rows_v.first().map_or(0, Vec::len);
    if n <= p + q {
        return Err(rc_err(2001, "insufficient observations"));
    }
    // Cross covariance U'V (weighted if weights provided)
    let mut cov_uv = zeros(p, q);
    let (eff_w_uv, denom_uv): (Vec<f64>, f64) = match w_slice {
        None => (vec![1.0; rows_u.len()], (rows_u.len() - 1).max(1) as f64),
        Some((ws, true)) => {
            let sw: f64 = ws.iter().sum();
            (ws.to_vec(), (sw - 1.0).max(1.0))
        }
        Some((ws, false)) => {
            let sw: f64 = ws.iter().sum::<f64>().max(1e-30);
            let n_o = rows_u.len();
            (ws.iter().map(|&w| w * n_o as f64 / sw).collect(), (n_o - 1).max(1) as f64)
        }
    };
    for r in 0..rows_u.len() {
        let w = eff_w_uv[r];
        for i in 0..p {
            let du = rows_u[r][i] - means_u[i];
            for j in 0..q {
                cov_uv[i][j] += w * du * (rows_v[r][j] - means_v[j]);
            }
        }
    }
    for i in 0..p {
        for j in 0..q {
            cov_uv[i][j] /= denom_uv;
        }
    }
    // Correlations of the two variable sets and the cross-correlation matrix.
    let ruu = covariance_to_corr(&cov_u);
    let rvv = covariance_to_corr(&cov_v);
    let sds_cross: Vec<f64> = (0..p).map(|i| cov_u[i][i].max(0.0).sqrt()).collect();
    let sds_cross_v: Vec<f64> = (0..q).map(|j| cov_v[j][j].max(0.0).sqrt()).collect();
    let mut ruv = zeros(p, q);
    for i in 0..p {
        for j in 0..q {
            ruv[i][j] = cov_uv[i][j] / (sds_cross[i] * sds_cross_v[j]).max(1e-30);
        }
    }
    // Whiten by the full correlation matrices via Cholesky factors.
    let l_u = cholesky(&ruu).unwrap_or_else(|| eye(p));
    let l_v = cholesky(&rvv).unwrap_or_else(|| eye(q));
    let mut inv_l_u = zeros(p, p);
    for j in 0..p {
        let mut e = vec![0.0; p];
        e[j] = 1.0;
        let col = solve_lower(&l_u, &e);
        for i in 0..p {
            inv_l_u[i][j] = col[i];
        }
    }
    let mut inv_l_v = zeros(q, q);
    for j in 0..q {
        let mut e = vec![0.0; q];
        e[j] = 1.0;
        let col = solve_lower(&l_v, &e);
        for i in 0..q {
            inv_l_v[i][j] = col[i];
        }
    }
    let inv_l_v_t = transpose(&inv_l_v);
    let z = matmul(&matmul(&inv_l_u, &ruv), &inv_l_v_t); // p x q whitened cross-correlation
    let z_t = transpose(&z);
    let rr = matmul(&z, &z_t); // p x p
    let (evals, mut left) = eigen_symmetric(&rr);
    canonicalize_eigenvectors(&mut left);
    let r = p.min(q);
    let mut cancorr = vec![0.0; r];
    let mut u_coefs = zeros(p, r);
    let mut v_coefs = zeros(q, r);
    let mut std_u = zeros(p, r);
    let mut std_v = zeros(q, r);
    let mut v_std_mat = zeros(q, r);
    for k in 0..r {
        let lam = evals.get(k).copied().unwrap_or(0.0).max(0.0);
        cancorr[k] = lam.sqrt().min(1.0);
        let left_vec: Vec<f64> = (0..p).map(|i| left[i][k]).collect();
        let right_raw = matvec(&z_t, &left_vec); // q, = sigma * right
        let sigma = cancorr[k].max(1e-12);
        let right_vec: Vec<f64> = right_raw.iter().map(|&v| v / sigma).collect();
        // standardized coefficients: solve L^T a_std = left_vec
        let mut a_std = solve_upper(&transpose(&l_u), &left_vec);
        let mut b_std = solve_upper(&transpose(&l_v), &right_vec);
        if a_std.first().copied().unwrap_or(0.0) < 0.0 {
            for v in a_std.iter_mut() { *v = -*v; }
            for v in b_std.iter_mut() { *v = -*v; }
        }
        for i in 0..p {
            std_u[i][k] = a_std[i];
            u_coefs[i][k] = a_std[i] / sds_u[i].max(1e-30);
        }
        for j in 0..q {
            std_v[j][k] = b_std[j];
            v_std_mat[j][k] = b_std[j];
            v_coefs[j][k] = b_std[j] / sds_v[j].max(1e-30);
        }
    }
    // Canonical loadings: correlations between standardized original variables and variates.
    let u_load = matmul(&ruu, &std_u);
    let v_load = matmul(&rvv, &v_std_mat);
    let cross12 = matmul(&ruv, &v_std_mat);
    let cross21 = matmul(&transpose(&ruv), &std_u);
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "canon");
    set_str(&mut e_map, "cmdline", &format!("canon {rest}"));
    set_str(&mut e_map, "predict", "canon_p");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "rank", r as f64);
    set_scalar(&mut e_map, "df_r", (n - p - q) as f64);
    interp.e_results = e_map;
    interp.e_matrices.clear();
    let rnames: Vec<String> = (0..r).map(|k| format!("{}", k + 1)).collect();
    interp.e_matrices.insert("cancorr".to_string(), with_names(to_stata(1, r, std::slice::from_ref(&cancorr)), &["cancorr".to_string()], &rnames));
    interp.e_matrices.insert("u".to_string(), with_names(to_stata(r, p, &transpose(&u_coefs)), &(0..r).map(|k| format!("u{}", k + 1)).collect::<Vec<_>>(), &u_names));
    interp.e_matrices.insert("v".to_string(), with_names(to_stata(r, q, &transpose(&v_coefs)), &(0..r).map(|k| format!("v{}", k + 1)).collect::<Vec<_>>(), &v_names));
    interp.e_matrices.insert("canload11".to_string(), with_names(to_stata(p, r, &u_load), &u_names, &rnames));
    interp.e_matrices.insert("canload22".to_string(), with_names(to_stata(q, r, &v_load), &v_names, &rnames));
    interp.e_matrices.insert("canload12".to_string(), with_names(to_stata(p, r, &cross12), &u_names, &rnames));
    interp.e_matrices.insert("canload21".to_string(), with_names(to_stata(q, r, &cross21), &v_names, &rnames));
    interp.e_matrices.insert("rawcoef_var1".to_string(), with_names(to_stata(p, r, &u_coefs), &u_names, &rnames));
    interp.e_matrices.insert("rawcoef_var2".to_string(), with_names(to_stata(q, r, &v_coefs), &v_names, &rnames));
    interp.e_matrices.insert("stdcoef_var1".to_string(), with_names(to_stata(p, r, &std_u), &u_names, &rnames));
    interp.e_matrices.insert("stdcoef_var2".to_string(), with_names(to_stata(q, r, &std_v), &v_names, &rnames));
    let mut bvec = Vec::new();
    let mut bnames = Vec::new();
    for k in 0..r {
        for i in 0..p {
            bvec.push(u_coefs[i][k]);
            bnames.push(format!("u{}:{}", k + 1, u_names[i]));
        }
        for j in 0..q {
            bvec.push(v_coefs[j][k]);
            bnames.push(format!("v{}:{}", k + 1, v_names[j]));
        }
    }
    interp.e_matrices.insert("b".to_string(), with_names(to_stata(1, bvec.len(), &[bvec]), &["".to_string()], &bnames));
    // Conditional correlations of original variables with other side's variates.
    let mut cond = zeros(p + q, r);
    for k in 0..r {
        for i in 0..p {
            cond[i][k] = u_load[i][k];
        }
        for j in 0..q {
            cond[p + j][k] = v_load[j][k];
        }
    }
    interp.e_sample = Some(used_all.clone());
    interp.mv_state.last_canon = Some(CanonFit {
        u_names: u_names.clone(),
        v_names: v_names.clone(),
        u_coefs: u_coefs.clone(),
        v_coefs: v_coefs.clone(),
        u_means: means_u.clone(),
        v_means: means_v.clone(),
        u_sds: sds_u.clone(),
        v_sds: sds_v.clone(),
        cancorr: cancorr.clone(),
        n_obs: n,
        sample_mask: used_all.clone(),
        cond,
        u_loadings: u_load.clone(),
        v_loadings: v_load.clone(),
    });
    if !quiet {
        print_canon_report(&u_names, &v_names, &u_coefs, &v_coefs, &sds_u, &sds_v, &cancorr, n, stdcoef, notests);
    }
    Ok(())
}

pub(super) fn print_canon_report(
    u_names: &[String],
    v_names: &[String],
    u_coefs: &Mat,
    v_coefs: &Mat,
    sds_u: &[f64],
    sds_v: &[f64],
    cancorr: &[f64],
    n: usize,
    stdcoef: bool,
    notests: bool,
) {
    use crate::regression::f_sf;
    let p = u_names.len();
    let q = v_names.len();
    let r = cancorr.len();
    println!("Canonical correlation analysis                           Number of obs = {:>8}", n);
    let kind = if stdcoef { "Standardized" } else { "Raw" };
    if stdcoef {
        let mut mu = zeros(p, r);
        for i in 0..p { for k in 0..r { mu[i][k] = u_coefs[i][k] * sds_u[i]; } }
        println!("{kind} coefficients for the first variable set");
        print_canon_matrix(u_names, &mu);
        let mut mv = zeros(q, r);
        for j in 0..q { for k in 0..r { mv[j][k] = v_coefs[j][k] * sds_v[j]; } }
        println!();
        println!("{kind} coefficients for the second variable set");
        print_canon_matrix(v_names, &mv);
    } else {
        println!("{kind} coefficients for the first variable set");
        print_canon_matrix(u_names, u_coefs);
        println!();
        println!("{kind} coefficients for the second variable set");
        print_canon_matrix(v_names, v_coefs);
    }
    println!();
    println!("Canonical correlations:");
    print!("  ");
    for c in cancorr { print!("{:.4} ", c); }
    println!();
    if !notests {
        let mut wilks = 1.0;
        let mut pillai = 0.0;
        let mut hotelling = 0.0;
        let mut roy = 0.0f64;
        let mut lambdas = Vec::new();
        for &c in cancorr {
            let r2 = c * c;
            wilks *= 1.0 - r2;
            pillai += r2;
            let th = r2 / (1.0 - r2).max(1e-30);
            hotelling += th;
            roy = roy.max(th);
            lambdas.push(th);
        }
        let pv = p as f64;
        let qh = q as f64;
        let s = pv.min(qh);
        let m = ((qh - pv).abs() - 1.0) / 2.0;
        let df_e = (n as f64 - 1.0 - qh).max(1.0);
        let nn = (df_e - pv - 1.0) / 2.0;
        let t = {
            let num = pv * pv * qh * qh - 4.0;
            let den = pv * pv + qh * qh - 5.0;
            if num == 0.0 || den == 0.0 { 1.0 } else { (num / den).max(0.0).sqrt() }
        };
        let w = n as f64 - 1.0 - (pv + qh + 1.0) / 2.0;
        let df1_w = pv * qh;
        let df2_w = w * t + 1.0 - pv * qh / 2.0;
        let f_w = ((1.0 - wilks.powf(1.0 / t)) * df2_w) / (wilks.powf(1.0 / t) * df1_w);
        let df1_p = s * (2.0 * m + s + 1.0);
        let df2_p = s * (2.0 * nn + s + 1.0);
        let f_p = ((2.0 * nn + s + 1.0) * pillai) / ((2.0 * m + s + 1.0) * (s - pillai));
        let df1_l = s * (2.0 * m + s + 1.0);
        let df2_l = 2.0 * s * nn + 2.0;
        let f_l = 2.0 * (s * nn + 1.0) * hotelling / (s * s * (2.0 * m + s + 1.0));
        let df1_r = pv.max(qh);
        let df2_r = (n as f64 - df1_r - 1.0).max(1.0);
        let f_r = roy * df2_r / df1_r;
        let kind_w = if pv == 1.0 || qh == 1.0 || pv == 2.0 || qh == 2.0 { "e" } else { "a" };
        println!();
        println!("Tests of significance of all canonical correlations");
        println!("                     Statistic        df1       df2             F      Prob>F");
        let rows: [(&str, f64, f64, f64, f64, &str); 4] = [
            ("Wilks' lambda", wilks, df1_w, df2_w, f_w, kind_w),
            ("Pillai's trace", pillai, df1_p, df2_p, f_p, if s == 1.0 { "e" } else { "a" }),
            ("Lawley-Hotelling trace", hotelling, df1_l, df2_l, f_l, if s == 1.0 { "e" } else { "a" }),
            ("Roy's largest root", roy, df1_r, df2_r, f_r, "u"),
        ];
        for (nm, st, d1, d2, f, tag) in rows {
            let pv = if f.is_finite() && f > 0.0 { f_sf(f, d1, d2) } else { 1.0 };
            println!("{:>26} {:>12} {:>10} {:>9} {:>12.4} {:>11.4} {}", nm, fmt_stat(st), fmt_df(d1), fmt_df(d2), f, pv, tag);
        }
        println!();
        println!("                      e = exact, a = approximate, u = upper bound on F");
    }
}

fn fmt_stat(x: f64) -> String {
    let s = format!("{:.7}", x);
    let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
    if s.starts_with("0.") { s.trim_start_matches('0').to_string() } else { s }
}
fn fmt_df(x: f64) -> String {
    if (x - x.round()).abs() < 1e-9 { format!("{}", x.round() as i64) } else { format!("{:.3}", x) }
}

fn print_canon_matrix(names: &[String], m: &Mat) {
    let r = names.len();
    if r == 0 { return; }
    let c = m[0].len();
    print!("{:>20}", "");
    for j in 0..c { print!("{:>12}", j + 1); }
    println!();
    println!();
    for i in 0..r {
        print!("{:>20}", names[i]);
        for j in 0..c { print!("{:>12.4}", m[i][j]); }
        println!();
    }
}

pub(super) fn exec_predict_canon(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_canon
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    // allow `predict physical, u corr(1)` and `predict u physical` order variants
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut newvars = split_names(&spec);
    let mut score_type = "u";
    let mut corr_k: Option<usize> = None;
    let (u_names, u_means, v_names, v_means) = (&fit.u_names, &fit.u_means, &fit.v_names, &fit.v_means);
    let _ = (u_names, u_means, v_names, v_means);
    let mut is_std_se = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "u" {
            score_type = "u";
        } else if low == "v" {
            score_type = "v";
        } else if low == "stdu" {
            score_type = "u";
            is_std_se = true;
        } else if low == "stdv" {
            score_type = "v";
            is_std_se = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["correlation", "corr", "cor", "c"]) {
            corr_k = inner.trim().parse::<usize>().ok();
        } else if low == "corr" || low == "correlation" {
            corr_k = Some(1);
        } else if low == "std" {
            is_std_se = true;
        } else if let Ok(n) = low.parse::<usize>() {
            corr_k = Some(n);
        } else {
            return Err(format!("predict after canon: option not implemented: {opt}"));
        }
    }
    // Some Stata syntax writes `predict u newvar`; handle pre-option statistic token in spec.
    if newvars.len() == 2 && matches!(newvars[0].as_str(), "u" | "v") {
        score_type = if newvars[0] == "u" { "u" } else { "v" };
        newvars.remove(0);
    }
    if newvars.is_empty() {
        return Err(rc_err(198, "predict requires a new variable name"));
    }
    let (names, coefs, means) = if score_type == "u" {
        (&fit.u_names, &fit.u_coefs, &fit.u_means)
    } else {
        (&fit.v_names, &fit.v_coefs, &fit.v_means)
    };
    let nfac = coefs.first().map_or(0, Vec::len);
    let k = corr_k.map(|v| v.saturating_sub(1)).unwrap_or(0).min(nfac.saturating_sub(1));
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let mut cols = Vec::new();
    for nm in names {
        cols.push(ds.column_index(nm)?);
    }
    let n_obs = fit.n_obs.max(1) as f64;
    let p_vars = cols.len();
    let mut vals = vec![Cell::Missing; ds.row_count()];
    if is_std_se {
        // Leverage-based standard error of the canonical variate score: sqrt(h_i / n)
        let mut x_est = Vec::with_capacity(fit.n_obs);
        for (r, &in_s) in fit.sample_mask.iter().enumerate() {
            if !in_s { continue; }
            let mut row = Vec::with_capacity(p_vars);
            for (i, &c) in cols.iter().enumerate() {
                row.push(ds.rows[r][c].as_number().unwrap_or(means[i]) - means[i]);
            }
            x_est.push(row);
        }
        let xtx = matmul(&transpose(&x_est), &x_est);
        let xtx_inv = inverse(&xtx).unwrap_or_else(|_| eye(p_vars));
        for r in 0..ds.row_count() {
            if !mask[r] { continue; }
            let mut d = Vec::with_capacity(p_vars);
            let mut ok = true;
            for (i, &c) in cols.iter().enumerate() {
                match ds.rows[r][c].as_number() {
                    Some(v) => d.push(v - means[i]),
                    None => { ok = false; break; }
                }
            }
            if ok {
                let h: f64 = d.iter().zip(&matvec(&xtx_inv, &d)).map(|(a, b)| a * b).sum();
                vals[r] = Cell::Number(((1.0 / n_obs) + h.max(0.0)).sqrt());
            }
        }
    } else {
        for r in 0..ds.row_count() {
            if !mask[r] {
                continue;
            }
            let mut s = 0.0;
            let mut ok = true;
            for (i, &c) in cols.iter().enumerate() {
                match ds.rows[r][c].as_number() {
                    Some(v) => s += (v - means[i]) * coefs[i][k],
                    None => { ok = false; break; }
                }
            }
            if ok {
                vals[r] = Cell::Number(s);
            }
        }
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
    ds.add_variable(newvars[0].clone(), VariableType::Float, vals)?;
    Ok(())
}

// ---------------------------------------------------------------------------
// MANOVA
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct ManovaFit {
    pub dep_names: Vec<String>,
    pub term_names: Vec<String>,
    pub term_cols: Vec<Vec<usize>>,
    #[serde(default)]
    pub term_eff_cols: Vec<Vec<usize>>,
    #[serde(default)]
    pub term_type3_l: Vec<Mat>,
    #[serde(with = "super::mv_cmds::opt_usize_vec_serde")]
    pub term_error_idx: Vec<Option<usize>>,
    pub b: Mat,
    pub param_names: Vec<String>,
    pub vcov: Mat,
    pub xpxinv: Mat,
    #[serde(default)]
    pub xtx_full: Mat,
    pub over_param_names: Vec<String>,
    pub b_over: Mat,
    pub xpxinv_over: Mat,
    #[serde(default)]
    pub xtx_over: Mat,
    #[serde(default)]
    pub b_eff: Mat,
    #[serde(default)]
    pub xpxinv_eff: Mat,
    pub e: Mat,
    pub h_model: Mat,
    pub h_terms: Vec<Mat>,
    pub eigvals_model: Vec<f64>,
    pub stats_terms: Vec<Vec<QuartetStat>>,
    pub stats_model: Vec<QuartetStat>,
    pub n_obs: usize,
    pub df_r: usize,
    pub df_terms: Vec<usize>,
    pub noconstant: bool,
    pub sample_mask: Vec<bool>,
    pub resid: Mat,
    pub y: Mat,
}

/// Rank-revealing symmetric Moore-Penrose pseudoinverse via eigendecomposition.
/// Returns `(pinv, rank)`.
pub(super) fn pinv_symmetric(a: &Mat) -> (Mat, usize) {
    let n = a.len();
    if n == 0 {
        return (Vec::new(), 0);
    }
    let (evals, evecs) = eigen_symmetric(a);
    let max_ev = evals.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let tol = 1e-10 * max_ev.max(1.0);
    let mut out = zeros(n, n);
    let mut rank = 0usize;
    for (k, &ev) in evals.iter().enumerate() {
        if ev > tol {
            rank += 1;
            let inv_ev = 1.0 / ev;
            for i in 0..n {
                for j in 0..n {
                    out[i][j] += inv_ev * evecs[i][k] * evecs[j][k];
                }
            }
        }
    }
    (out, rank)
}

/// Base-level dummy indicator coding matching Stata `regress`/`anova`/`mvreg`.
/// Returns `(columns, level_labels)` with the lowest level omitted as the reference base,
/// except when `keep_single` is true (used with `noconstant` for single-level factors).
fn dummy_coding_columns(
    ds: &Dataset,
    var_col: usize,
    est_rows: &[usize],
    vname: &str,
    keep_single: bool,
) -> (Vec<Vec<f64>>, Vec<String>) {
    let mut levels: Vec<f64> = Vec::new();
    for &r in est_rows {
        if let Some(v) = ds.rows[r][var_col].as_number() {
            if !levels.contains(&v) {
                levels.push(v);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    if levels.is_empty() || (levels.len() == 1 && !keep_single) {
        return (Vec::new(), Vec::new());
    }
    let skip_n = usize::from(levels.len() > 1);
    let mut cols = Vec::with_capacity(levels.len() - skip_n);
    let mut labels = Vec::with_capacity(levels.len() - skip_n);
    for &lvl in levels.iter().skip(skip_n) {
        let mut vals = vec![0.0; est_rows.len()];
        for (ri, &r) in est_rows.iter().enumerate() {
            if ds.rows[r][var_col].as_number() == Some(lvl) {
                vals[ri] = 1.0;
            }
        }
        cols.push(vals);
        labels.push(format!("{}.{}", fmt_level(lvl), vname));
    }
    (cols, labels)
}

/// Sum-to-zero effect coding for Type III marginal main effects & interactions:
/// emits `L - 1` columns `1_{x=lvl_k} - 1_{x=lvl_0}` (or a single 1s column when `keep_single && L == 1`).
fn effect_coding_columns(
    ds: &Dataset,
    var_col: usize,
    est_rows: &[usize],
    vname: &str,
    keep_single: bool,
) -> (Vec<Vec<f64>>, Vec<String>) {
    let mut levels: Vec<f64> = Vec::new();
    for &r in est_rows {
        if let Some(v) = ds.rows[r][var_col].as_number() {
            if !levels.contains(&v) {
                levels.push(v);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    if levels.is_empty() || (levels.len() == 1 && !keep_single) {
        return (Vec::new(), Vec::new());
    }
    if levels.len() == 1 {
        return (vec![vec![1.0; est_rows.len()]], vec![format!("{}.{}", fmt_level(levels[0]), vname)]);
    }
    let base_lvl = levels[0];
    let mut cols = Vec::with_capacity(levels.len() - 1);
    let mut labels = Vec::with_capacity(levels.len() - 1);
    for &lvl in levels.iter().skip(1) {
        let mut vals = vec![0.0; est_rows.len()];
        for (ri, &r) in est_rows.iter().enumerate() {
            match ds.rows[r][var_col].as_number() {
                Some(v) if v == lvl => vals[ri] = 1.0,
                Some(v) if v == base_lvl => vals[ri] = -1.0,
                _ => {}
            }
        }
        cols.push(vals);
        labels.push(format!("{}.{}", fmt_level(lvl), vname));
    }
    (cols, labels)
}

/// Full overparameterized indicator coding keeping ALL observed sorted levels,
/// matching Stata's `manovatest, showorder` / `test()` column layout.
fn all_level_coding_columns(
    ds: &Dataset,
    var_col: usize,
    est_rows: &[usize],
    vname: &str,
) -> (Vec<Vec<f64>>, Vec<String>) {
    let mut levels: Vec<f64> = Vec::new();
    for &r in est_rows {
        if let Some(v) = ds.rows[r][var_col].as_number() {
            if !levels.contains(&v) {
                levels.push(v);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    let mut cols = Vec::with_capacity(levels.len());
    let mut labels = Vec::with_capacity(levels.len());
    for &lvl in &levels {
        let mut vals = vec![0.0; est_rows.len()];
        for (ri, &r) in est_rows.iter().enumerate() {
            if ds.rows[r][var_col].as_number() == Some(lvl) {
                vals[ri] = 1.0;
            }
        }
        cols.push(vals);
        labels.push(format!("{}.{}", fmt_level(lvl), vname));
    }
    (cols, labels)
}

/// Nested indicator coding for `b|a1|a2...` (distinct observed parent tuples).
/// When `keep_all` is false, omits the first observed level of `b` within each parent tuple;
/// when `keep_all` is true, keeps all observed levels for the overparameterized design matrix.
fn nested_coding_columns_inner(
    ds: &Dataset,
    b_col: usize,
    parent_cols: &[usize],
    est_rows: &[usize],
    b_name: &str,
    parent_names: &[String],
    keep_all: bool,
) -> (Vec<Vec<f64>>, Vec<String>) {
    let mut parent_tuples: Vec<Vec<f64>> = Vec::new();
    for &r in est_rows {
        let mut tup = Vec::with_capacity(parent_cols.len());
        let mut ok = true;
        for &pc in parent_cols {
            if let Some(v) = ds.rows[r][pc].as_number() {
                tup.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if ok && !parent_tuples.contains(&tup) {
            parent_tuples.push(tup);
        }
    }
    parent_tuples.sort_by(|x, y| {
        for (a, b) in x.iter().zip(y) {
            let ord = a.total_cmp(b);
            if ord != std::cmp::Ordering::Equal {
                return ord;
            }
        }
        std::cmp::Ordering::Equal
    });
    let mut cols = Vec::new();
    let mut labels = Vec::new();
    for ptup in &parent_tuples {
        let mut b_levels: Vec<f64> = Vec::new();
        for &r in est_rows {
            let matches_parent = parent_cols
                .iter()
                .zip(ptup)
                .all(|(&pc, &pv)| ds.rows[r][pc].as_number() == Some(pv));
            if matches_parent {
                if let Some(bv) = ds.rows[r][b_col].as_number() {
                    if !b_levels.contains(&bv) {
                        b_levels.push(bv);
                    }
                }
            }
        }
        b_levels.sort_by(|x, y| x.total_cmp(y));
        let skip_n = usize::from(!keep_all);
        for &bl in b_levels.iter().skip(skip_n) {
            let mut vals = vec![0.0; est_rows.len()];
            for (ri, &r) in est_rows.iter().enumerate() {
                let matches_parent = parent_cols
                    .iter()
                    .zip(ptup)
                    .all(|(&pc, &pv)| ds.rows[r][pc].as_number() == Some(pv));
                if matches_parent && ds.rows[r][b_col].as_number() == Some(bl) {
                    vals[ri] = 1.0;
                }
            }
            cols.push(vals);
            let mut parts = vec![format!("{}.{}", fmt_level(bl), b_name)];
            for (pv, pn) in ptup.iter().zip(parent_names) {
                parts.push(format!("{}.{}", fmt_level(*pv), pn));
            }
            labels.push(parts.join("#"));
        }
    }
    (cols, labels)
}

fn nested_coding_columns(
    ds: &Dataset,
    b_col: usize,
    parent_cols: &[usize],
    est_rows: &[usize],
    b_name: &str,
    parent_names: &[String],
) -> (Vec<Vec<f64>>, Vec<String>) {
    nested_coding_columns_inner(ds, b_col, parent_cols, est_rows, b_name, parent_names, false)
}

fn nested_all_level_coding_columns(
    ds: &Dataset,
    b_col: usize,
    parent_cols: &[usize],
    est_rows: &[usize],
    b_name: &str,
    parent_names: &[String],
) -> (Vec<Vec<f64>>, Vec<String>) {
    nested_coding_columns_inner(ds, b_col, parent_cols, est_rows, b_name, parent_names, true)
}

fn nested_effect_coding_columns(
    ds: &Dataset,
    b_col: usize,
    parent_cols: &[usize],
    est_rows: &[usize],
    b_name: &str,
    parent_names: &[String],
) -> (Vec<Vec<f64>>, Vec<String>) {
    let mut parent_tuples: Vec<Vec<f64>> = Vec::new();
    for &r in est_rows {
        let mut tup = Vec::with_capacity(parent_cols.len());
        let mut ok = true;
        for &pc in parent_cols {
            if let Some(v) = ds.rows[r][pc].as_number() {
                tup.push(v);
            } else {
                ok = false;
                break;
            }
        }
        if ok && !parent_tuples.contains(&tup) {
            parent_tuples.push(tup);
        }
    }
    parent_tuples.sort_by(|x, y| {
        for (a, b) in x.iter().zip(y) {
            let ord = a.total_cmp(b);
            if ord != std::cmp::Ordering::Equal {
                return ord;
            }
        }
        std::cmp::Ordering::Equal
    });
    let mut cols = Vec::new();
    let mut labels = Vec::new();
    for ptup in &parent_tuples {
        let mut b_levels: Vec<f64> = Vec::new();
        for &r in est_rows {
            let matches_parent = parent_cols
                .iter()
                .zip(ptup)
                .all(|(&pc, &pv)| ds.rows[r][pc].as_number() == Some(pv));
            if matches_parent {
                if let Some(bv) = ds.rows[r][b_col].as_number() {
                    if !b_levels.contains(&bv) {
                        b_levels.push(bv);
                    }
                }
            }
        }
        b_levels.sort_by(|x, y| x.total_cmp(y));
        if b_levels.len() <= 1 {
            continue;
        }
        let base_bl = b_levels[0];
        for &bl in b_levels.iter().skip(1) {
            let mut vals = vec![0.0; est_rows.len()];
            for (ri, &r) in est_rows.iter().enumerate() {
                let matches_parent = parent_cols
                    .iter()
                    .zip(ptup)
                    .all(|(&pc, &pv)| ds.rows[r][pc].as_number() == Some(pv));
                if matches_parent {
                    match ds.rows[r][b_col].as_number() {
                        Some(v) if v == bl => vals[ri] = 1.0,
                        Some(v) if v == base_bl => vals[ri] = -1.0,
                        _ => {}
                    }
                }
            }
            cols.push(vals);
            let mut parts = vec![format!("{}.{}", fmt_level(bl), b_name)];
            for (pv, pn) in ptup.iter().zip(parent_names) {
                parts.push(format!("{}.{}", fmt_level(*pv), pn));
            }
            labels.push(parts.join("#"));
        }
    }
    (cols, labels)
}

fn base_term_variables(token: &str) -> Vec<(String, bool)> {
    token
        .split('#')
        .map(|part| {
            let p = part.trim();
            if let Some(rest) = p.strip_prefix("c.").or_else(|| p.strip_prefix("C.")) {
                (rest.to_string(), true)
            } else if let Some(rest) = p.strip_prefix("i.").or_else(|| p.strip_prefix("I.")) {
                (rest.to_string(), false)
            } else {
                if let Some((_, rest)) = p.split_once('.') {
                    if rest.chars().all(|c| c.is_alphanumeric() || c == '_') && !rest.is_empty() {
                        let pref = p.split('.').next().unwrap_or("").to_ascii_lowercase();
                        if pref.chars().all(|c| c.is_ascii_digit() || c == 'b' || c == 'o' || c == 'n') {
                            return (rest.to_string(), false);
                        }
                    }
                }
                (p.to_string(), false)
            }
        })
        .collect()
}

fn expand_manova_rhs_tokens(rhs_tokens: &[String]) -> Vec<String> {
    let mut out = Vec::new();
    for tok in rhs_tokens {
        if tok == "/" {
            out.push(tok.clone());
            continue;
        }
        if tok.contains("##") {
            let parts: Vec<String> = tok.split("##").map(|s| s.trim().to_string()).collect();
            let mut terms: Vec<String> = Vec::new();
            for p in parts {
                let prev = terms.clone();
                terms.push(p.clone());
                for t in prev {
                    terms.push(format!("{t}#{p}"));
                }
            }
            out.extend(terms);
        } else {
            out.push(tok.clone());
        }
    }
    out
}

struct ManovaRhsParsed {
    term_names: Vec<String>,
    term_columns: Vec<Vec<Vec<f64>>>,
    term_labels: Vec<Vec<String>>,
    term_over_columns: Vec<Vec<Vec<f64>>>,
    term_over_labels: Vec<Vec<String>>,
    term_eff_columns: Vec<Vec<Vec<f64>>>,
    term_error_idx: Vec<Option<usize>>,
}

/// Build Cartesian product columns for an interaction child `a#b|parents`.
/// `mode`: 0 = dummy coding, 1 = all-level overparameterized, 2 = sum-to-zero effect coding.
fn interaction_child_coding(
    ds: &Dataset,
    c_names: &[String],
    p_cols: &[usize],
    p_names: &[String],
    est_rows: &[usize],
    mode: u8,
) -> Result<(Vec<Vec<f64>>, Vec<String>), String> {
    let mut parent_tuples: Vec<Vec<f64>> = Vec::new();
    for &r in est_rows {
        let mut tup = Vec::with_capacity(p_cols.len());
        if p_cols.iter().all(|&pc| {
            if let Some(v) = ds.rows[r][pc].as_number() {
                tup.push(v);
                true
            } else {
                false
            }
        }) && !parent_tuples.contains(&tup)
        {
            parent_tuples.push(tup);
        }
    }
    let mut cols = Vec::new();
    let mut lbls = Vec::new();
    for ptup in &parent_tuples {
        let sub_rows: Vec<usize> = est_rows
            .iter()
            .copied()
            .filter(|&r| {
                p_cols
                    .iter()
                    .zip(ptup)
                    .all(|(&pc, &pv)| ds.rows[r][pc].as_number() == Some(pv))
            })
            .collect();
        let mut sub_cols: Vec<Vec<f64>> = vec![vec![1.0; est_rows.len()]];
        let mut sub_lbls: Vec<String> = vec![String::new()];
        for cn in c_names {
            let c_col = ds.column_index(cn)?;
            let (dc, dl) = match mode {
                1 => all_level_coding_columns(ds, c_col, &sub_rows, cn),
                2 => effect_coding_columns(ds, c_col, &sub_rows, cn, false),
                _ => dummy_coding_columns(ds, c_col, &sub_rows, cn, false),
            };
            if dc.is_empty() {
                sub_cols.clear();
                sub_lbls.clear();
                break;
            }
            let mut nc = Vec::new();
            let mut nl = Vec::new();
            for (ec, el) in sub_cols.iter().zip(&sub_lbls) {
                for (bc, bl) in dc.iter().zip(&dl) {
                    let mut prod = vec![0.0; est_rows.len()];
                    for (si, &sr) in sub_rows.iter().enumerate() {
                        if let Some(pos) = est_rows.iter().position(|&er| er == sr) {
                            prod[pos] = ec[pos] * bc[si];
                        }
                    }
                    nc.push(prod);
                    nl.push(if el.is_empty() {
                        bl.clone()
                    } else {
                        format!("{el}#{bl}")
                    });
                }
            }
            sub_cols = nc;
            sub_lbls = nl;
        }
        let psuf: String = ptup
            .iter()
            .zip(p_names)
            .map(|(pv, pn)| format!("{}.{}", fmt_level(*pv), pn))
            .collect::<Vec<_>>()
            .join("#");
        for (sc, sl) in sub_cols.into_iter().zip(sub_lbls) {
            cols.push(sc);
            lbls.push(if psuf.is_empty() {
                sl
            } else {
                format!("{sl}#{psuf}")
            });
        }
    }
    Ok((cols, lbls))
}

fn cartesian_factor_blocks(
    factor_blocks: Vec<(Vec<Vec<f64>>, Vec<String>)>,
    n_rows: usize,
) -> (Vec<Vec<f64>>, Vec<String>) {
    let mut cols: Vec<Vec<f64>> = vec![vec![1.0; n_rows]];
    let mut lbls: Vec<String> = vec![String::new()];
    for (b_cols, b_lbls) in factor_blocks {
        let mut next_cols = Vec::new();
        let mut next_lbls = Vec::new();
        for (ec, el) in cols.iter().zip(&lbls) {
            for (bc, bl) in b_cols.iter().zip(&b_lbls) {
                next_cols.push(ec.iter().zip(bc).map(|(&x, &y)| x * y).collect());
                next_lbls.push(if el.is_empty() {
                    bl.clone()
                } else {
                    format!("{el}#{bl}")
                });
            }
        }
        cols = next_cols;
        lbls = next_lbls;
    }
    if lbls.len() == 1 && lbls[0].is_empty() {
        cols.clear();
        lbls.clear();
    }
    (cols, lbls)
}

fn manova_term_factors(name: &str) -> std::collections::BTreeSet<String> {
    name.split(['|', '#'])
        .map(|s| {
            let st = s.trim();
            st.strip_prefix("i.")
                .or_else(|| st.strip_prefix("I."))
                .or_else(|| st.strip_prefix("c."))
                .or_else(|| st.strip_prefix("C."))
                .unwrap_or(st)
                .to_ascii_lowercase()
        })
        .filter(|s| !s.is_empty())
        .collect()
}

/// Orthonormal basis for `{ L in r_basis : L[zero_cols] = 0 }`.
fn rowspace_null_on_cols(r_basis: &Mat, zero_cols: &[usize]) -> Mat {
    let r = r_basis.len();
    if r == 0 {
        return Vec::new();
    }
    if zero_cols.is_empty() {
        return r_basis.clone();
    }
    let mut g = zeros(r, r);
    for a in 0..r {
        for b in a..r {
            let mut s = 0.0;
            for &j in zero_cols {
                s += r_basis[a][j] * r_basis[b][j];
            }
            g[a][b] = s;
            g[b][a] = s;
        }
    }
    let (evals, evecs) = eigen_symmetric(&g);
    let max_ev = evals.iter().copied().fold(0.0_f64, f64::max).max(1.0);
    let tol = 1e-10 * max_ev;
    let mut u_rows = Vec::new();
    for k in 0..r {
        if evals[k] <= tol {
            u_rows.push((0..r).map(|i| evecs[i][k]).collect());
        }
    }
    if u_rows.is_empty() {
        Vec::new()
    } else {
        matmul(&u_rows, r_basis)
    }
}

/// Exact Goodnight (1980) / SAS Type III estimable contrast matrix `L_t` for `term_idx`,
/// built from the orthonormal row basis `r_basis` of the overparameterized design `X_over`.
fn goodnight_type3_contrast(
    r_basis: &Mat,
    term_over_col_idx: &[Vec<usize>],
    term_names: &[String],
    term_idx: usize,
) -> Mat {
    let p_over = r_basis.first().map_or(0, Vec::len);
    if p_over == 0 {
        return Vec::new();
    }
    let f_t = manova_term_factors(&term_names[term_idx]);
    let mut in_t = vec![false; p_over];
    for &j in &term_over_col_idx[term_idx] {
        if j < p_over {
            in_t[j] = true;
        }
    }
    let mut in_gt = vec![false; p_over];
    for (tj, cols) in term_over_col_idx.iter().enumerate() {
        if tj == term_idx {
            continue;
        }
        let f_j = manova_term_factors(&term_names[tj]);
        if !f_t.is_empty() && f_t.is_subset(&f_j) && f_t.len() < f_j.len() {
            for &j in cols {
                if j < p_over {
                    in_gt[j] = true;
                }
            }
        }
    }
    let i_0: Vec<usize> = (0..p_over).filter(|&j| !in_t[j] && !in_gt[j]).collect();
    let k1 = rowspace_null_on_cols(r_basis, &i_0);
    if k1.is_empty() {
        return Vec::new();
    }
    let has_gt = in_gt.iter().any(|&b| b);
    if !has_gt {
        return k1;
    }
    let i_0_and_t: Vec<usize> = (0..p_over).filter(|&j| !in_gt[j]).collect();
    let k_gt = rowspace_null_on_cols(r_basis, &i_0_and_t);
    if k_gt.is_empty() {
        return k1;
    }
    let d1 = k1.len();
    let m = matmul(&k1, &transpose(&k_gt));
    let q = sub(&eye(d1), &matmul(&m, &transpose(&m)));
    let (evals, evecs) = eigen_symmetric(&q);
    let mut v_rows = Vec::new();
    for k in 0..d1 {
        if evals[k] > 0.5 {
            v_rows.push((0..d1).map(|i| evecs[i][k]).collect());
        }
    }
    if v_rows.is_empty() {
        Vec::new()
    } else {
        matmul(&v_rows, &k1)
    }
}

fn sscp_from_contrast(l_mat: &Mat, b_over: &Mat, xpxinv_over: &Mat, py: usize) -> (Mat, usize) {
    if l_mat.is_empty() {
        return (zeros(py, py), 0);
    }
    let cb = matmul(l_mat, b_over);
    let m = matmul(&matmul(l_mat, xpxinv_over), &transpose(l_mat));
    let (m_inv, rk) = pinv_symmetric(&m);
    if rk == 0 {
        return (zeros(py, py), 0);
    }
    (matmul(&transpose(&cb), &matmul(&m_inv, &cb)), rk)
}

/// Parse MANOVA RHS with Stata error-term `/` separators and `b|a` nesting.
fn parse_manova_rhs(
    rest_rhs: &str,
    ds: &Dataset,
    est_rows: &[usize],
    noconstant: bool,
) -> Result<ManovaRhsParsed, String> {
    // Tokenize keeping `/` as a standalone separator token.
    let spaced = rest_rhs.replace('/', " / ");
    let rhs_tokens: Vec<String> = spaced.split_whitespace().map(|s| s.to_string()).collect();
    let expanded = expand_manova_rhs_tokens(&rhs_tokens);
    let mut term_names: Vec<String> = Vec::new();
    let mut term_columns: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut term_labels: Vec<Vec<String>> = Vec::new();
    let mut term_over_columns: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut term_over_labels: Vec<Vec<String>> = Vec::new();
    let mut term_eff_columns: Vec<Vec<Vec<f64>>> = Vec::new();
    let mut term_error_idx: Vec<Option<usize>> = Vec::new();
    // Track terms belonging to the current stratum before a `/`.
    let mut pending_terms: Vec<usize> = Vec::new();
    let mut expect_error = false;
    for raw in &expanded {
        if raw == "/" {
            expect_error = true;
            continue;
        }
        let tidx = term_names.len();
        if raw.contains('|') {
            // Support general nesting `child|p1|p2...` where any segment may be an interaction `a#b`.
            let seg_vars: Vec<Vec<String>> = raw
                .split('|')
                .map(|seg| {
                    seg.split('#')
                        .map(|s| {
                            let st = s.trim();
                            st.strip_prefix("i.")
                                .or_else(|| st.strip_prefix("I."))
                                .unwrap_or(st)
                                .to_string()
                        })
                        .filter(|s| !s.is_empty())
                        .collect()
                })
                .filter(|v: &Vec<String>| !v.is_empty())
                .collect();
            let c_names = &seg_vars[0];
            let p_names: Vec<String> = seg_vars[1..].iter().flatten().cloned().collect();
            let mut p_cols = Vec::with_capacity(p_names.len());
            for pn in &p_names {
                p_cols.push(ds.column_index(pn)?);
            }
            if c_names.len() == 1 {
                let c_col = ds.column_index(&c_names[0])?;
                let (cols, lbls) = nested_coding_columns(ds, c_col, &p_cols, est_rows, &c_names[0], &p_names);
                let (ocols, olbls) = nested_all_level_coding_columns(ds, c_col, &p_cols, est_rows, &c_names[0], &p_names);
                let (ecols, _) = nested_effect_coding_columns(ds, c_col, &p_cols, est_rows, &c_names[0], &p_names);
                term_names.push(raw.to_string());
                term_columns.push(cols);
                term_labels.push(lbls);
                term_over_columns.push(ocols);
                term_over_labels.push(olbls);
                term_eff_columns.push(ecols);
            } else {
                let (cols, lbls) = interaction_child_coding(ds, c_names, &p_cols, &p_names, est_rows, 0)?;
                let (ocols, olbls) = interaction_child_coding(ds, c_names, &p_cols, &p_names, est_rows, 1)?;
                let (ecols, _) = interaction_child_coding(ds, c_names, &p_cols, &p_names, est_rows, 2)?;
                term_names.push(raw.to_string());
                term_columns.push(cols);
                term_labels.push(lbls);
                term_over_columns.push(ocols);
                term_over_labels.push(olbls);
                term_eff_columns.push(ecols);
            }
        } else {
            let vars = base_term_variables(raw);
            let mut factor_blocks: Vec<(Vec<Vec<f64>>, Vec<String>)> = Vec::new();
            let mut over_blocks: Vec<(Vec<Vec<f64>>, Vec<String>)> = Vec::new();
            let mut eff_blocks: Vec<(Vec<Vec<f64>>, Vec<String>)> = Vec::new();
            for (vname, is_cont) in &vars {
                let col = ds.column_index(vname)?;
                if *is_cont {
                    let v: Vec<f64> = est_rows
                        .iter()
                        .map(|&r| ds.rows[r][col].as_number().unwrap_or(f64::NAN))
                        .collect();
                    factor_blocks.push((vec![v.clone()], vec![vname.clone()]));
                    over_blocks.push((vec![v.clone()], vec![vname.clone()]));
                    eff_blocks.push((vec![v], vec![vname.clone()]));
                } else {
                    let (cols, lbls) = dummy_coding_columns(ds, col, est_rows, vname, noconstant);
                    if !cols.is_empty() {
                        factor_blocks.push((cols, lbls));
                    }
                    let (ocols, olbls) = all_level_coding_columns(ds, col, est_rows, vname);
                    if !ocols.is_empty() {
                        over_blocks.push((ocols, olbls));
                    }
                    let (ecols, elbls) = effect_coding_columns(ds, col, est_rows, vname, noconstant);
                    if !ecols.is_empty() {
                        eff_blocks.push((ecols, elbls));
                    }
                }
            }
            let (cols, lbls) = cartesian_factor_blocks(factor_blocks, est_rows.len());
            let (ocols, olbls) = cartesian_factor_blocks(over_blocks, est_rows.len());
            let (ecols, _) = cartesian_factor_blocks(eff_blocks, est_rows.len());
            let display_name = vars
                .iter()
                .map(|(v, is_c)| if *is_c { format!("c.{v}") } else { v.clone() })
                .collect::<Vec<_>>()
                .join("#");
            term_names.push(display_name);
            term_columns.push(cols);
            term_labels.push(lbls);
            term_over_columns.push(ocols);
            term_over_labels.push(olbls);
            term_eff_columns.push(ecols);
        }
        term_error_idx.push(None);
        if expect_error {
            for &pt in &pending_terms {
                term_error_idx[pt] = Some(tidx);
            }
            pending_terms.clear();
            expect_error = false;
        }
        pending_terms.push(tidx);
    }
    Ok(ManovaRhsParsed {
        term_names,
        term_columns,
        term_labels,
        term_over_columns,
        term_over_labels,
        term_eff_columns,
        term_error_idx,
    })
}

pub(super) fn exec_manova_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let mut noconstant = false;
    let mut quiet_opt = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if is_noconstant_opt(&opt) {
            noconstant = true;
        } else if low == "quiet" || low == "que" || low == "quie" || low == "qu" {
            quiet_opt = true;
        } else if low == "dropemptycells" || low == "drop" || low == "noheader" || low == "notable" || low == "nofvlabel" || low == "vsquish" || low == "baselevels" {
            // accepted display/option flags
        } else if parse_paren_option(&opt, &["level", "lev"]).is_some() {
            // accepted
        } else {
            return Err(format!("manova option is not implemented: {opt}"));
        }
    }
    let (main_no_w, weight_clause) = split_weight_clause(main)?;
    if weight_clause.is_some() {
        return Err("weights are not supported with manova yet".to_string());
    }
    let (spec, qualifiers) = split_qualifiers(&main_no_w)?;
    let eq_pos = spec.find('=').ok_or("manova requires 'depvars = terms'")?;
    let dep_part = spec[..eq_pos].trim();
    let rhs_part = spec[eq_pos + 1..].trim().to_string();
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let dep_cols = expand_varlist_columns(&ds, dep_part)?;
    if dep_cols.is_empty() {
        return Err(rc_err(100, "varlist required"));
    }
    let dep_names: Vec<String> = dep_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    // Collect estimation rows complete across depvars and all RHS variables.
    let rhs_var_names: Vec<String> = rhs_part
        .replace(['/', '|'], " ")
        .replace("##", " ")
        .split_whitespace()
        .flat_map(|t| t.split('#').collect::<Vec<_>>())
        .map(|p| {
            let pp = p.trim();
            if let Some((_, r)) = pp.split_once('.') {
                if r.chars().all(|c| c.is_alphanumeric() || c == '_') && !r.is_empty() {
                    return r.to_string();
                }
            }
            pp.to_string()
        })
        .filter(|s| !s.is_empty() && ds.column_index(s).is_ok())
        .collect();
    let mut est_rows: Vec<usize> = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut ok = dep_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some());
        if ok {
            for nm in &rhs_var_names {
                if let Ok(c) = ds.column_index(nm) {
                    if ds.rows[r][c].as_number().is_none() {
                        ok = false;
                        break;
                    }
                }
            }
        }
        if ok {
            est_rows.push(r);
        }
    }
    let n = est_rows.len();
    if n == 0 {
        return Err(rc_err(2000, "no observations"));
    }
    let ManovaRhsParsed {
        term_names,
        term_columns: term_cols_lists,
        term_labels: term_param_labels,
        term_over_columns: term_over_cols_lists,
        term_over_labels: term_over_param_labels,
        term_eff_columns: term_eff_cols_lists,
        term_error_idx,
    } = parse_manova_rhs(&rhs_part, &ds, &est_rows, noconstant)?;
    let mut x_cols: Vec<Vec<f64>> = Vec::new();
    let mut param_names: Vec<String> = Vec::new();
    let mut term_col_idx: Vec<Vec<usize>> = Vec::new();
    for (ti, cols) in term_cols_lists.iter().enumerate() {
        let mut idxs = Vec::new();
        for (ci, col) in cols.iter().enumerate() {
            idxs.push(x_cols.len());
            x_cols.push(col.clone());
            param_names.push(term_param_labels[ti][ci].clone());
        }
        term_col_idx.push(idxs);
    }
    let mut x_eff_cols: Vec<Vec<f64>> = Vec::new();
    let mut term_eff_col_idx: Vec<Vec<usize>> = Vec::new();
    for cols in &term_eff_cols_lists {
        let mut idxs = Vec::new();
        for col in cols {
            idxs.push(x_eff_cols.len());
            x_eff_cols.push(col.clone());
        }
        term_eff_col_idx.push(idxs);
    }
    let mut x_over_cols: Vec<Vec<f64>> = Vec::new();
    let mut over_param_names: Vec<String> = Vec::new();
    let mut term_over_col_idx: Vec<Vec<usize>> = Vec::new();
    for (ti, cols) in term_over_cols_lists.iter().enumerate() {
        let mut idxs = Vec::new();
        for (ci, col) in cols.iter().enumerate() {
            idxs.push(x_over_cols.len());
            x_over_cols.push(col.clone());
            over_param_names.push(term_over_param_labels[ti][ci].clone());
        }
        term_over_col_idx.push(idxs);
    }
    if !noconstant {
        x_cols.push(vec![1.0; n]);
        param_names.push("_cons".to_string());
        x_eff_cols.push(vec![1.0; n]);
        x_over_cols.push(vec![1.0; n]);
        over_param_names.push("_cons".to_string());
    }
    let p_design = x_cols.len();
    let mut x = zeros(n, p_design);
    for ri in 0..n {
        for cj in 0..p_design {
            x[ri][cj] = x_cols[cj][ri];
        }
    }
    let p_eff = x_eff_cols.len();
    let mut x_eff = zeros(n, p_eff);
    for ri in 0..n {
        for cj in 0..p_eff {
            x_eff[ri][cj] = x_eff_cols[cj][ri];
        }
    }
    let p_over = x_over_cols.len();
    let mut x_over = zeros(n, p_over);
    for ri in 0..n {
        for cj in 0..p_over {
            x_over[ri][cj] = x_over_cols[cj][ri];
        }
    }
    let py = dep_names.len();
    let mut y = zeros(n, py);
    for (ri, &r) in est_rows.iter().enumerate() {
        for j in 0..py {
            y[ri][j] = ds.rows[r][dep_cols[j]].as_number().unwrap_or(f64::NAN);
        }
    }
    let xt = transpose(&x);
    let xtx = matmul(&xt, &x);
    let (xtx_inv, x_rank) = pinv_symmetric(&xtx);
    let xty = matmul(&xt, &y);
    let b = matmul(&xtx_inv, &xty); // p_design x py
    // Sum-to-zero effect-coded fit for exact Type III marginal main effects & interactions.
    let xet = transpose(&x_eff);
    let (xpxinv_eff, _) = pinv_symmetric(&matmul(&xet, &x_eff));
    let b_eff = matmul(&xpxinv_eff, &matmul(&xet, &y));
    let xot = transpose(&x_over);
    let xtx_over = matmul(&xot, &x_over);
    let (xpxinv_over, _) = pinv_symmetric(&xtx_over);
    let b_over = matmul(&xpxinv_over, &matmul(&xot, &y));
    let yb = matmul(&x, &b);
    let resid = sub(&y, &yb);
    let e = matmul(&transpose(&resid), &resid);
    let df_r = n.saturating_sub(x_rank);
    if df_r == 0 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let total_sscp = if noconstant {
        matmul(&transpose(&y), &y)
    } else {
        let mut means = vec![0.0; py];
        for ri in 0..n {
            for j in 0..py {
                means[j] += y[ri][j];
            }
        }
        for m in &mut means {
            *m /= n as f64;
        }
        let mut s = zeros(py, py);
        for ri in 0..n {
            for i in 0..py {
                for j in 0..py {
                    s[i][j] += (y[ri][i] - means[i]) * (y[ri][j] - means[j]);
                }
            }
        }
        s
    };
    let h_model = sub(&total_sscp, &e);
    let df_model = x_rank.saturating_sub(usize::from(!noconstant));
    // Compute exact Goodnight (1980) Type III estimable contrasts on the overparameterized design X_over
    // (handles incomplete crossed grids with empty cells as well as complete factorials & nested strata).
    let (xtx_over_evals, xtx_over_evecs) = eigen_symmetric(&xtx_over);
    let max_over_ev = xtx_over_evals.iter().copied().fold(0.0_f64, f64::max).max(1.0);
    let over_tol = 1e-10 * max_over_ev;
    let r_basis: Mat = (0..p_over)
        .filter(|&k| xtx_over_evals[k] > over_tol)
        .map(|k| (0..p_over).map(|i| xtx_over_evecs[i][k]).collect())
        .collect();
    let mut term_type3_l: Vec<Mat> = Vec::with_capacity(term_names.len());
    let mut h_terms: Vec<Mat> = Vec::new();
    let mut df_terms: Vec<usize> = Vec::new();
    for ti in 0..term_names.len() {
        let l_t = goodnight_type3_contrast(&r_basis, &term_over_col_idx, &term_names, ti);
        let (h, rk) = sscp_from_contrast(&l_t, &b_over, &xpxinv_over, py);
        term_type3_l.push(l_t);
        h_terms.push(h);
        df_terms.push(rk);
    }
    // Now evaluate quartet statistics using each term's designated stratum error term (if any).
    let mut eigvals_terms: Vec<Vec<f64>> = Vec::new();
    let mut stats_terms: Vec<Vec<QuartetStat>> = Vec::new();
    for ti in 0..term_col_idx.len() {
        let df_h = df_terms[ti];
        if df_h == 0 {
            eigvals_terms.push(vec![]);
            stats_terms.push(vec![]);
            continue;
        }
        let (err_mat, df_e) = if let Some(ei) = term_error_idx[ti] {
            (&h_terms[ei], df_terms[ei].max(1))
        } else {
            (&e, df_r)
        };
        let (eig, stats) = manova_quartet(&h_terms[ti], err_mat, py as f64, df_h as f64, df_e as f64);
        eigvals_terms.push(eig);
        stats_terms.push(stats);
    }
    let (eigvals_model, stats_model) = if df_model > 0 {
        manova_quartet(&h_model, &e, py as f64, df_model as f64, df_r as f64)
    } else {
        (vec![], vec![])
    };
    let sigma = scale(&e, 1.0 / df_r as f64);
    let mut vcov = zeros(p_design * py, p_design * py);
    for ei in 0..py {
        for ej in 0..py {
            for a in 0..p_design {
                for bb in 0..p_design {
                    vcov[ei * p_design + a][ej * p_design + bb] = sigma[ei][ej] * xtx_inv[a][bb];
                }
            }
        }
    }
    // Build full overparameterized e(b)/e(V) & FittedRegression with 0.0 entries for omitted base levels
    // so `test [y3]3.rootstock = ([y3]1.rootstock + [y3]2.rootstock)/2` resolves base levels natively.
    let full_param_names = &over_param_names;
    let p_full = full_param_names.len();
    let param_to_dummy: Vec<Option<usize>> = full_param_names
        .iter()
        .map(|nm| param_names.iter().position(|pn| pn == nm))
        .collect();
    let mut vcov_full = zeros(p_full * py, p_full * py);
    for ei in 0..py {
        for ej in 0..py {
            for a in 0..p_full {
                if let Some(da) = param_to_dummy[a] {
                    for bb in 0..p_full {
                        if let Some(db) = param_to_dummy[bb] {
                            vcov_full[ei * p_full + a][ej * p_full + bb] = vcov[ei * p_design + da][ej * p_design + db];
                        }
                    }
                }
            }
        }
    }
    let mut b_names = Vec::with_capacity(p_full * py);
    let mut b_vals = Vec::with_capacity(p_full * py);
    let mut ses_flat = Vec::with_capacity(p_full * py);
    let mut stripe_eqs = Vec::with_capacity(p_full * py);
    let mut stripe_names = Vec::with_capacity(p_full * py);
    for j in 0..py {
        for a in 0..p_full {
            b_names.push(format!("{}:{}", dep_names[j], full_param_names[a]));
            let (cv, sv) = match param_to_dummy[a] {
                Some(da) => (b[da][j], vcov[j * p_design + da][j * p_design + da].max(0.0).sqrt()),
                None => (0.0, 0.0),
            };
            b_vals.push(cv);
            ses_flat.push(sv);
            stripe_eqs.push(dep_names[j].clone());
            stripe_names.push(full_param_names[a].clone());
        }
    }
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "manova");
    set_str(&mut e_map, "cmdline", &format!("manova {rest}"));
    set_str(&mut e_map, "depvar", &dep_names.join(" "));
    set_str(&mut e_map, "eqnames", &dep_names.join(" "));
    set_str(&mut e_map, "indepvars", &term_names.join(" "));
    set_str(&mut e_map, "predict", "manova_p");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_str(&mut e_map, "properties", "b V");
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "k", p_design as f64);
    set_scalar(&mut e_map, "k_eq", py as f64);
    set_scalar(&mut e_map, "df_m", df_model as f64);
    set_scalar(&mut e_map, "df_r", df_r as f64);
    set_scalar(&mut e_map, "rank", (x_rank * py) as f64);
    for (ti, nm) in term_names.iter().enumerate() {
        set_str(&mut e_map, &format!("term_{}", ti + 1), nm);
        set_scalar(&mut e_map, &format!("df_{}", ti + 1), df_terms[ti] as f64);
    }
    interp.e_results = e_map.clone();
    interp.e_matrices.clear();
    interp.e_matrices.insert("E".to_string(), with_names(to_stata(py, py, &e), &dep_names, &dep_names));
    interp.e_matrices.insert("H_m".to_string(), with_names(to_stata(py, py, &h_model), &dep_names, &dep_names));
    interp.e_matrices.insert("eigvals_m".to_string(), to_stata(1, eigvals_model.len(), std::slice::from_ref(&eigvals_model)));
    let s_m = py.min(df_model).max(1) as f64;
    let m_m = ((df_model as f64 - py as f64).abs() - 1.0) / 2.0;
    let n_m = (df_r as f64 - py as f64 - 1.0) / 2.0;
    interp.e_matrices.insert("aux_m".to_string(), StataMatrix {
        rows: 3,
        cols: 1,
        data: vec![s_m, m_m, n_m],
        row_names: vec!["s".into(), "m".into(), "n".into()],
        row_eqs: vec!["_".into(); 3],
        col_names: vec!["value".into()],
        col_eqs: vec!["_".into()],
    });
    for (ti, h) in h_terms.iter().enumerate() {
        interp.e_matrices.insert(format!("H_{}", ti + 1), with_names(to_stata(py, py, h), &dep_names, &dep_names));
        interp.e_matrices.insert(format!("eigvals_{}", ti + 1), to_stata(1, eigvals_terms[ti].len(), &[eigvals_terms[ti].clone()]));
        let st = &stats_terms[ti];
        if !st.is_empty() {
            let mut data = Vec::with_capacity(20);
            for s in st.iter().take(4) {
                data.extend_from_slice(&[s.stat, s.df1, s.df2, s.f, s.p]);
            }
            let mut sm = StataMatrix::new(4, 5, data);
            sm.row_names = vec!["W".into(), "P".into(), "L".into(), "R".into()];
            sm.col_names = vec!["stat".into(), "df1".into(), "df2".into(), "F".into(), "p".into()];
            interp.e_matrices.insert(format!("stat_{}", ti + 1), sm);
        }
    }
    let mut bmat = StataMatrix::new(1, b_vals.len(), b_vals.clone());
    bmat.col_names = stripe_names.clone();
    bmat.col_eqs = stripe_eqs.clone();
    interp.e_matrices.insert("b".to_string(), bmat);
    let mut b_sm = with_names(to_stata(p_design, py, &b), &param_names, &dep_names);
    b_sm.row_eqs = vec!["_".to_string(); p_design];
    interp.e_matrices.insert("B".to_string(), b_sm);
    let mut v_sm = to_stata(p_full * py, p_full * py, &vcov_full);
    v_sm.row_names = stripe_names.clone();
    v_sm.col_names = stripe_names;
    v_sm.row_eqs = stripe_eqs.clone();
    v_sm.col_eqs = stripe_eqs;
    interp.e_matrices.insert("V".to_string(), v_sm);
    interp.e_matrices.insert("xpxinv".to_string(), with_names(to_stata(p_design, p_design, &xtx_inv), &param_names, &param_names));

    let mut sample_mask = vec![false; ds.row_count()];
    for &r in &est_rows {
        sample_mask[r] = true;
    }
    interp.e_sample = Some(sample_mask.clone());

    // Populate multi-equation FittedRegression so lincom/test/contrast/margins/estat work natively.
    interp.last_regression = Some(FittedRegression {
        kind: ModelKind::Mlogit,
        depvar_col: dep_cols[0],
        depvar_name: dep_names.join(" "),
        term_names: b_names,
        terms: Vec::new(),
        coefs: b_vals,
        ses: ses_flat,
        vcov: vcov_full,
        noconstant: true,
        sample_mask: sample_mask.clone(),
        n_obs: n,
        df_m: df_model,
        df_r,
        df_a: None,
        absvar: None,
        mss: 0.0,
        rss: 0.0,
        r2: 0.0,
        r2_a: 0.0,
        rmse: 0.0,
        f_stat: None,
        ll: None,
        ll_0: None,
        chi2: None,
        r2_p: None,
        rank: x_rank * py,
        vce: VceMode::Ols,
        n_clust: None,
        offset_col: None,
        offset_is_log: false,
        categories: Vec::new(),
        base_outcome: None,
        extra_e: e_map,
    });
    if !quiet && !quiet_opt {
        print_manova_report(interp, &dep_names, &term_names, df_model, df_r, n, &stats_model, &stats_terms, &df_terms, &h_terms, "", noconstant, term_col_idx.len());
    }
    interp.mv_state.last_manova = Some(ManovaFit {
        dep_names,
        term_names,
        term_cols: term_col_idx,
        term_eff_cols: term_eff_col_idx,
        term_type3_l,
        term_error_idx,
        b,
        param_names,
        vcov,
        xpxinv: xtx_inv,
        xtx_full: xtx,
        over_param_names,
        b_over,
        xpxinv_over,
        xtx_over,
        b_eff,
        xpxinv_eff,
        e,
        h_model,
        h_terms,
        eigvals_model,
        stats_terms,
        stats_model,
        n_obs: n,
        df_r,
        df_terms,
        noconstant,
        sample_mask,
        resid,
        y,
    });
    Ok(())
}

fn fmt_level(v: f64) -> String {
    if (v - v.round()).abs() < 1e-12 {
        format!("{:.0}", v)
    } else {
        format!("{}", v)
    }
}

#[allow(clippy::too_many_arguments)]
fn print_manova_report(
    _interp: &Interpreter,
    _dep_names: &[String],
    term_names: &[String],
    df_model: usize,
    df_r: usize,
    n: usize,
    stats_model: &[QuartetStat],
    stats_terms: &[Vec<QuartetStat>],
    term_dfs: &[usize],
    _h_terms: &[Mat],
    _e_fmt: &str,
    noconstant: bool,
    n_terms: usize,
) {
    println!("{:>40} Number of obs = {:>9}", "", n);
    println!("{:>40} W = Wilks' lambda      L = Lawley-Hotelling trace", "");
    println!("{:>40} P = Pillai's trace     R = Roy's largest root", "");
    println!("               Source       Statistic         df   F(df1,     df2) =     F   Prob>F");
    println!();
    let total_df = if noconstant { n } else { n - 1 };
    if n_terms == 1 {
        let st = &stats_terms[0];
        let dfh = term_dfs[0];
        print_manova_rows(&term_names[0], st, dfh);
        println!();
        println!("                Residual                        {:>3}", df_r);
        println!();
        println!("                   Total                        {:>3}", total_df);
    } else {
        if !stats_model.is_empty() {
            print_manova_rows("Model", stats_model, df_model);
            println!();
        }
        for (ti, st) in stats_terms.iter().enumerate() {
            print_manova_rows(&term_names[ti], st, term_dfs[ti]);
            println!();
        }
        println!("                Residual                        {:>3}", df_r);
        println!();
        println!("                   Total                        {:>3}", total_df);
    }
    println!("                                  e = exact, a = approximate, u = upper bound on F");
}

fn print_manova_rows(label: &str, stats: &[QuartetStat], dfh: usize) {
    if stats.is_empty() {
        return;
    }
    for (i, s) in stats.iter().enumerate() {
        let l = if i == 0 { label } else { "" };
        let code = &s.name;
        if i == 0 {
            println!(
                "{:>26}   {} {:>9} {:>8}   {:>6.1} {:>9.1} {:>9.2} {:>7.4} {}",
                l, code, fmt(s.stat, 4), dfh, s.df1, s.df2, s.f, s.p, s.kind
            );
        } else {
            println!(
                "{:>26}   {} {:>9}         {:>6.1} {:>9.1} {:>9.2} {:>7.4} {}",
                "", code, fmt(s.stat, 4), s.df1, s.df2, s.f, s.p, s.kind
            );
        }
    }
    let _ = print_quartet_lines;
}

pub(super) fn exec_mvreg_after_manova(interp: &mut Interpreter, options: &str, quiet_cmd: bool) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_manova
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let mut show_corr = false;
    let mut noheader = false;
    let mut notable = false;
    let mut level = interp.level;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "corr" || low == "cor" {
            show_corr = true;
        } else if low == "noheader" || low == "nohead" {
            noheader = true;
        } else if low == "notable" || low == "notab" {
            notable = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "lev"]) {
            level = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
        }
    }
    if quiet_cmd || interp.options.quiet {
        return Ok(());
    }
    let p = fit.param_names.len();
    let tc = crate::regression::t_inv_two_sided(1.0 - level / 100.0, fit.df_r as f64);
    if !noheader {
        println!("{:<18} {:>7} {:>7} {:>11} {:>10} {:>11} {:>10}", "Equation", "Obs", "Parms", "RMSE", "\"R-sq\"", "F", "P>F");
        for (j, dep) in fit.dep_names.iter().enumerate() {
            let mean: f64 = fit.y.iter().map(|r| r[j]).sum::<f64>() / fit.n_obs as f64;
            let tss: f64 = if fit.noconstant {
                fit.y.iter().map(|r| r[j] * r[j]).sum()
            } else {
                fit.y.iter().map(|r| (r[j] - mean).powi(2)).sum()
            };
            let rss: f64 = fit.resid.iter().map(|r| r[j].powi(2)).sum();
            let dfm = p.saturating_sub(usize::from(!fit.noconstant));
            let rmse = (rss / fit.df_r as f64).sqrt();
            let r2 = if tss > 0.0 { (tss - rss) / tss } else { 0.0 };
            let f = if rss > 0.0 && dfm > 0 { ((tss - rss) / dfm as f64) / (rss / fit.df_r as f64) } else { f64::NAN };
            let pf = if f.is_finite() { crate::regression::f_sf(f, dfm as f64, fit.df_r as f64) } else { f64::NAN };
            println!("{:<18} {:>7} {:>7} {:>11.6} {:>10.4} {:>11.4} {:>10.4}", dep, fit.n_obs, p, rmse, r2, f, pf);
        }
        println!();
    }
    if !notable {
        println!("{:>16} {:>12} {:>12} {:>7} {:>8}   [{:.0}% conf. interval]", "", "Coefficient", "Std. err.", "t", "P>|t|", level);
        for (j, dep) in fit.dep_names.iter().enumerate() {
            println!("{dep}");
            for a in 0..p {
                let coef = fit.b[a][j];
                let se = fit.vcov[j * p + a][j * p + a].max(0.0).sqrt();
                let t = if se > 0.0 { coef / se } else { 0.0 };
                let pv = if se > 0.0 { crate::regression::t_two_sided_p(t.abs(), fit.df_r as f64) } else { f64::NAN };
                println!("{:>16} {:>12} {:>12} {:>7.2} {:>8.3} {:>12} {:>12}", fit.param_names[a], fmt(coef, 6), fmt(se, 6), t, pv, fmt(coef - tc * se, 6), fmt(coef + tc * se, 6));
            }
            println!();
        }
    }
    if show_corr {
        let py = fit.dep_names.len();
        let mut rmat = zeros(py, py);
        let mut bp_chi2 = 0.0;
        for i in 0..py {
            for j in 0..py {
                let den = (fit.e[i][i] * fit.e[j][j]).max(1e-30).sqrt();
                rmat[i][j] = fit.e[i][j] / den;
                if j < i {
                    bp_chi2 += (fit.n_obs as f64) * rmat[i][j] * rmat[i][j];
                }
            }
        }
        let df_bp = py * (py - 1) / 2;
        let p_bp = crate::regression::chi2_sf(bp_chi2, df_bp as f64);
        println!("Correlation matrix of residuals:");
        print!("{:>14}", "");
        for dep in &fit.dep_names {
            print!(" {:>10}", dep);
        }
        println!();
        for i in 0..py {
            print!("{:>14}", fit.dep_names[i]);
            for j in 0..=i {
                print!(" {:>10.4}", rmat[i][j]);
            }
            println!();
        }
        println!("Breusch-Pagan test of independence: chi2({df_bp}) = {bp_chi2:.3}, Pr = {p_bp:.4}");
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Procrustes
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ProcrustesFit {
    pub x_names: Vec<String>,
    pub y_names: Vec<String>,
    pub x_means: Vec<f64>,
    pub y_means: Vec<f64>,
    pub c_vec: Vec<f64>,
    pub rho: f64,
    pub noconstant: bool,
    pub x_centered: Mat,
    pub y_centered: Mat,
    pub y_fitted: Mat,
    pub x_fitted: Mat,
    pub t: Mat,
    pub q: Vec<f64>,
    pub transpose: bool,
    pub norho: bool,
    pub trans_type: String,
    pub n_obs: usize,
    pub sample_mask: Vec<bool>,
    pub m2: f64,
    pub sumofsquares: f64,
    pub sumofsquarederror: f64,
    pub rmse: f64,
}

pub(super) fn exec_procrustes_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let mut norho = false;
    let mut noconstant = false;
    let mut _nofit = false;
    let mut _force = false;
    let mut trans_type = "orthogonal".to_string();
    let mut _level = interp.level;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "norho" || low == "norhoo" {
            norho = true;
        } else if low == "noconstant" || low == "noc" {
            noconstant = true;
        } else if low == "nofit" || low == "noflt" {
            _nofit = true;
        } else if low == "force" || low == "forc" {
            _force = true;
        } else if low == "orthogonal" || low == "orth" || low == "obliq" || low == "oblique" || low == "unrestricted" {
            trans_type = low;
        } else if let Some(inner) = parse_paren_option(&opt, &["trans", "transform", "transforma", "transformation"]) {
            trans_type = inner.trim().to_ascii_lowercase();
        } else if low == "notests" || low == "noheader" || low == "nofvlabel" || low == "vsquish" {
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "lev"]) {
            _level = inner.parse::<f64>().unwrap_or(_level);
        } else {
            return Err(format!("procrustes option is not implemented: {opt}"));
        }
    }
    // Parse `procrustes (target) (source)`
    let (spec_part, qualifiers) = split_qualifiers(main)?;
    let mut groups: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in spec_part.chars() {
        if ch == '(' {
            depth += 1;
            if depth == 1 {
                cur.clear();
            } else {
                cur.push(ch);
            }
        } else if ch == ')' {
            depth -= 1;
            if depth == 0 {
                groups.push(cur.clone());
            } else {
                cur.push(ch);
            }
        } else if depth > 0 {
            cur.push(ch);
        }
    }
    if groups.len() != 2 {
        return Err("procrustes requires '(yvarlist) (xvarlist)'".to_string());
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let y_cols = expand_varlist_columns(&ds, &groups[0])?;
    let x_cols = expand_varlist_columns(&ds, &groups[1])?;
    let y_names: Vec<String> = y_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let x_names: Vec<String> = x_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let ny = y_cols.len();
    let nx = x_cols.len();
    let mut ys: Vec<Vec<f64>> = Vec::new();
    let mut xs: Vec<Vec<f64>> = Vec::new();
    let mut used = vec![false; ds.row_count()];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut ok = true;
        let mut yr = Vec::with_capacity(ny);
        let mut xr = Vec::with_capacity(nx);
        for &c in &y_cols {
            match ds.rows[r][c].as_number() { Some(v) => yr.push(v), None => { ok = false; break; } }
        }
        if ok {
            for &c in &x_cols {
                match ds.rows[r][c].as_number() { Some(v) => xr.push(v), None => { ok = false; break; } }
            }
        }
        if ok {
            ys.push(yr);
            xs.push(xr);
            used[r] = true;
        }
    }
    let n = ys.len();
    if n < 2 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    let mean_of = |rows: &[Vec<f64>]| -> Vec<f64> {
        let k = rows[0].len();
        let mut m = vec![0.0; k];
        for r in rows { for j in 0..k { m[j] += r[j]; } }
        for v in &mut m { *v /= rows.len() as f64; }
        m
    };
    let ym = if noconstant { vec![0.0; ny] } else { mean_of(&ys) };
    let xm = if noconstant { vec![0.0; nx] } else { mean_of(&xs) };
    let yc: Mat = ys.iter().map(|r| (0..ny).map(|j| r[j] - ym[j]).collect()).collect();
    let xc: Mat = xs.iter().map(|r| (0..nx).map(|j| r[j] - xm[j]).collect()).collect();
    // Solve for A (nx x ny) and rho minimizing || Yc - rho Xc A ||.
    let xty = matmul(&transpose(&xc), &yc); // nx x ny
    let xtx = matmul(&transpose(&xc), &xc);
    let ssx: f64 = xc.iter().map(|r| r.iter().map(|v| v * v).sum::<f64>()).sum();
    let mut rho;
    let a_mat: Mat;
    let trans = if trans_type.starts_with("obl") {
        "oblique"
    } else if trans_type.starts_with("unres") || trans_type.starts_with("unre") {
        "unrestricted"
    } else {
        "orthogonal"
    };
    if trans == "unrestricted" {
        let inv = inverse(&xtx).map_err(|_| rc_err(2000, "singular source covariance"))?;
        a_mat = matmul(&inv, &xty);
        rho = 1.0;
    } else if trans == "orthogonal" {
        // SVD of Xc'Yc = U S V' (rank-complete U, V from crate::mv::svd_rect)
        let (u, s, vt) = svd_rect(&xty);
        let k = nx.min(ny);
        let mut uu = zeros(nx, k);
        for i in 0..nx { for j in 0..k { uu[i][j] = u[i][j]; } }
        let mut vvt = zeros(k, ny);
        for i in 0..k { for j in 0..ny { vvt[i][j] = vt[i][j]; } }
        a_mat = matmul(&uu, &vvt);
        let sum_s: f64 = s.iter().take(k).sum();
        rho = if norho || ssx <= 0.0 { 1.0 } else { sum_s / ssx };
    } else {
        // Oblique: minimize ||Y - rho X A|| subject to diag(A' A) = I (unit-norm columns).
        let (u, s, vt) = svd_rect(&xty);
        let k = nx.min(ny);
        let mut uu = zeros(nx, k);
        for i in 0..nx { for j in 0..k { uu[i][j] = u[i][j]; } }
        let mut vvt = zeros(k, ny);
        for i in 0..k { for j in 0..ny { vvt[i][j] = vt[i][j]; } }
        let mut a = matmul(&uu, &vvt);
        let sum_s: f64 = s.iter().take(k).sum();
        rho = if norho || ssx <= 0.0 { 1.0 } else { sum_s / ssx };
        let inv = inverse(&xtx).map_err(|_| rc_err(2000, "singular source covariance"))?;
        for _ in 0..200 {
            let target = scale(&xty, 1.0 / rho.max(1e-12));
            let mut cand = matmul(&inv, &target);
            // Enforce diag(A' A) = I (normalize each column j to unit norm)
            for j in 0..ny {
                let norm: f64 = (0..nx).map(|i| cand[i][j] * cand[i][j]).sum::<f64>().sqrt();
                if norm > 1e-12 {
                    for i in 0..nx { cand[i][j] /= norm; }
                }
            }
            let diff: f64 = (0..nx).flat_map(|i| (0..ny).map(move |j| (i, j)))
                .map(|(i, j)| (cand[i][j] - a[i][j]).powi(2)).sum();
            a = cand;
            let new_rho = if norho {
                1.0
            } else {
                let xa = matmul(&xc, &a);
                let ssxa: f64 = xa.iter().map(|r| r.iter().map(|v| v * v).sum::<f64>()).sum();
                let mut tr = 0.0;
                for i in 0..nx {
                    for j in 0..ny {
                        tr += a[i][j] * xty[i][j];
                    }
                }
                if ssxa > 0.0 { tr / ssxa } else { 1.0 }
            };
            if (new_rho - rho).abs() < 1e-12 && diff < 1e-16 {
                rho = new_rho;
                break;
            }
            rho = new_rho;
        }
        a_mat = a;
    }
    // Translation c = ym - rho * xm * A
    let mut c_vec = vec![0.0; ny];
    for j in 0..ny {
        let mut s = 0.0;
        for i in 0..nx { s += xm[i] * a_mat[i][j]; }
        c_vec[j] = ym[j] - rho * s;
    }
    // Fitted target values and residuals.
    let mut yhat: Mat = vec![vec![0.0; ny]; n];
    let mut sse = 0.0;
    let mut ss_vec = vec![0.0; ny];
    let mut rss_vec = vec![0.0; ny];
    for ri in 0..n {
        let mut ybar = ys[ri].clone();
        for j in 0..ny {
            ybar[j] = ys[ri][j] - ym[j];
        }
        for j in 0..ny {
            let mut xa = 0.0;
            for i in 0..nx { xa += xs[ri][i] * a_mat[i][j]; }
            let fit = if noconstant { rho * xa } else { c_vec[j] + rho * xa };
            yhat[ri][j] = fit;
            let res = ys[ri][j] - fit;
            sse += res * res;
            rss_vec[j] += res * res;
            let dy = ys[ri][j] - ym[j];
            ss_vec[j] += dy * dy;
        }
    }
    let ss_tot: f64 = ss_vec.iter().sum();
    let p_stat = if ss_tot > 0.0 { sse / ss_tot } else { 0.0 };
    // Stata 19 [MV] procrustes: df_m = ny*nx + (noconstant?0:ny) + (norho?0:1) - k_restr
    let k_restr: usize = match trans {
        "orthogonal" => nx * nx.saturating_sub(1) / 2,
        "oblique" => ny,
        _ => 1,
    };
    let df_m: usize = (nx * ny + (if noconstant { 0 } else { ny }) + (if norho || trans == "unrestricted" { 0 } else { 1 }))
        .saturating_sub(k_restr);
    let df_r = (n * ny).saturating_sub(df_m);
    let rmse = if df_r > 0 { (sse / df_r as f64).sqrt() } else { (sse / (n * ny) as f64).sqrt() };
    let urmse = (sse / (n * ny) as f64).sqrt();
    // Corr_y_yhat and fit statistics.
    let mut ystats = zeros(5, ny);
    for j in 0..ny {
        let yj: Vec<f64> = ys.iter().map(|r| r[j]).collect();
        let fj: Vec<f64> = yhat.iter().map(|r| r[j]).collect();
        let my: f64 = yj.iter().sum::<f64>() / n as f64;
        let mf: f64 = fj.iter().sum::<f64>() / n as f64;
        let mut sxy = 0.0;
        let mut syy = 0.0;
        let mut sff = 0.0;
        for ri in 0..n {
            let dy = yj[ri] - my;
            let df = fj[ri] - mf;
            sxy += dy * df;
            syy += dy * dy;
            sff += df * df;
        }
        let corr = if syy > 0.0 && sff > 0.0 { sxy / (syy * sff).sqrt() } else { 0.0 };
        let df_var = (n as f64 - df_m as f64 / ny as f64).max(1.0);
        ystats[0][j] = ss_vec[j];
        ystats[1][j] = rss_vec[j];
        ystats[2][j] = (rss_vec[j] / df_var).sqrt();
        ystats[3][j] = if ss_vec[j] > 0.0 { rss_vec[j] / ss_vec[j] } else { 0.0 };
        ystats[4][j] = corr;
    }
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "procrustes");
    set_str(&mut e_map, "cmdline", &format!("procrustes {rest}"));
    set_str(&mut e_map, "predict", "procrustes_p");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_str(&mut e_map, "properties", "nob noV");
    set_str(&mut e_map, "ylist", &y_names.join(" "));
    set_str(&mut e_map, "xlist", &x_names.join(" "));
    set_str(&mut e_map, "transform", trans);
    set_scalar(&mut e_map, "uniqueA", if nx == ny { 1.0 } else { 0.0 });
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "rho", rho);
    set_scalar(&mut e_map, "P", p_stat);
    set_scalar(&mut e_map, "ss", ss_tot);
    set_scalar(&mut e_map, "rss", sse);
    set_scalar(&mut e_map, "rmse", rmse);
    set_scalar(&mut e_map, "urmse", urmse);
    set_scalar(&mut e_map, "df_m", df_m as f64);
    set_scalar(&mut e_map, "df_r", df_r as f64);
    set_scalar(&mut e_map, "ny", ny as f64);
    interp.e_results = e_map;
    interp.e_matrices.clear();
    let mut c_sm = to_stata(1, ny, std::slice::from_ref(&c_vec));
    c_sm.row_names = vec!["_cons".to_string()];
    c_sm.col_names = y_names.clone();
    interp.e_matrices.insert("c".to_string(), c_sm);
    let mut a_sm = to_stata(nx, ny, &a_mat);
    a_sm.row_names = x_names.clone();
    a_sm.col_names = y_names.clone();
    interp.e_matrices.insert("A".to_string(), a_sm);
    let mut ys_sm = to_stata(5, ny, &ystats);
    ys_sm.row_names = vec!["SS".into(), "RSS".into(), "RMSE".into(), "Procrustes".into(), "Corr_y_yhat".into()];
    ys_sm.col_names = y_names.clone();
    interp.e_matrices.insert("ystats".to_string(), ys_sm);
    interp.e_sample = Some(used.clone());
    let fit = ProcrustesFit {
        x_names: x_names.clone(),
        y_names: y_names.clone(),
        x_means: xm.clone(),
        y_means: ym.clone(),
        c_vec: c_vec.clone(),
        rho,
        noconstant,
        x_centered: xc.clone(),
        y_centered: yc.clone(),
        y_fitted: yhat.clone(),
        x_fitted: xs.clone(),
        t: a_mat.clone(),
        q: (0..n).map(|ri| {
            (0..ny).map(|j| (ys[ri][j] - yhat[ri][j]).powi(2)).sum()
        }).collect(),
        transpose: false,
        norho,
        trans_type: trans.to_string(),
        n_obs: n,
        sample_mask: used,
        m2: p_stat,
        sumofsquares: ss_tot,
        sumofsquarederror: sse,
        rmse,
    };
    interp.mv_state.last_procrustes = Some(fit);
    if !quiet {
        println!("Procrustes analysis ({})                   Number of observations = {:>9}", trans, n);
        println!("{:>55} Model df (df_m)        = {:>9}", "", df_m);
        println!("{:>55} Residual df (df_r)     = {:>9}", "", df_r);
        println!("{:>55} SS(target)             = {:>9}", "", fmt(ss_tot, 6));
        println!("{:>55} RSS(target)            = {:>9}", "", fmt(sse, 6));
        println!("{:>55} RMSE = root(RSS/df_r) = {:>9}", "", fmt(rmse, 6));
        println!("{:>55} Procrustes = RSS/SS    = {:>9.4}", "", p_stat);
        println!("      Translation c");
        print!("{:>15}", "_cons");
        for j in 0..ny { print!(" {:>12}", fmt(c_vec[j], 6)); }
        println!();
        println!("      Rotation and reflection matrix A ({})", trans);
        for i in 0..nx {
            print!("{:>15}", x_names[i]);
            for j in 0..ny { print!(" {:>12}", fmt(a_mat[i][j], 6)); }
            println!();
        }
        if trans != "unrestricted" {
            println!("      Dilation factor");
            println!("{:>17} {:>10}", "rho =", fmt(rho, 6));
        }
        println!("      Fit statistics by target variable");
        for j in 0..ny {
            println!("  {:>12} {:>10} SS={:>10} RSS={:>10} Procrustes={:>9.4} Corr={:>9.4}", "", y_names[j], fmt(ystats[0][j], 6), fmt(ystats[1][j], 6), ystats[3][j], ystats[4][j]);
        }
    }
    Ok(())
}

pub(super) fn exec_predict_procrustes(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_procrustes
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut raw_vars = split_names(&spec);
    while !raw_vars.is_empty() {
        let low = raw_vars[0].to_ascii_lowercase();
        if matches!(low.as_str(), "double" | "float" | "byte" | "int" | "long") {
            raw_vars.remove(0);
        } else {
            break;
        }
    }
    if raw_vars.is_empty() {
        return Err(rc_err(198, "predict requires new variable name(s)"));
    }
    let mut mode = "fitted";
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "q" || low == "qscore" {
            mode = "q";
        } else if low == "residual" || low == "residuals" || low == "res" {
            mode = "residuals";
        } else if low == "fitted" || low == "fit" {
            mode = "fitted";
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    let ny = fit.y_names.len();
    let nx = fit.x_names.len();
    let newvars: Vec<String> = if raw_vars.len() == 1 && raw_vars[0].ends_with('*') {
        let prefix = raw_vars[0].trim_end_matches('*');
        let lim = if mode == "q" { 1 } else { ny };
        (1..=lim).map(|k| format!("{prefix}{k}")).collect()
    } else {
        raw_vars
    };
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let x_cols: Vec<usize> = fit.x_names.iter().map(|n| ds.column_index(n)).collect::<Result<_, _>>()?;
    let y_cols: Option<Vec<usize>> = if mode == "fitted" {
        None
    } else {
        Some(fit.y_names.iter().map(|n| ds.column_index(n)).collect::<Result<_, _>>()?)
    };
    let n_out = if mode == "q" { 1 } else { newvars.len().min(ny) };
    let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; n_out];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut xr = Vec::with_capacity(nx);
        let mut ok = true;
        for &c in &x_cols {
            match ds.rows[r][c].as_number() {
                Some(v) => xr.push(v),
                None => { ok = false; break; }
            }
        }
        if !ok { continue; }
        let mut yhat_r = vec![0.0; ny];
        for j in 0..ny {
            let xa: f64 = (0..nx).map(|i| xr[i] * fit.t[i][j]).sum();
            yhat_r[j] = if fit.noconstant {
                fit.rho * xa
            } else {
                fit.c_vec[j] + fit.rho * xa
            };
        }
        match mode {
            "fitted" => {
                for j in 0..n_out {
                    cols[j][r] = Cell::Number(yhat_r[j]);
                }
            }
            "residuals" | "q" => {
                let yc = y_cols.as_ref().unwrap();
                let mut yr = Vec::with_capacity(ny);
                let mut yok = true;
                for &c in yc {
                    match ds.rows[r][c].as_number() {
                        Some(v) => yr.push(v),
                        None => { yok = false; break; }
                    }
                }
                if !yok { continue; }
                if mode == "q" {
                    let q_val: f64 = (0..ny).map(|j| (yr[j] - yhat_r[j]).powi(2)).sum();
                    cols[0][r] = Cell::Number(q_val);
                } else {
                    for j in 0..n_out {
                        cols[j][r] = Cell::Number(yr[j] - yhat_r[j]);
                    }
                }
            }
            _ => {}
        }
    }
    for (k, vals) in cols.into_iter().enumerate() {
        put_variable(interp, &newvars[k], VariableType::Float, vals)?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// matrix dissimilarity / matrix dissim
// ---------------------------------------------------------------------------

pub(super) fn exec_matrix_dissimilarity(interp: &mut Interpreter, rest: &str, _quiet: bool) -> Result<(), String> {
    // Forms:
    // matrix dissimilarity name = varlist [if] [in] [, measure]
    // matrix dissim name = varlist [if] [in], measure
    let rest = rest.trim();
    let (lhs, rhs) = rest
        .split_once('=')
        .ok_or_else(|| rc_err(198, "matrix dissimilarity requires 'name = varlist'"))?;
    let name = lhs.split_whitespace().last().unwrap_or("").to_string();
    if name.is_empty() {
        return Err(rc_err(198, "matrix dissimilarity requires a matrix name"));
    }
    let (main, options) = split_comma(rhs);
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let mut measure = "euclidean".to_string();
    let mut dissim_mode = "none";
    let mut variables_opt = false;
    let mut allbinary = false;
    let mut propcompare = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dissim", "dissimila", "dissimilarity"]) {
            let v = inner.trim().to_ascii_lowercase();
            if v.starts_with("oneminus") || v == "onem" {
                dissim_mode = "oneminus";
            } else if v.starts_with("standard") || v == "stand" {
                dissim_mode = "standard";
            }
        } else if low == "variables" || low.starts_with("vari") {
            variables_opt = true;
        } else if low == "allbinary" || low == "allbin" {
            allbinary = true;
        } else if low == "propcompare" || low == "propcomp" {
            propcompare = true;
        } else if low == "canberra" || low == "canb" {
            measure = "canberra".to_string();
        } else if low == "matching" || low == "match" || low == "matchi" {
            measure = "matching".to_string();
        } else if low == "gower" || low == "gowe" {
            measure = "gower".to_string();
        } else if low == "l2" || low == "euclidean" || low == "euclid" {
            measure = "l2".to_string();
        } else if low == "l1" || low == "absolute" || low == "manhattan" {
            measure = "l1".to_string();
        } else if low == "correlation" || low == "correl" || low == "corr" {
            measure = "correlation".to_string();
        } else if low == "jaccard" || low == "jacc" {
            measure = "jaccard".to_string();
        } else if low == "dice" {
            measure = "dice".to_string();
        } else if low == "cosine" || low == "cos" {
            measure = "cosine".to_string();
        } else if low == "similarity" || low == "sim" {
            dissim_mode = "none";
        } else {
            return Err(format!("matrix dissimilarity option is not implemented: {opt}"));
        }
    }
    let _ = allbinary;
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let selected_rows: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &b)| if b { Some(i) } else { None }).collect();
    let cols: Vec<usize> = if var_part.trim().is_empty() {
        (0..ds.variables.len()).collect()
    } else {
        expand_varlist_columns(&ds, &var_part)?
    };
    if variables_opt {
        let mut var_rows: Vec<Vec<f64>> = Vec::new();
        let mut var_names: Vec<String> = Vec::new();
        for &c in &cols {
            let mut row = Vec::new();
            let mut ok = true;
            for &r in &selected_rows {
                match ds.rows[r][c].as_number() {
                    Some(v) => row.push(v),
                    None => { ok = false; break; }
                }
            }
            if ok {
                var_rows.push(row);
                var_names.push(ds.variables[c].name.clone());
            }
        }
        let d = compute_dissimilarity(&var_rows, &measure, dissim_mode, propcompare);
        let k = var_rows.len();
        interp.matrices.insert(name, with_names(to_stata(k, k, &d), &var_names, &var_names));
        return Ok(());
    }
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut row_names: Vec<String> = Vec::new();
    for &r in &selected_rows {
        let mut row = Vec::new();
        let mut ok = true;
        for &c in &cols {
            match ds.rows[r][c].as_number() {
                Some(v) => row.push(v),
                None => { ok = false; break; }
            }
        }
        if ok {
            rows.push(row);
            row_names.push(format!("obs{}", r + 1));
        }
    }
    let d = compute_dissimilarity(&rows, &measure, dissim_mode, propcompare);
    let k = rows.len();
    interp.matrices.insert(name, with_names(to_stata(k, k, &d), &row_names, &row_names));
    Ok(())
}

fn compute_dissimilarity(rows: &[Vec<f64>], measure: &str, dissim_mode: &str, propcompare: bool) -> Mat {
    let n = rows.len();
    let p = rows.first().map_or(0, Vec::len);
    let mut d = zeros(n, n);
    let is_sim_measure = matches!(measure, "jaccard" | "matching" | "dice" | "correlation" | "cosine");
    let sim_to_out = |sim: f64| -> f64 {
        match dissim_mode {
            "oneminus" => 1.0 - sim,
            "standard" => (2.0 * (1.0 - sim)).max(0.0).sqrt(),
            _ => sim,
        }
    };
    // Precompute column ranges once for Gower (O(n*p) instead of O(n^3*p)).
    let ranges: Vec<f64> = if measure == "gower" {
        (0..p)
            .map(|k| {
                let mx = rows.iter().map(|r| r[k]).fold(f64::NEG_INFINITY, f64::max);
                let mn = rows.iter().map(|r| r[k]).fold(f64::INFINITY, f64::min);
                mx - mn
            })
            .collect()
    } else {
        Vec::new()
    };
    for i in 0..n {
        for j in 0..i {
            let val = match measure {
                "canberra" => {
                    let mut s = 0.0;
                    for k in 0..p {
                        let den = rows[i][k].abs() + rows[j][k].abs();
                        if den > 0.0 {
                            s += (rows[i][k] - rows[j][k]).abs() / den;
                        }
                    }
                    s
                }
                "jaccard" | "matching" | "dice" => {
                    let mut aa = 0.0;
                    let mut bc = 0.0;
                    let mut dd = 0.0;
                    for k in 0..p {
                        let (px, py) = if propcompare {
                            let x = if rows[i][k] == 0.0 {
                                0.0
                            } else if (0.0..=1.0).contains(&rows[i][k]) {
                                rows[i][k]
                            } else {
                                1.0
                            };
                            let y = if rows[j][k] == 0.0 {
                                0.0
                            } else if (0.0..=1.0).contains(&rows[j][k]) {
                                rows[j][k]
                            } else {
                                1.0
                            };
                            (x, y)
                        } else {
                            (
                                if rows[i][k] != 0.0 { 1.0 } else { 0.0 },
                                if rows[j][k] != 0.0 { 1.0 } else { 0.0 },
                            )
                        };
                        aa += px * py;
                        bc += px * (1.0 - py) + (1.0 - px) * py;
                        dd += (1.0 - px) * (1.0 - py);
                    }
                    let sim = match measure {
                        "jaccard" => if aa + bc > 0.0 { aa / (aa + bc) } else { 0.0 },
                        "dice" => if 2.0 * aa + bc > 0.0 { 2.0 * aa / (2.0 * aa + bc) } else { 0.0 },
                        _ => if p > 0 { (aa + dd) / p as f64 } else { 0.0 },
                    };
                    sim_to_out(sim)
                }
                "gower" => {
                    let mut s = 0.0;
                    let mut cnt = 0.0;
                    for k in 0..p {
                        let range = ranges[k];
                        if range > 0.0 {
                            s += (rows[i][k] - rows[j][k]).abs() / range;
                            cnt += 1.0;
                        }
                    }
                    if cnt > 0.0 { s / cnt } else { 0.0 }
                }
                "l1" => (0..p).map(|k| (rows[i][k] - rows[j][k]).abs()).sum(),
                "correlation" => {
                    let m = p as f64;
                    let mi = rows[i].iter().sum::<f64>() / m;
                    let mj = rows[j].iter().sum::<f64>() / m;
                    let mut sxy = 0.0;
                    let mut sxx = 0.0;
                    let mut syy = 0.0;
                    for k in 0..p {
                        let a = rows[i][k] - mi;
                        let b = rows[j][k] - mj;
                        sxy += a * b;
                        sxx += a * a;
                        syy += b * b;
                    }
                    let sim = if sxx > 0.0 && syy > 0.0 {
                        sxy / (sxx * syy).sqrt()
                    } else {
                        0.0
                    };
                    sim_to_out(sim)
                }
                "cosine" => {
                    let mut num = 0.0;
                    let mut da = 0.0;
                    let mut db = 0.0;
                    for k in 0..p {
                        num += rows[i][k] * rows[j][k];
                        da += rows[i][k] * rows[i][k];
                        db += rows[j][k] * rows[j][k];
                    }
                    let sim = if da > 0.0 && db > 0.0 { num / (da * db).sqrt() } else { 0.0 };
                    sim_to_out(sim)
                }
                _ => {
                    let s: f64 = (0..p).map(|k| (rows[i][k] - rows[j][k]).powi(2)).sum();
                    s.sqrt()
                }
            };
            d[i][j] = val;
            d[j][i] = val;
        }
    }
    let diag_val = if is_sim_measure && dissim_mode == "none" { 1.0 } else { 0.0 };
    for i in 0..n {
        d[i][i] = diag_val;
    }
    d
}

// ---------------------------------------------------------------------------
// Postestimation dispatch (predict / estat) for MV commands
// ---------------------------------------------------------------------------

pub(super) fn exec_predict_mv(interp: &mut Interpreter, cmd: &str, rest: &str) -> Option<Result<(), String>> {
    match cmd {
        "pca" => Some(exec_predict_pca(interp, rest)),
        "canon" => Some(exec_predict_canon(interp, rest)),
        "ca" | "camat" => Some(super::mv_ca::exec_ca_predict(interp, rest)),
        "mca" => Some(super::mv_ca::exec_mca_predict(interp, rest)),
        "mds" | "mdslong" | "mdsmat" => Some(super::mv_mds::exec_mds_predict(interp, rest)),
        "discrim" | "candisc" => Some(super::mv_discrim::exec_discrim_predict(interp, rest)),
        "procrustes" => Some(exec_predict_procrustes(interp, rest)),
        "manova" => Some(exec_predict_manova(interp, rest)),
        _ => None,
    }
}

pub(super) fn exec_manovatest(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_manova
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest.trim());
    let mut showorder = false;
    let mut test_mat_name: Option<String> = None;
    let mut ytrans_name: Option<String> = None;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low.starts_with("showorder") || low.starts_with("sho") {
            showorder = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["test", "tes"]) {
            test_mat_name = Some(strip_quotes(inner.trim()).to_string());
        } else if let Some(inner) = parse_paren_option(&opt, &["ytransform", "ytrans", "ytr"]) {
            ytrans_name = Some(strip_quotes(inner.trim()).to_string());
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed in manovatest")));
        }
    }
    if showorder {
        if !quiet {
            println!("Order of columns in the design matrix");
            for (i, nm) in fit.over_param_names.iter().enumerate() {
                println!("  {:>3}: {nm}", i + 1);
            }
        }
        return Ok(());
    }
    let p_design = fit.param_names.len();
    let p_over = fit.over_param_names.len();
    let py = fit.dep_names.len();
    let ytrans = if let Some(ref yname) = ytrans_name {
        let a = parse_matrix_arg(interp, yname)?;
        if a.is_empty() || a[0].len() != py {
            return Err(rc_err(503, format!("ytransform({yname}) must have {py} columns")));
        }
        a
    } else {
        eye(py)
    };
    let (label, h_raw, e_raw, df_h, df_e) = if let Some(ref tname) = test_mat_name {
        let c = parse_matrix_arg(interp, tname)?;
        if c.is_empty() {
            return Err(rc_err(503, format!("test({tname}) must have {p_over} columns")));
        }
        let (b_use, xpx_use, xtx_use) = if c[0].len() == p_over {
            (&fit.b_over, &fit.xpxinv_over, &fit.xtx_over)
        } else if c[0].len() == p_design {
            (&fit.b, &fit.xpxinv, &fit.xtx_full)
        } else {
            return Err(rc_err(503, format!("test({tname}) must have {p_over} columns")));
        };
        // Verify estimability: C * (X'X)^+ * (X'X) == C
        if !xtx_use.is_empty() {
            let proj = matmul(xpx_use, xtx_use);
            let c_proj = matmul(&c, &proj);
            let c_max = c.iter().flatten().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
            let mut max_err = 0.0_f64;
            for i in 0..c.len() {
                for j in 0..c[0].len() {
                    let d = (c[i][j] - c_proj[i][j]).abs();
                    if d > max_err {
                        max_err = d;
                    }
                }
            }
            if max_err > 1e-7 * c_max {
                return Err(rc_err(198, format!("test({tname}) is not testable")));
            }
        }
        let cb = matmul(&c, b_use);
        let cxct = matmul(&matmul(&c, xpx_use), &transpose(&c));
        let (cxct_inv, rk) = pinv_symmetric(&cxct);
        if rk == 0 {
            return Err(rc_err(498, "test matrix has rank 0"));
        }
        let h = matmul(&transpose(&cb), &matmul(&cxct_inv, &cb));
        (format!("test({tname})"), h, fit.e.clone(), rk, fit.df_r)
    } else {
        let (term_part, err_part) = if let Some((l, r)) = main.split_once('/') {
            (l.trim(), Some(r.trim()))
        } else {
            (main.trim(), None)
        };
        let use_goodnight = fit.term_type3_l.len() == fit.term_names.len() && !fit.b_over.is_empty();
        let mut h_names: Vec<String> = Vec::new();
        let mut h_tidxs: Vec<usize> = Vec::new();
        for tok in term_part.split_whitespace() {
            let tidx = fit.term_names.iter().position(|n| n.eq_ignore_ascii_case(tok))
                .ok_or_else(|| rc_err(111, format!("term {tok} not found in last manova")))?;
            h_tidxs.push(tidx);
            h_names.push(fit.term_names[tidx].clone());
        }
        if h_tidxs.is_empty() {
            return Err(rc_err(198, "manovatest requires term(s), test(), or showorder"));
        }
        let (h, df_h, e_mat, df_e) = if use_goodnight {
            let mut l_h: Mat = Vec::new();
            for &tidx in &h_tidxs {
                l_h.extend(fit.term_type3_l[tidx].iter().cloned());
            }
            let (h, df_h) = sscp_from_contrast(&l_h, &fit.b_over, &fit.xpxinv_over, py);
            if df_h == 0 {
                return Err(rc_err(498, "term has 0 estimable degrees of freedom"));
            }
            let (e_mat, df_e) = if let Some(ep) = err_part.filter(|s| !s.is_empty()) {
                let mut l_e: Mat = Vec::new();
                for tok in ep.split_whitespace() {
                    let tidx = fit.term_names.iter().position(|n| n.eq_ignore_ascii_case(tok))
                        .ok_or_else(|| rc_err(111, format!("error term {tok} not found in last manova")))?;
                    l_e.extend(fit.term_type3_l[tidx].iter().cloned());
                }
                let (em, rk_e) = sscp_from_contrast(&l_e, &fit.b_over, &fit.xpxinv_over, py);
                (em, rk_e.max(1))
            } else {
                (fit.e.clone(), fit.df_r)
            };
            (h, df_h, e_mat, df_e)
        } else {
            // Fallback for older snapshots without term_type3_l.
            let (b_t3, xpx_t3, tcols_t3) = if !fit.b_eff.is_empty() && fit.term_eff_cols.len() == fit.term_names.len() {
                (&fit.b_eff, &fit.xpxinv_eff, &fit.term_eff_cols)
            } else {
                (&fit.b, &fit.xpxinv, &fit.term_cols)
            };
            let mut h_cols: Vec<usize> = Vec::new();
            for &tidx in &h_tidxs {
                h_cols.extend(&tcols_t3[tidx]);
            }
            let mut sub_inv = zeros(h_cols.len(), h_cols.len());
            for (a, &ia) in h_cols.iter().enumerate() {
                for (bb, &ib) in h_cols.iter().enumerate() {
                    sub_inv[a][bb] = xpx_t3[ia][ib];
                }
            }
            let (inv_sub, df_h) = pinv_symmetric(&sub_inv);
            let mut cb = zeros(h_cols.len(), py);
            for (a, &ia) in h_cols.iter().enumerate() {
                for j in 0..py {
                    cb[a][j] = b_t3[ia][j];
                }
            }
            let h = matmul(&transpose(&cb), &matmul(&inv_sub, &cb));
            let (e_mat, df_e) = if let Some(ep) = err_part.filter(|s| !s.is_empty()) {
                let mut e_cols: Vec<usize> = Vec::new();
                for tok in ep.split_whitespace() {
                    let tidx = fit.term_names.iter().position(|n| n.eq_ignore_ascii_case(tok))
                        .ok_or_else(|| rc_err(111, format!("error term {tok} not found in last manova")))?;
                    e_cols.extend(&tcols_t3[tidx]);
                }
                let mut sub_e = zeros(e_cols.len(), e_cols.len());
                for (a, &ia) in e_cols.iter().enumerate() {
                    for (bb, &ib) in e_cols.iter().enumerate() {
                        sub_e[a][bb] = xpx_t3[ia][ib];
                    }
                }
                let (inv_e, rk_e) = pinv_symmetric(&sub_e);
                let mut eb = zeros(e_cols.len(), py);
                for (a, &ia) in e_cols.iter().enumerate() {
                    for j in 0..py {
                        eb[a][j] = b_t3[ia][j];
                    }
                }
                (matmul(&transpose(&eb), &matmul(&inv_e, &eb)), rk_e.max(1))
            } else {
                (fit.e.clone(), fit.df_r)
            };
            (h, df_h, e_mat, df_e)
        };
        (h_names.join(" "), h, e_mat, df_h, df_e)
    };
    let h_star = matmul(&matmul(&ytrans, &h_raw), &transpose(&ytrans));
    let e_star = matmul(&matmul(&ytrans, &e_raw), &transpose(&ytrans));
    let p_star = ytrans.len();
    let (eigvals, stats) = manova_quartet(&h_star, &e_star, p_star as f64, df_h as f64, df_e as f64);
    if !quiet {
        println!("{:>36} W = Wilks' lambda      L = Lawley-Hotelling trace", "");
        println!("{:>36} P = Pillai's trace     R = Roy's largest root", "");
        println!("               Source       Statistic         df   F(df1,     df2) =     F   Prob>F");
        println!();
        print_manova_rows(&label, &stats, df_h);
        println!("                Residual                        {:>3}", df_e);
        println!("                                  e = exact, a = approximate, u = upper bound on F");
    }
    interp.r_results.clear();
    interp.r_matrices.clear();
    interp.r_results.insert("df".to_string(), Cell::Number(df_h as f64));
    interp.r_results.insert("df_r".to_string(), Cell::Number(df_e as f64));
    if let Some(w) = stats.first() {
        interp.r_results.insert("F".to_string(), Cell::Number(w.f));
        interp.r_results.insert("p".to_string(), Cell::Number(w.p));
    }
    let mut stat_data = Vec::with_capacity(20);
    for s in stats.iter().take(4) {
        stat_data.extend_from_slice(&[s.stat, s.df1, s.df2, s.f, s.p]);
    }
    let mut sm = StataMatrix::new(4, 5, stat_data);
    sm.row_names = vec!["W".into(), "P".into(), "L".into(), "R".into()];
    sm.col_names = vec!["stat".into(), "df1".into(), "df2".into(), "F".into(), "p".into()];
    interp.r_matrices.insert("stat".to_string(), sm);
    interp.r_matrices.insert("H".to_string(), to_stata(p_star, p_star, &h_star));
    interp.r_matrices.insert("E".to_string(), to_stata(p_star, p_star, &e_star));
    interp.r_matrices.insert("eigvals".to_string(), to_stata(1, eigvals.len(), &[eigvals]));
    Ok(())
}

fn resolve_manova_eq(fit: &ManovaFit, spec: &str) -> Result<usize, String> {
    let s = spec.trim();
    if let Some(num) = s.strip_prefix('#') {
        let idx = num.parse::<usize>().map_err(|_| rc_err(303, format!("equation {s} not found")))?;
        if idx >= 1 && idx <= fit.dep_names.len() {
            return Ok(idx - 1);
        }
        return Err(rc_err(303, format!("equation {s} not found")));
    }
    fit.dep_names
        .iter()
        .position(|n| n.eq_ignore_ascii_case(s))
        .ok_or_else(|| rc_err(303, format!("equation {s} not found")))
}

fn manova_design_row(fit: &ManovaFit, ds: &Dataset, r: usize) -> Option<Vec<f64>> {
    let mut row = Vec::with_capacity(fit.param_names.len());
    for pname in &fit.param_names {
        if pname == "_cons" {
            row.push(1.0);
            continue;
        }
        let mut val = 1.0;
        for part in pname.split('#') {
            if let Some((lvl_s, vname)) = part.split_once('.') {
                let col = ds.column_index(vname).ok()?;
                let cell = ds.rows[r][col].as_number()?;
                let lvl = lvl_s.parse::<f64>().ok()?;
                val *= if cell == lvl { 1.0 } else { 0.0 };
            } else {
                let col = ds.column_index(part).ok()?;
                val *= ds.rows[r][col].as_number()?;
            }
        }
        row.push(val);
    }
    Some(row)
}

fn exec_predict_manova(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_manova
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let newvars = split_names(&spec);
    if newvars.is_empty() {
        return Err(rc_err(198, "predict requires a new variable name"));
    }
    let mut mode = "xb";
    let mut eqs: Vec<usize> = Vec::new();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "xb" {
            mode = "xb";
        } else if low == "stdp" {
            mode = "stdp";
        } else if low.starts_with("resid") {
            mode = "residuals";
        } else if low.starts_with("diff") {
            mode = "difference";
        } else if low == "stddp" {
            mode = "stddp";
        } else if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
            for part in inner.split(',') {
                if !part.trim().is_empty() {
                    eqs.push(resolve_manova_eq(&fit, part)?);
                }
            }
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed after manova")));
        }
    }
    if eqs.is_empty() {
        eqs.push(0);
    }
    if (mode == "difference" || mode == "stddp") && eqs.len() < 2 {
        return Err(rc_err(198, "two equations required with difference/stddp"));
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let nrows = ds.row_count();
    let p = fit.param_names.len();
    let mut out = vec![Cell::Missing; nrows];
    let dep_col = ds.column_index(&fit.dep_names[eqs[0]]).ok();
    for r in 0..nrows {
        if !mask[r] {
            continue;
        }
        let Some(xr) = manova_design_row(&fit, &ds, r) else {
            continue;
        };
        let xb = |e: usize| -> f64 { (0..p).map(|a| xr[a] * fit.b[a][e]).sum() };
        let val = match mode {
            "xb" => xb(eqs[0]),
            "residuals" => {
                let Some(dc) = dep_col else { continue };
                let Some(yv) = ds.rows[r][dc].as_number() else { continue };
                yv - xb(eqs[0])
            }
            "stdp" => {
                let e = eqs[0];
                let mut q = 0.0;
                for a in 0..p {
                    for bb in 0..p {
                        q += xr[a] * fit.vcov[e * p + a][e * p + bb] * xr[bb];
                    }
                }
                q.max(0.0).sqrt()
            }
            "difference" => xb(eqs[0]) - xb(eqs[1]),
            "stddp" => {
                let (e1, e2) = (eqs[0], eqs[1]);
                let mut q = 0.0;
                for a in 0..p {
                    for bb in 0..p {
                        let cov = fit.vcov[e1 * p + a][e1 * p + bb]
                            + fit.vcov[e2 * p + a][e2 * p + bb]
                            - fit.vcov[e1 * p + a][e2 * p + bb]
                            - fit.vcov[e2 * p + a][e1 * p + bb];
                        q += xr[a] * cov * xr[bb];
                    }
                }
                q.max(0.0).sqrt()
            }
            _ => xb(eqs[0]),
        };
        out[r] = Cell::Number(val);
    }
    put_variable(interp, &newvars[0], VariableType::Float, out)?;
    Ok(())
}

pub(super) fn exec_mv_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let cmd = match interp.e_results.get("cmd") {
        Some(Cell::String(c)) => c.clone(),
        _ => String::new(),
    };
    let (main, options) = split_comma(rest.trim());
    let (sub, _after) = split_word(main.trim());
    let sub_low = sub.to_ascii_lowercase();
    match cmd.as_str() {
        "discrim" | "candisc" => super::mv_discrim::exec_discrim_estat(interp, rest, quiet),
        "ca" | "camat" => super::mv_ca::exec_ca_estat(interp, rest, quiet),
        "mca" => super::mv_ca::exec_mca_estat(interp, rest, quiet),
        "mds" | "mdslong" | "mdsmat" => super::mv_mds::exec_mds_estat(interp, rest, quiet),
        "factor" => super::mv_factor::exec_factor_estat(interp, rest, quiet),
        "pca" => {
            let fit = interp.mv_state.last_pca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let c = interp.e_matrices.get("C").map(stata_to_mat).unwrap_or_else(|| eye(fit.names.len()));
            let corr = covariance_to_corr(&c);
            let p = fit.names.len();
            let f = fit.f_retained.min(p);
            let loadings_mat = |cnorm: &str| -> Mat {
                let mut l = zeros(p, f);
                for i in 0..p {
                    for k in 0..f {
                        let sc = match cnorm {
                            "eigen" => fit.evals[k].max(0.0).sqrt(),
                            "inveigen" => 1.0 / fit.evals[k].max(1e-30).sqrt(),
                            _ => 1.0,
                        };
                        l[i][k] = fit.evecs[i][k] * sc;
                    }
                }
                l
            };
            interp.r_results.clear();
            interp.r_matrices.clear();
            if sub_low.starts_with("vce") || sub_low == "vc" {
                let v = interp.e_matrices.get("V").cloned()
                    .ok_or_else(|| rc_err(321, "VCE not computed; specify vce(normal) with pca"))?;
                if !quiet {
                    println!("Covariance matrix of the estimates (normal-theory VCE, {}x{})", v.rows, v.cols);
                }
                interp.r_matrices.insert("V".to_string(), v);
                return Ok(());
            }
            if sub_low.starts_with("loading") || sub_low == "load" || sub_low == "l" {
                let cnorm = split_option_tokens(options)
                    .iter()
                    .find_map(|o| parse_paren_option(o, &["cnorm", "cnor"]))
                    .map(|s| s.trim().to_ascii_lowercase())
                    .unwrap_or_else(|| "unit".to_string());
                let l = loadings_mat(&cnorm);
                let cnames: Vec<String> = (1..=f).map(|k| format!("Comp{k}")).collect();
                if !quiet {
                    println!("Principal component loadings (cnorm({cnorm}))");
                    println!();
                    print!("               Variable");
                    for cn in &cnames { print!("   {:>8}", cn); }
                    println!();
                    for i in 0..p {
                        print!("  {:>18}", fit.names[i]);
                        for k in 0..f { print!("   {:>8.4}", l[i][k]); }
                        println!();
                    }
                }
                interp.r_matrices.insert("A".to_string(), with_names(to_stata(p, f, &l), &fit.names, &cnames));
                return Ok(());
            }
            if sub_low.starts_with("resid") {
                let l = loadings_mat("eigen");
                let mut res = c.clone();
                for i in 0..p {
                    for j in 0..p {
                        let fitv: f64 = (0..f).map(|k| l[i][k] * l[j][k]).sum();
                        res[i][j] -= fitv;
                    }
                }
                if !quiet {
                    println!("Residuals");
                    print!("               Variable");
                    for j in 0..p { print!("{:>10}", fit.names[j]); }
                    println!();
                    for i in 0..p {
                        print!("  {:>18}", fit.names[i]);
                        for j in 0..p { print!(" {:>9.4}", res[i][j]); }
                        println!();
                    }
                }
                interp.r_matrices.insert("residual".to_string(), with_names(to_stata(p, p, &res), &fit.names, &fit.names));
                return Ok(());
            }
            if sub_low.starts_with("smc") {
                let smc = smc_from_corr(&corr);
                if !quiet {
                    println!("Squared multiple correlations of the variables");
                    println!();
                    println!("  Variable            SMC");
                    for i in 0..p {
                        println!("  {:>16}  {:>8.4}", fit.names[i], smc[i]);
                    }
                }
                interp.r_matrices.insert("smc".to_string(), with_names(to_stata(1, p, &[smc]), &["".to_string()], &fit.names));
                return Ok(());
            }
            if sub_low.starts_with("anti") {
                let (acov, acorr) = super::mv_factor::compute_anti_image(&corr);
                if !quiet && !options.to_ascii_lowercase().contains("nocov") {
                    println!("Anti-image covariance matrix");
                    for i in 0..p {
                        print!("  {:>14}", fit.names[i]);
                        for j in 0..p { print!(" {:>8.4}", acov[i][j]); }
                        println!();
                    }
                }
                if !quiet && !options.to_ascii_lowercase().contains("nocorr") {
                    println!("Anti-image correlation matrix");
                    for i in 0..p {
                        print!("  {:>14}", fit.names[i]);
                        for j in 0..p { print!(" {:>8.4}", acorr[i][j]); }
                        println!();
                    }
                }
                interp.r_matrices.insert("acov".to_string(), with_names(to_stata(p, p, &acov), &fit.names, &fit.names));
                interp.r_matrices.insert("acorr".to_string(), with_names(to_stata(p, p, &acorr), &fit.names, &fit.names));
                return Ok(());
            }
            if sub_low.starts_with("kmo") {
                let (per_var, overall) = super::mv_factor::compute_kmo(&corr);
                if !quiet {
                    println!("Kaiser-Meyer-Olkin measure of sampling adequacy");
                    println!();
                    for i in 0..p {
                        println!("  {:>16}  {:>8.4}", fit.names[i], per_var[i]);
                    }
                    println!("  {:>16}  {:>8.4}", "Overall", overall);
                }
                interp.r_results.insert("kmo".to_string(), Cell::Number(overall));
                interp.r_matrices.insert("kmow".to_string(), with_names(to_stata(1, p, &[per_var]), &["".to_string()], &fit.names));
                return Ok(());
            }
            if sub_low.starts_with("rotatecompare") || sub_low.starts_with("rotationcompare") {
                if !quiet {
                    println!("Rotation comparison");
                    if let Some(ref rl) = fit.rot_l {
                        for i in 0..p {
                            print!("  {:>14}", fit.names[i]);
                            for k in 0..f { print!(" {:>8.4}", fit.evecs[i][k]); }
                            print!("  |");
                            for k in 0..rl[i].len() { print!(" {:>8.4}", rl[i][k]); }
                            println!();
                        }
                    } else {
                        println!("(no rotated solution available)");
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("summar") || sub_low == "sum" {
                if !quiet {
                    println!("Principal components/{}", if fit.correlation { "correlation" } else { "covariance" });
                    println!("  Number of obs    = {}", fit.n_obs);
                    println!("  Number of comp.  = {}", f);
                    println!("  Trace            = {:.6}", fit.trace);
                    println!("  Rho              = {:.4}", fit.rho);
                }
                return Ok(());
            }
            Err(format!("estat {sub} is not valid after pca"))
        }
        "canon" => {
            let fit = interp.mv_state.last_canon.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let r = fit.cancorr.len();
            if sub_low.starts_with("loading") || sub_low == "load" || sub_low == "l" {
                let p = fit.u_names.len();
                let q = fit.v_names.len();
                let cnames: Vec<String> = (1..=r).map(|k| format!("{k}")).collect();
                // Copy canonical loading matrices from e() into r() as Stata 19 does.
                interp.r_results.clear();
                interp.r_matrices.clear();
                for key in ["canload11", "canload22", "canload12", "canload21"] {
                    if let Some(sm) = interp.e_matrices.get(key) {
                        interp.r_matrices.insert(key.to_string(), sm.clone());
                    }
                }
                if !quiet {
                    println!("Canonical loadings for variable list 1");
                    print_canon_matrix(&fit.u_names, &fit.u_loadings);
                    println!();
                    println!("Canonical loadings for variable list 2");
                    print_canon_matrix(&fit.v_names, &fit.v_loadings);
                    if let Some(c12) = interp.r_matrices.get("canload12") {
                        println!();
                        println!("Correlation between variable list 1 and canonical variates from list 2");
                        print_canon_matrix(&fit.u_names, &stata_to_mat(c12));
                    }
                    if let Some(c21) = interp.r_matrices.get("canload21") {
                        println!();
                        println!("Correlation between variable list 2 and canonical variates from list 1");
                        print_canon_matrix(&fit.v_names, &stata_to_mat(c21));
                    }
                }
                let _ = (p, q, cnames);
                return Ok(());
            }
            if sub_low.starts_with("correlation") || sub_low.starts_with("corr") || sub_low == "cor" {
                if !quiet {
                    println!("Correlations between canonical variates");
                    print!("{:>12}", "");
                    for k in 0..r { print!("   U{:>8}", k + 1); }
                    for k in 0..r { print!("   V{:>8}", k + 1); }
                    println!();
                    for k in 0..r {
                        print!("{:>10} U{}", "", k + 1);
                        for j in 0..r { print!(" {:>10.4}", if j == k { 1.0 } else { 0.0 }); }
                        for j in 0..r { print!(" {:>10.4}", if j == k { fit.cancorr[k] } else { 0.0 }); }
                        println!();
                    }
                    for k in 0..r {
                        print!("{:>10} V{}", "", k + 1);
                        for j in 0..r { print!(" {:>10.4}", if j == k { fit.cancorr[k] } else { 0.0 }); }
                        for j in 0..r { print!(" {:>10.4}", if j == k { 1.0 } else { 0.0 }); }
                        println!();
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("rotate") {
                let opt_low = options.to_ascii_lowercase();
                let mat_key = if opt_low.contains("std") {
                    "stdcoef_var1"
                } else if opt_low.contains("load") {
                    "canload11"
                } else {
                    "rawcoef_var1"
                };
                if let Some(sm) = interp.e_matrices.get(mat_key).cloned() {
                    let tmp_name = "__canon_rot_tmp".to_string();
                    interp.matrices.insert(tmp_name.clone(), sm);
                    let res = super::mv_cmds::exec_rotatemat_cmd(interp, &format!("{tmp_name}, varimax"), quiet);
                    interp.matrices.remove(&tmp_name);
                    return res;
                }
                return Err(rc_err(301, "canonical matrix not found for rotation"));
            }
            Err(format!("estat {sub} is not valid after canon"))
        }
        "procrustes" => {
            let fit = interp.mv_state.last_procrustes.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if sub_low.starts_with("summar") || sub_low == "sum" {
                if !quiet {
                    println!("Estimation sample summary (procrustes, N = {})", fit.n_obs);
                    println!("    {:>14} {:>12}", "Variable", "Mean");
                    for (nm, &m) in fit.y_names.iter().zip(&fit.y_means) {
                        println!("    {:>14} {:>12.5}", nm, m);
                    }
                    for (nm, &m) in fit.x_names.iter().zip(&fit.x_means) {
                        println!("    {:>14} {:>12.5}", nm, m);
                    }
                    println!("  Procrustes P = {:.4}  SS = {:.4}  RSS = {:.4}  RMSE = {:.4}", fit.m2, fit.sumofsquares, fit.sumofsquarederror, fit.rmse);
                }
                return Ok(());
            }
            if sub_low.starts_with("compare") {
                if !quiet {
                    println!("Comparison of Procrustes fit statistics ({})", fit.trans_type);
                    println!("  Procrustes P = {:.4}, RMSE = {:.4}, rho = {:.4}", fit.m2, fit.rmse, fit.rho);
                }
                return Ok(());
            }
            if sub_low == "mvreg" {
                // Multivariate regression table corresponding to the Procrustes fit Y ~ c + X * (rho * A)
                let ny = fit.y_names.len();
                let nx = fit.x_names.len();
                let k_df = nx + if fit.noconstant { 0 } else { 1 };
                let df_r = (fit.n_obs.saturating_sub(k_df)).max(1) as f64;
                if !quiet {
                    println!("Procrustes multivariate regression (N = {})", fit.n_obs);
                    println!("  {:>14} {:>8} {:>10} {:>10}", "Equation", "Parms", "RMSE", "R-sq");
                    for j in 0..ny {
                        let ss: f64 = (0..fit.n_obs).map(|i| fit.y_centered[i][j].powi(2)).sum();
                        let rss: f64 = (0..fit.n_obs)
                            .map(|i| {
                                let yij = fit.y_centered[i][j] + fit.y_means[j];
                                (yij - fit.y_fitted[i][j]).powi(2)
                            })
                            .sum();
                        let r2 = if ss > 0.0 { 1.0 - rss / ss } else { 0.0 };
                        println!("  {:>14} {:>8} {:>10.4} {:>10.4}", fit.y_names[j], k_df, (rss / df_r).sqrt(), r2);
                    }
                    println!("  Coefficients (rho * A):");
                    for a in 0..nx {
                        print!("  {:>14}", fit.x_names[a]);
                        for j in 0..ny {
                            print!(" {:>10.4}", fit.rho * fit.t[a][j]);
                        }
                        println!();
                    }
                    if !fit.noconstant {
                        print!("  {:>14}", "_cons");
                        for j in 0..ny {
                            print!(" {:>10.4}", fit.c_vec[j]);
                        }
                        println!();
                    }
                }
                return Ok(());
            }
            Err(format!("estat {sub} is not valid after procrustes"))
        }
        _ => Err(format!("estat {sub} is not implemented for {cmd}")),
    }
}
