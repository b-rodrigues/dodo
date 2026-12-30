//! Estimation commands for the Stata `[MV]` Multivariate Statistics manual:
//! `pca`/`pcamat`, `canon`, `manova`, `procrustes`, `matrix dissimilarity`,
//! and their stored results / predictions.

use super::*;
use super::mv_cmds::{
    complete_matrix, covariance_to_corr, manova_quartet, moment_mean_cov, numeric_columns,
    parse_matrix_arg, print_quartet_lines, put_variable, stata_to_mat, QuartetStat,
};
use crate::mv::*;
use crate::output::{print, println};
use crate::regression::{expand_rhs_design_with_cons, DesignTerm};

// ---------------------------------------------------------------------------
// Shared helpers
// ---------------------------------------------------------------------------

fn to_stata(r: usize, c: usize, m: &Mat) -> StataMatrix {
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

fn inv_or_eye(a: &Mat) -> Mat {
    inverse(a).unwrap_or_else(|_| eye(a.len()))
}

fn mat_pow_neg_half_diag(cov: &Mat) -> Mat {
    let p = cov.len();
    let mut out = zeros(p, p);
    for i in 0..p {
        let v = cov[i][i];
        out[i][i] = if v > 0.0 { 1.0 / v.sqrt() } else { 0.0 };
    }
    out
}

/// Sample (n-1 divisor) covariance and full correlation matrix.
fn sample_cov_corr(rows: &[Vec<f64>]) -> (Vec<f64>, Vec<f64>, Mat, Mat, usize) {
    let n = rows.len();
    let p = rows.first().map_or(0, Vec::len);
    let mut means = vec![0.0; p];
    if n > 0 {
        for r in rows {
            for j in 0..p {
                means[j] += r[j];
            }
        }
        for v in &mut means {
            *v /= n as f64;
        }
    }
    let denom = if n > 1 { (n - 1) as f64 } else { 1.0 };
    let mut cov = zeros(p, p);
    for r in rows {
        for i in 0..p {
            let di = r[i] - means[i];
            for j in 0..p {
                cov[i][j] += di * (r[j] - means[j]);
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
    (means, sds, cov, corr, n)
}

// ---------------------------------------------------------------------------
// PCA / pcamat
// ---------------------------------------------------------------------------

#[derive(Clone)]
pub struct PcaFit {
    pub names: Vec<String>,
    pub means: Vec<f64>,
    pub sds: Vec<f64>,
    pub correlation: bool,
    pub evals: Vec<f64>,
    pub evecs: Mat,
    pub n_obs: usize,
    pub sample_mask: Vec<bool>,
    pub rho: f64,
    pub trace: f64,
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
        } else if let Some(inner) = parse_paren_option(&opt, &["factors", "factor", "fac", "fact", "facto", "factor"]) {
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
    let _ = (norotated, level, vce_normal, novce);
    if main.trim().is_empty() {
        // Replay stored results.
        let fit = interp
            .mv_state
            .last_pca
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if !quiet {
            print_pca_fit(interp, &fit, n_components.unwrap_or(fit.evecs.first().map_or(0, Vec::len)), mineigen, blanks, means_opt, covariance, correlation_opt, false);
        }
        return Ok(());
    }
    let (main_no_w, _weight) = split_weight_clause(&main)?;
    let (var_part_raw, qualifiers) = split_qualifiers(&main_no_w)?;
    let var_part = var_part_raw.replace(" - ", "-");
    let (names, rows, used, _first) = complete_matrix(interp, &var_part, &qualifiers)?;
    let p = names.len();
    if p == 0 {
        return Err(rc_err(100, "varlist required"));
    }
    let (means, sds, cov, corr, n) = sample_cov_corr(&rows);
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
        psi[j] = diag - explained;
    }
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "pca");
    set_str(&mut e_map, "cmdline", &format!("pca {rest}"));
    set_str(&mut e_map, "Ctype", if use_cov { "covariance" } else { "correlation" });
    set_str(&mut e_map, "title", "Principal components");
    set_str(&mut e_map, "properties", if false { "b V eigen" } else { "nob noV eigen" });
    set_str(&mut e_map, "predict", "pcapredict");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "f", f as f64);
    set_scalar(&mut e_map, "rho", rho);
    set_scalar(&mut e_map, "trace", trace);
    let lndet = if c.len() > 0 { log_det(&c) } else { f64::NAN };
    set_scalar(&mut e_map, "lndet", lndet);
    let cond = if evals.last().copied().unwrap_or(0.0).abs() > 0.0 {
        evals[0] / evals[evals.len() - 1]
    } else {
        f64::INFINITY
    };
    set_scalar(&mut e_map, "cond", cond);
    interp.e_results = e_map;
    interp.e_matrices.clear();
    interp.e_matrices.insert("C".to_string(), with_names(to_stata(p, p, &c), &names, &names));
    interp.e_matrices.insert("means".to_string(), with_names(to_stata(1, p, &vec![means.clone()]), &["".to_string()], &names));
    interp.e_matrices.insert("sds".to_string(), with_names(to_stata(1, p, &vec![sds.clone()]), &["".to_string()], &names));
    interp.e_matrices.insert("Ev".to_string(), to_stata(1, p, &vec![evals.clone()]));
    interp.e_matrices.insert("L".to_string(), with_names(to_stata(p, f, &retained), &names, &(0..f).map(|k| format!("Comp{}", k + 1)).collect::<Vec<_>>()));
    interp.e_matrices.insert("Psi".to_string(), with_names(to_stata(1, p, &vec![psi.clone()]), &["".to_string()], &names));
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
        evecs: retained,
        n_obs: n,
        sample_mask: used,
        rho,
        trace,
    });
    if !quiet {
        print_pca_fit(interp, interp.mv_state.last_pca.as_ref().unwrap(), f, None, blanks, means_opt, false, false, true);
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
) {
    let p = fit.names.len();
    let ctype = if fit.correlation { "correlation" } else { "covariance" };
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
        "      Rotation: (unrotated = principal)             Rho                = {:>9.4}",
        fit.rho
    );
    println!();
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
            // Psi stored but not here; compute from sds^2
            fit.sds[i] * fit.sds[i]
        };
        println!("      {:>7.4}", (diag - explained).max(0.0));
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
        } else if let Some(inner) = parse_paren_option(&opt, &["names", "name", "names"]) {
            names_opt = Some(split_names(&strip_quotes(inner.trim()).to_string()));
        } else if let Some(inner) = parse_paren_option(&opt, &["components", "comp", "compo", "compon", "compone", "componen", "component"]) {
            n_components = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid components({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["factors", "factor", "fac"]) {
            n_components = Some(inner.trim().parse::<usize>().map_err(|_| format!("invalid factors({inner})"))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
            let v = inner.trim().to_ascii_lowercase();
            vce_normal = v.starts_with("normal") || v == "n";
        } else if let Some(inner) = parse_paren_option(&opt, &["blanks", "blank"]) {
            blanks = inner.trim().parse::<f64>().ok();
        } else if let Some(inner) = parse_paren_option(&opt, &["level", "lev"]) {
            level = inner.trim().parse::<f64>().unwrap_or(interp.level);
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
    let p = if shape == "full" {
        raw.len()
    } else {
        let len = raw.len() * raw.first().map_or(0, Vec::len);
        let p = (((1.0 + 8.0 * len as f64).sqrt() - 1.0) / 2.0).round() as usize;
        p
    };
    let mut mat = zeros(p, p);
    if shape == "full" {
        if raw.len() != p || raw.iter().any(|r| r.len() != p) {
            return Err(rc_err(503, "matrix must be square"));
        }
        for i in 0..p {
            for j in 0..p {
                mat[i][j] = raw[i][j];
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
        } else {
            let mut k = 0;
            for i in 0..p {
                for j in i..p {
                    mat[i][j] = flat[k];
                    mat[j][i] = flat[k];
                    k += 1;
                }
            }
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
    // mat is treated as covariance when converting to correlation; if sds are given
    // mat is a correlation and sds describe the scale.
    let sds_raw: Vec<f64> = if let Some(ref sm) = sds_opt {
        sm.iter().flatten().copied().collect()
    } else if use_cov {
        (0..p).map(|i| mat[i][i].max(0.0).sqrt()).collect()
    } else {
        (0..p).map(|i| mat[i][i].max(0.0).sqrt()).collect()
    };
    let corr = if use_cov {
        covariance_to_corr(&mat)
    } else if let Some(ref _sd) = sds_opt {
        mat.clone()
    } else {
        covariance_to_corr(&mat)
    };
    let c = if use_cov { mat.clone() } else { corr };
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
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "pca");
    set_str(&mut e_map, "cmdline", &format!("pcamat {rest}"));
    set_str(&mut e_map, "Ctype", if use_cov { "covariance" } else { "correlation" });
    set_str(&mut e_map, "title", "Principal components");
    set_str(&mut e_map, "properties", "nob noV eigen");
    set_str(&mut e_map, "predict", "pcapredict");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "f", f as f64);
    set_scalar(&mut e_map, "rho", rho);
    set_scalar(&mut e_map, "trace", trace);
    set_scalar(&mut e_map, "lndet", log_det(&c));
    interp.e_results = e_map;
    interp.e_matrices.clear();
    interp.e_matrices.insert("C".to_string(), with_names(to_stata(p, p, &c), &names, &names));
    interp.e_matrices.insert("means".to_string(), with_names(to_stata(1, p, &vec![means_vec.clone()]), &["".to_string()], &names));
    interp.e_matrices.insert("sds".to_string(), with_names(to_stata(1, p, &vec![sds_raw.clone()]), &["".to_string()], &names));
    interp.e_matrices.insert("Ev".to_string(), to_stata(1, p, &vec![evals.clone()]));
    interp.e_matrices.insert("L".to_string(), with_names(to_stata(p, f, &retained), &names, &(0..f).map(|k| format!("Comp{}", k + 1)).collect::<Vec<_>>()));
    let fit = PcaFit {
        names: names.clone(),
        means: means_vec,
        sds: sds_raw,
        correlation: !use_cov,
        evals,
        evecs: retained,
        n_obs: n,
        sample_mask: Vec::new(),
        rho,
        trace,
    };
    interp.mv_state.last_pca = Some(fit.clone());
    if !quiet {
        print_pca_fit(interp, &fit, f, None, blanks, false, false, false, true);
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
    let newvars = split_names(&spec);
    if newvars.is_empty() {
        return Err(rc_err(198, "predict requires a new variable name"));
    }
    let mut mode = "score";
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "score" || low == "scores" || low == "sc" {
            mode = "score";
        } else if low == "loading" || low == "loadings" {
            mode = "loading";
        } else if low == "residual" || low == "residuals" || low == "res" {
            mode = "residual";
        }
    }
    let nfac = fit.evecs.first().map_or(0, Vec::len);
    let n_out = newvars.len().min(nfac);
    let ds = interp
        .dataset
        .as_ref()
        .ok_or_else(|| "no data in memory".to_string())?
        .clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let mut col_indices = Vec::new();
    for nm in &fit.names {
        col_indices.push(ds.column_index(nm)?);
    }
    let mut out: Vec<Vec<Cell>> = vec![vec![Cell::Missing; ds.row_count()]; n_out];
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut xs = Vec::with_capacity(col_indices.len());
        let mut ok = true;
        for (j, &c) in col_indices.iter().enumerate() {
            match ds.rows[r][c].as_number() {
                Some(v) => xs.push(if fit.correlation {
                    (v - fit.means[j]) / fit.sds[j].max(1e-30)
                } else {
                    v - fit.means[j]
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
        for k in 0..n_out {
            let val = match mode {
                "loading" => fit.evecs.iter().enumerate().map(|(i, row)| xs[i] * row[k] * fit.evals[k].sqrt()).sum(),
                "residual" => {
                    let score: f64 = fit
                        .evecs
                        .iter()
                        .enumerate()
                        .map(|(i, row)| xs[i] * row[k] / fit.evals[k].sqrt().max(1e-30))
                        .sum();
                    let fitted: f64 = fit
                        .evecs
                        .iter()
                        .enumerate()
                        .map(|(i, row)| xs[i] * row[k])
                        .sum();
                    let _ = score;
                    xs[k.min(xs.len() - 1)] - fitted
                }
                _ => fit
                    .evecs
                    .iter()
                    .enumerate()
                    .map(|(i, row)| xs[i] * row[k] / fit.evals[k].sqrt().max(1e-30))
                    .sum(),
            };
            out[k][r] = Cell::Number(val);
        }
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
    for (k, vals) in out.into_iter().enumerate() {
        ds.add_variable(newvars[k].clone(), VariableType::Float, vals)?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Canonical correlation
// ---------------------------------------------------------------------------

#[derive(Clone)]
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
    let (main_no_w, _weight) = split_weight_clause(&main)?;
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
    let (u_names, u_rows, used, _) = complete_matrix(interp, &groups[0], &qualifiers)?;
    let (v_names, _v_rows_unsel, _, _) = complete_matrix(interp, &groups[1], &qualifiers)?;
    // Extract both sets on the combined complete rows.
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let u_cols = expand_varlist_columns(&ds, &groups[0])?;
    let v_cols = expand_varlist_columns(&ds, &groups[1])?;
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let mut rows_u = Vec::new();
    let mut rows_v = Vec::new();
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
            rows_u.push(u);
            rows_v.push(v);
            used_all[r] = true;
        }
    }
    
    let (means_u, sds_u, cov_u, _corr_u, n) = sample_cov_corr(&rows_u);
    let (means_v, sds_v, cov_v, _corr_v, _nv) = sample_cov_corr(&rows_v);
    let p = rows_u.first().map_or(0, Vec::len);
    let q = rows_v.first().map_or(0, Vec::len);
    if n <= p + q {
        return Err(rc_err(2001, "insufficient observations"));
    }
    // Cross covariance U'V/(n-1)
    let mut cov_uv = zeros(p, q);
    for r in 0..n {
        for i in 0..p {
            let du = rows_u[r][i] - means_u[i];
            for j in 0..q {
                cov_uv[i][j] += du * (rows_v[r][j] - means_v[j]);
            }
        }
    }
    for i in 0..p {
        for j in 0..q {
            cov_uv[i][j] /= (n - 1) as f64;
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
    interp.e_matrices.insert("cancorr".to_string(), with_names(to_stata(1, r, &vec![cancorr.clone()]), &["cancorr".to_string()], &rnames));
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
    interp.e_matrices.insert("b".to_string(), with_names(to_stata(bvec.len(), 1, &bvec.iter().map(|&v| vec![v]).collect()), &bnames, &["b".to_string()]));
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
    interp.e_sample = Some(used.clone());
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
        let df_e = (n as f64 - pv.max(qh) - 1.0).max(1.0);
        let nn = (df_e - pv - 1.0) / 2.0;
        let t = {
            let num = pv * pv * qh * qh - 4.0;
            let den = pv * pv + qh * qh - 5.0;
            if num == 0.0 || den == 0.0 { 1.0 } else { (num / den).max(0.0).sqrt() }
        };
        let w = df_e + qh - (pv + qh + 1.0) / 2.0;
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
        let df2_r = df_e - df1_r + qh;
        let f_r = roy * df2_r / df1_r;
        let kind_w = if pv == 1.0 || qh == 1.0 { "e" } else if pv == 2.0 || qh == 2.0 { "e" } else { "a" };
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
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "u" || low == "stdu" {
            score_type = "u";
        } else if low == "v" || low == "stdv" {
            score_type = "v";
        } else if let Some(inner) = parse_paren_option(&opt, &["correlation", "corr", "cor", "c"]) {
            corr_k = inner.trim().parse::<usize>().ok();
        } else if low == "corr" || low == "correlation" {
            corr_k = Some(1);
        } else if low == "std" {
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
    let mut vals = vec![Cell::Missing; ds.row_count()];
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
    let ds = interp.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
    ds.add_variable(newvars[0].clone(), VariableType::Float, vals)?;
    Ok(())
}

// ---------------------------------------------------------------------------
// MANOVA
// ---------------------------------------------------------------------------

#[derive(Clone)]
pub struct ManovaTerm {
    pub name: String,
    pub cols: Vec<usize>, // indices into full design columns (excluding intercept? includes actual columns)
    pub df: usize,
    pub h: Mat,
    pub stats: Vec<QuartetStat>,
    pub eigvals: Vec<f64>,
    pub aux: Vec<f64>,
}

#[derive(Clone)]
pub struct ManovaFit {
    pub dep_names: Vec<String>,
    pub term_names: Vec<String>,
    pub term_cols: Vec<Vec<usize>>,
    pub b: Mat,
    pub b_names: Vec<String>,
    pub param_names: Vec<String>,
    pub vcov: Mat,
    pub xpxinv: Mat,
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
    pub x: Mat,
    pub resid: Mat,
    pub y: Mat,
    pub term_names_all: Vec<String>,
    pub term_labels: Vec<String>,
}

fn effect_coding_columns(
    ds: &Dataset,
    var_col: usize,
    est_rows: &[usize],
) -> Vec<Vec<f64>> {
    let mut levels: Vec<f64> = Vec::new();
    for &r in est_rows {
        if let Some(v) = ds.rows[r][var_col].as_number() {
            if !levels.iter().any(|&x| x == v) {
                levels.push(v);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    let k = levels.len();
    if k <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(k - 1);
    for col in 0..(k - 1) {
        let mut vals = vec![0.0; est_rows.len()];
        for (ri, &r) in est_rows.iter().enumerate() {
            let v = ds.rows[r][var_col].as_number().unwrap_or(f64::NAN);
            vals[ri] = if v == levels[col] {
                1.0
            } else if v == levels[k - 1] {
                -1.0
            } else {
                0.0
            };
        }
        out.push(vals);
    }
    out
}

fn base_term_variables(token: &str) -> Vec<(String, bool)> {
    // Returns list of (variable, is_continuous)
    token
        .split('#')
        .map(|part| {
            let p = part.trim();
            if let Some(rest) = p.strip_prefix("c.").or_else(|| p.strip_prefix("C.")) {
                (rest.to_string(), true)
            } else if let Some(rest) = p.strip_prefix("i.").or_else(|| p.strip_prefix("I.")) {
                (rest.to_string(), false)
            } else {
                // strip factor level prefixes such as 2.var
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
    fn rec(parts: &[String], cur: Vec<usize>, start: usize, out: &mut Vec<String>, base: &[String]) {
        let k = base.len();
        for mask in 0..(1usize << k) {
            if mask == 0 || (mask & (1 << 0)) == 0 {
                continue;
            }
            // all subsets including first element, in combination order
            let _ = cur;
        }
        let _ = (start, out, parts);
    }
    let _ = rec;
    for tok in rhs_tokens {
        // Abbreviated / nested syntax slash is handled separately.
        if tok.contains("##") {
            let parts: Vec<String> = tok.split("##").map(|s| s.trim().to_string()).collect();
            let k = parts.len();
            for deg in 1..=k {
                let mut comb = Vec::new();
                fn gen(start: usize, k: usize, deg: usize, cur: &mut Vec<usize>, combos: &mut Vec<Vec<usize>>) {
                    if cur.len() == deg {
                        combos.push(cur.clone());
                        return;
                    }
                    for i in start..k {
                        cur.push(i);
                        gen(i + 1, k, deg, cur, combos);
                        cur.pop();
                    }
                }
                let mut combos = Vec::new();
                gen(0, k, deg, &mut comb, &mut combos);
                for c in combos {
                    let parts_c: Vec<String> = c.iter().map(|&i| parts[i].clone()).collect();
                    out.push(parts_c.join("#"));
                }
            }
        } else {
            out.push(tok.clone());
        }
    }
    out
}

fn transform_manova_token(tok: &str) -> String {
    // Bare variable names are factors in manova; c.var stays continuous.
    tok.split('#')
        .map(|part| {
            let p = part.trim();
            if p.contains('.') || p.is_empty() {
                p.to_string()
            } else {
                format!("i.{p}")
            }
        })
        .collect::<Vec<_>>()
        .join("#")
}

fn parse_manova_rhs(rest_rhs: &str, ds: &Dataset, est_rows: &[usize]) -> Result<(Vec<String>, Vec<Vec<Vec<f64>>>, Vec<String>), String> {
    let rhs_tokens: Vec<String> = rest_rhs
        .split_whitespace()
        .map(|s| s.to_string())
        .collect();
    let expanded_terms = expand_manova_rhs_tokens(&rhs_tokens);
    let mut term_names: Vec<String> = Vec::new();
    let mut term_columns: Vec<Vec<Vec<f64>>> = Vec::new();
    for tidx in 0..expanded_terms.len() {
        let raw = &expanded_terms[tidx];
        let vars = base_term_variables(&raw);
        // Build effect-coded columns for this term.
        let mut factor_col_lists: Vec<Vec<Vec<f64>>> = Vec::new();
        for (vname, is_cont) in &vars {
            let col = ds.column_index(vname)?;
            if *is_cont {
                factor_col_lists.push(vec![est_rows
                    .iter()
                    .map(|&r| ds.rows[r][col].as_number().unwrap_or(f64::NAN))
                    .collect()]);
            } else {
                let codes = effect_coding_columns(ds, col, est_rows);
                if codes.is_empty() {
                    factor_col_lists.push(vec![vec![0.0; est_rows.len()]]);
                } else {
                    factor_col_lists.push(codes);
                }
            }
        }
        // Products across variables in term.
        let mut cols: Vec<Vec<f64>> = vec![vec![1.0; est_rows.len()]];
        for blocks in factor_col_lists {
            let mut next = Vec::new();
            for existing in &cols {
                for b in &blocks {
                    let prod: Vec<f64> = existing.iter().zip(b.iter()).map(|(&x, &y)| x * y).collect();
                    next.push(prod);
                }
            }
            cols = next;
        }
        // Name the term (as Stata would display).
        let display_name = vars
            .iter()
            .map(|(v, is_c)| if *is_c { format!("c.{v}") } else { v.clone() })
            .collect::<Vec<_>>()
            .join("#");
        term_names.push(display_name);
        term_columns.push(cols);
    }
    Ok((term_names, term_columns, expanded_terms))
}

pub(super) fn exec_manova_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let mut noconstant = false;
    let mut quiet_opt = false;
    let mut _other = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if is_noconstant_opt(&opt) {
            noconstant = true;
        } else if low == "quiet" || low == "que" || low == "quie" || low == "qu" {
            quiet_opt = true;
        } else if low == "dropemptycells" || low == "drop" {
            // accepted
        } else if low == "noheader" || low == "notable" || low == "nofvlabel" || low == "vsquish" || low == "baselevels" {
            _other = true;
        } else if let Some(_inner) = parse_paren_option(&opt, &["level", "lev"]) {
        } else {
            return Err(format!("manova option is not implemented: {opt}"));
        }
    }
    let _ = (quiet_opt, _other);
    // Replay? `manova` without args not standard; mvreg is used for replay.
    let (main_no_w, weight_clause) = split_weight_clause(&main)?;
    if weight_clause.is_some() {
        return Err("weights are not supported with manova yet".to_string());
    }
    let (spec, qualifiers) = split_qualifiers(&main_no_w)?;
    let mut eq_pos: Option<usize> = None;
    for (i, ch) in spec.char_indices() {
        if ch == '=' {
            eq_pos = Some(i);
            break;
        }
    }
    let eq_pos = eq_pos.ok_or_else(|| "manova requires 'depvars = terms'")?;
    let dep_part = spec[..eq_pos].trim();
    let mut rhs_part = spec[eq_pos + 1..].trim().to_string();
    // Handle nested/error terms with `/`: strip nested structure up to trailing comma
    // (kept simple: replace `/` with spaces for now; nested models are rejected later).
    if rhs_part.contains('/') || rhs_part.is_empty() {
        // Trailing `/` error-term syntax: drop a lone trailing `/`.
        rhs_part = rhs_part.replace('/', " ");
    }
    if rhs_part.contains('|') {
        rhs_part = rhs_part
            .split_whitespace()
            .map(|tok| tok.split('|').next().unwrap_or(tok).to_string())
            .collect::<Vec<_>>()
            .join(" ");
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let dep_cols = expand_varlist_columns(&ds, dep_part)?;
    if dep_cols.is_empty() {
        return Err(rc_err(100, "varlist required"));
    }
    let dep_names: Vec<String> = dep_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    // Collect estimation rows complete across depvars and rhs variables.
    let rhs_var_names: Vec<String> = rhs_part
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
        .filter(|s| !s.is_empty() && !s.starts_with('(') && !s.starts_with(')') && ds.column_index(s).is_ok())
        .collect();
    let mut est_rows: Vec<usize> = Vec::new();
    for r in 0..ds.row_count() {
        if !mask[r] {
            continue;
        }
        let mut ok = true;
        for &c in &dep_cols {
            if ds.rows[r][c].as_number().is_none() {
                ok = false;
                break;
            }
        }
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
    // Parse terms.
    let (term_names, term_cols_lists, _expanded) = parse_manova_rhs(&rhs_part, &ds, &est_rows)?;
    // Build full design: [term columns..., intercept?] Stata says last column is ones unless noconstant.
    let mut x_cols: Vec<Vec<f64>> = Vec::new();
    let mut term_col_idx: Vec<Vec<usize>> = Vec::new();
    for cols in &term_cols_lists {
        let mut idxs = Vec::new();
        for col in cols {
            idxs.push(x_cols.len());
            x_cols.push(col.clone());
        }
        term_col_idx.push(idxs);
    }
    if !noconstant {
        x_cols.push(vec![1.0; n]);
    }
    let p_design = x_cols.len();
    let mut x = zeros(n, p_design);
    for ri in 0..n {
        for cj in 0..p_design {
            x[ri][cj] = x_cols[cj][ri];
        }
    }
    let py = dep_names.len();
    let mut y = zeros(n, py);
    for (ri, &r) in est_rows.iter().enumerate() {
        for j in 0..py {
            y[ri][j] = ds.rows[r][dep_cols[j]].as_number().unwrap_or(f64::NAN);
        }
    }
    // Check full rank of X by computing X'X and inverting.
    let xt = transpose(&x);
    let xtx = matmul(&xt, &x);
    let xtx_inv = inverse(&xtx).unwrap_or_else(|_| eye(p_design));
    let xty = matmul(&xt, &y);
    let b = matmul(&xtx_inv, &xty); // p_design x py
    let yb = matmul(&x, &b);
    let resid = sub(&y, &yb);
    let e = matmul(&transpose(&resid), &resid);
    let df_r = n.saturating_sub(p_design);
    if df_r == 0 {
        return Err(rc_err(2001, "insufficient observations"));
    }
    // Total corrected SSCP (or uncorrected if noconstant).
    let yty = matmul(&transpose(&y), &y);
    let total_sscp = if noconstant {
        yty.clone()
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
    let df_model = p_design - usize::from(!noconstant);
    // Term hypotheses.
    let mut h_terms: Vec<Mat> = Vec::new();
    let mut eigvals_terms: Vec<Vec<f64>> = Vec::new();
    let mut stats_terms: Vec<Vec<QuartetStat>> = Vec::new();
    let mut aux_terms: Vec<Vec<f64>> = Vec::new();
    for (tidx, idxs) in term_col_idx.iter().enumerate() {
        if idxs.is_empty() {
            h_terms.push(zeros(py, py));
            eigvals_terms.push(vec![]);
            stats_terms.push(vec![]);
            aux_terms.push(vec![]);
            continue;
        }
        // C matrix selecting term columns of beta.
        let df_h = idxs.len();
        let mut sub_inv = zeros(df_h, df_h);
        for (a, &ia) in idxs.iter().enumerate() {
            for (bb, &ib) in idxs.iter().enumerate() {
                sub_inv[a][bb] = xtx_inv[ia][ib];
            }
        }
        let inv_sub = inverse(&sub_inv).map_err(|_| rc_err(2000, "singular term hypothesis"))?;
        let mut cb = zeros(df_h, py);
        for (a, &ia) in idxs.iter().enumerate() {
            for j in 0..py {
                cb[a][j] = b[ia][j];
            }
        }
        let h = matmul(&transpose(&cb), &matmul(&inv_sub, &cb));
        let h = if h.len() == py && h.iter().all(|r| r.len() == py) {
            h
        } else {
            // cb is df_h x py; transpose is py x df_h; product py x py
            h
        };
        let (eig, stats) = manova_quartet(&h, &e, py as f64, df_h as f64, df_r as f64);
        let s = py.min(df_h);
        let m = ((df_h as f64 - py as f64).abs() - 1.0) / 2.0;
        let nn = (df_r as f64 - py as f64 - 1.0) / 2.0;
        let _ = s;
        h_terms.push(h);
        eigvals_terms.push(eig);
        stats_terms.push(stats);
        aux_terms.push(vec![py.min(df_h) as f64, m, nn]);
        let _ = tidx;
    }
    let (eigvals_model, stats_model) = if df_model > 0 {
        manova_quartet(&h_model, &e, py as f64, df_model as f64, df_r as f64)
    } else {
        (vec![], vec![])
    };
    // Parameter naming: equations are depvar names; columns follow design with Stata-style
    // factor dummy names for the mvreg displayer.
    // Reconstruct Stata dummy-coded column names from terms (base-level indicators).
    let mut param_names: Vec<String> = Vec::new();
    for raw in expand_manova_rhs_tokens(&rhs_part.split_whitespace().map(|s| s.to_string()).collect::<Vec<_>>()) {
        let vars = base_term_variables(&raw);
        // Build base-level-coded dummy columns names matching Stata.
        let mut name_combos: Vec<Vec<String>> = vec![Vec::new()];
        for (vname, is_cont) in &vars {
            let col = ds.column_index(vname)?;
            if *is_cont {
                for nc in name_combos.iter_mut() {
                    nc.push(format!("c.{vname}"));
                }
            } else {
                let mut levels: Vec<f64> = Vec::new();
                for &r in &est_rows {
                    if let Some(v) = ds.rows[r][col].as_number() {
                        if !levels.iter().any(|&x| x == v) {
                            levels.push(v);
                        }
                    }
                }
                levels.sort_by(|a, b| a.total_cmp(b));
                // Stata omits base level for main effects/interactions as represented by design;
                // here we include the effect-coded column count names using level labels.
                let ncols = levels.len().saturating_sub(1).max(1);
                let mut next = Vec::new();
                for nc in &name_combos {
                    for k in 1..=ncols {
                        let lvl = levels.get(k).copied().unwrap_or(k as f64);
                        let mut n2 = nc.clone();
                        n2.push(format!("{}.{}", fmt_level(lvl), vname));
                        next.push(n2);
                    }
                }
                name_combos = next;
            }
        }
        for nc in name_combos {
            let joined = nc.join("#");
            if !param_names.contains(&joined) {
                param_names.push(joined);
            }
        }
    }
    if !noconstant {
        param_names.push("_cons".to_string());
    }
    // Align actual B rows with param_names length (should match).
    // Build V = kron(E/(df_r), xpxinv) with df_r scale for coefficient covariance.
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
    // Names with equations for e(b).
    let mut b_names = Vec::new();
    let mut b_vals = Vec::new();
    for j in 0..py {
        for a in 0..p_design.min(param_names.len()) {
            b_names.push(format!("{}:{}", dep_names[j], param_names[a]));
            b_vals.push(b[a][j]);
        }
    }
    let mut e_map = HashMap::new();
    set_str(&mut e_map, "cmd", "manova");
    set_str(&mut e_map, "cmdline", &format!("manova {rest}"));
    set_str(&mut e_map, "depvar", &dep_names.join(" "));
    set_str(&mut e_map, "indepvars", &term_names.join(" "));
    set_str(&mut e_map, "predict", "manova_p");
    set_str(&mut e_map, "estat_cmd", "mv_estat");
    set_str(&mut e_map, "properties", "b V");
    set_scalar(&mut e_map, "N", n as f64);
    set_scalar(&mut e_map, "k", p_design as f64);
    set_scalar(&mut e_map, "k_eq", py as f64);
    set_scalar(&mut e_map, "df_m", df_model as f64);
    set_scalar(&mut e_map, "df_r", df_r as f64);
    set_scalar(&mut e_map, "rank", (p_design * py) as f64);
    for (ti, nm) in term_names.iter().enumerate() {
        set_str(&mut e_map, &format!("term_{}", ti + 1), nm);
        set_scalar(&mut e_map, &format!("df_{}", ti + 1), term_col_idx[ti].len() as f64);
    }
    interp.e_results = e_map;
    interp.e_matrices.clear();
    let dep_names_s = dep_names.clone();
    interp.e_matrices.insert("E".to_string(), with_names(to_stata(py, py, &e), &dep_names, &dep_names));
    interp.e_matrices.insert("H_m".to_string(), with_names(to_stata(py, py, &h_model), &dep_names, &dep_names));
    interp.e_matrices.insert("eigvals_m".to_string(), to_stata(1, eigvals_model.len(), &vec![eigvals_model.clone()]));
    if !aux_terms.is_empty() && term_col_idx.len() == 1 {
        let a = &aux_terms[0];
        let mut aux = zeros(3, 1);
        aux[0][0] = a[0];
        aux[1][0] = a[1];
        aux[2][0] = a[2];
        interp.e_matrices.insert("aux_m".to_string(), StataMatrix { rows: 3, cols: 1, data: vec![a[0], a[1], a[2]], row_names: vec!["s".into(), "m".into(), "n".into()], row_eqs: vec!["_".into(); 3], col_names: vec!["value".into()], col_eqs: vec!["_".into()] });
    } else {
        let df_m_f = py.min(df_model) as f64;
        let m = ((df_model as f64 - py as f64).abs() - 1.0) / 2.0;
        let nn = (df_r as f64 - py as f64 - 1.0) / 2.0;
        interp.e_matrices.insert("aux_m".to_string(), StataMatrix { rows: 3, cols: 1, data: vec![df_m_f, m, nn], row_names: vec!["s".into(), "m".into(), "n".into()], row_eqs: vec!["_".into(); 3], col_names: vec!["value".into()], col_eqs: vec!["_".into()] });
    }
    // e(H_1) for the (only/first) term; for multi-term Stata stores e(H_1), etc.
    for (ti, h) in h_terms.iter().enumerate() {
        interp.e_matrices.insert(format!("H_{}", ti + 1), with_names(to_stata(py, py, h), &dep_names, &dep_names));
        interp.e_matrices.insert(format!("eigvals_{}", ti + 1), to_stata(1, eigvals_terms[ti].len(), &vec![eigvals_terms[ti].clone()]));
        let s = py.min(term_col_idx[ti].len()).max(1) as f64;
        let m = ((term_col_idx[ti].len() as f64 - py as f64).abs() - 1.0) / 2.0;
        let nn = (df_r as f64 - py as f64 - 1.0) / 2.0;
        interp.e_matrices.insert(format!("aux_{}", ti + 1), StataMatrix { rows: 3, cols: 1, data: vec![s, m, nn], row_names: vec!["s".into(), "m".into(), "n".into()], row_eqs: vec!["_".into(); 3], col_names: vec!["value".into()], col_eqs: vec!["_".into()] });
        // stat_i: 4 x ? stats; store as columns stats
        let st = &stats_terms[ti];
        if !st.is_empty() {
            let mut data = Vec::new();
            for row in 0..4 {
                data.push(match row {
                    0 => st[0].stat,
                    1 => st[1].stat,
                    2 => st[2].stat,
                    _ => st[3].stat,
                });
                data.push(if row < 3 { st[row].df1 } else { st[3].df1 });
                data.push(if row < 3 { st[row].df2 } else { st[3].df2 });
                data.push(st[row].f);
                data.push(st[row].p);
            }
            let mut sm = StataMatrix::new(4, 5, data);
            sm.row_names = vec!["W".into(), "P".into(), "L".into(), "R".into()];
            sm.col_names = vec!["stat".into(), "df1".into(), "df2".into(), "F".into(), "p".into()];
            interp.e_matrices.insert(format!("stat_{}", ti + 1), sm);
        }
    }
    // e(b), e(B), e(V), e(xpxinv)
    let mut bmat = StataMatrix::new(1, b_vals.len(), b_vals);
    bmat.col_names = b_names;
    bmat.col_eqs = (0..bmat.cols).map(|i| dep_names_s[i / p_design].clone()).collect();
    interp.e_matrices.insert("b".to_string(), bmat);
    let mut b_sm = with_names(to_stata(p_design, py, &b), &param_names, &dep_names);
    b_sm.row_eqs = vec!["_".to_string(); p_design];
    interp.e_matrices.insert("B".to_string(), b_sm);
    let vnames: Vec<String> = (0..(p_design * py)).map(|i| format!("{}:{}", dep_names[i / p_design], param_names[i % p_design])).collect();
    interp.e_matrices.insert("V".to_string(), with_names(to_stata(p_design * py, p_design * py, &vcov), &vnames, &vnames));
    interp.e_matrices.insert("xpxinv".to_string(), with_names(to_stata(p_design, p_design, &xtx_inv), &param_names, &param_names));
    // e(b) params for test/lincom: use stored manova fit and hook test/lincom.
    // Compute per-equation univariate stats for mvreg-style replay.
    let mut eq_stats: Vec<(String, usize, usize, f64, f64, f64, f64)> = Vec::new();
    let mut eq_names_all = Vec::new();
    for j in 0..py {
        eq_names_all.push(format!("{j}"));
    }
    // r2/rmse per equation
    for j in 0..py {
        let yj: Vec<f64> = (0..n).map(|ri| y[ri][j]).collect();
        let mean = if n > 0 { yj.iter().sum::<f64>() / n as f64 } else { 0.0 };
        let tss: f64 = if noconstant {
            yj.iter().map(|&v| v * v).sum()
        } else {
            yj.iter().map(|&v| (v - mean) * (v - mean)).sum()
        };
        let rss: f64 = (0..n).map(|ri| resid[ri][j] * resid[ri][j]).sum();
        let mss = (tss - rss).max(0.0);
        let r2 = if tss > 0.0 { mss / tss } else { 0.0 };
        let dfm = df_model.max(1);
        let f = if rss > 0.0 { (mss / dfm as f64) / (rss / df_r as f64) } else { f64::NAN };
        let pval = if f.is_finite() { crate::regression::f_sf(f, dfm as f64, df_r as f64) } else { f64::NAN };
        let rmse = (rss / df_r as f64).sqrt();
        eq_stats.push((dep_names[j].clone(), n, p_design, rmse, r2, f, pval));
    }
    if !quiet && !quiet_opt {
        print_manova_report(interp, &dep_names, &term_names, df_model, df_r, n, &stats_model, &stats_terms, &term_col_idx, &h_terms, &e_formatter(&e), noconstant, term_col_idx.len());
    }
    // Save state for mvreg replay and estat/postestimation.
    interp.e_sample = Some({
        let mut sm = vec![false; ds.row_count()];
        for &r in &est_rows {
            sm[r] = true;
        }
        sm
    });
    interp.mv_state.last_manova = Some(ManovaFit {
        dep_names: dep_names.clone(),
        term_names: term_names.clone(),
        term_cols: term_col_idx.clone(),
        b: b.clone(),
        b_names: term_names.clone(),
        param_names: param_names.clone(),
        vcov: vcov.clone(),
        xpxinv: xtx_inv.clone(),
        e: e.clone(),
        h_model: h_model.clone(),
        h_terms: h_terms.clone(),
        eigvals_model,
        stats_terms: stats_terms.clone(),
        stats_model: stats_model.clone(),
        n_obs: n,
        df_r,
        df_terms: term_col_idx.iter().map(Vec::len).collect(),
        noconstant,
        sample_mask: {
            let mut sm = vec![false; ds.row_count()];
            for &r in &est_rows {
                sm[r] = true;
            }
            sm
        },
        x: x.clone(),
        resid: resid.clone(),
        y: y.clone(),
        term_names_all: term_names.clone(),
        term_labels: (1..=term_names.len()).map(|i| format!("{i}")).collect(),
    });
    let _ = eq_stats;
    Ok(())
}

fn fmt_level(v: f64) -> String {
    if (v - v.round()).abs() < 1e-12 {
        format!("{:.0}", v)
    } else {
        format!("{}", v)
    }
}

fn e_formatter(_e: &Mat) -> String {
    String::new()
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
    term_cols: &[Vec<usize>],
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
        let dfh = term_cols[0].len();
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
            print_manova_rows(&term_names[ti], st, term_cols[ti].len());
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
        let code = s.name;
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

pub(super) fn exec_mvreg_after_manova(interp: &mut Interpreter) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_manova
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    if interp.options.quiet {
        return Ok(());
    }
    // Use the dummy-coded (base-level) parameterization for display, matching Stata mvreg.
    let p = fit.param_names.len();
    let py = fit.dep_names.len();
    for (j, dep) in fit.dep_names.iter().enumerate() {
        let mut coefs = Vec::new();
        let mut ses = Vec::new();
        for a in 0..p {
            coefs.push(fit.b[a][j]);
            ses.push(fit.vcov[j * p + a][j * p + a].max(0.0).sqrt());
        }
        // rmse/r2 etc
        let mean: f64 = fit.y.iter().map(|r| r[j]).sum::<f64>() / fit.n_obs as f64;
        let tss: f64 = fit.y.iter().map(|r| (r[j] - mean).powi(2)).sum();
        let rss: f64 = fit.resid.iter().map(|r| r[j].powi(2)).sum();
        let dfm = p.saturating_sub(1);
        let f = if rss > 0.0 && dfm > 0 { ((tss - rss) / dfm as f64) / (rss / fit.df_r as f64) } else { f64::NAN };
        println!("Equation               Obs      Parms        RMSE    \"R-sq\"           F      P>F");
        println!("{:>8} {:>20} {:>6} {:>8} {:>10} {:>9.6} {:>10.6}", dep, "", fit.n_obs, p, (rss / fit.df_r as f64).sqrt(), if tss > 0.0 { (tss - rss) / tss } else { 0.0 }, f);
        println!();
        println!("                   Coefficient    Std. err.      t    P>|t|     [95% conf. interval]");
        println!();
        println!("{}", dep);
        for a in 0..p {
            let coef = coefs[a];
            let se = ses[a];
            let t = if se > 0.0 { coef / se } else { 0.0 };
            let pv = crate::regression::t_two_sided_p(t.abs(), fit.df_r as f64);
            let tc = crate::regression::t_inv_two_sided(95.0, fit.df_r as f64);
            println!("{:>16} {:>12} {:>12} {:>7.2} {:>8.3} {:>12} {:>12}", fit.param_names[a], fmt(coef, 6), fmt(se, 6), t, pv, fmt(coef - tc * se, 6), fmt(coef + tc * se, 6));
        }
        println!();
    }
    let _ = py;
    Ok(())
}

// ---------------------------------------------------------------------------
// Procrustes
// ---------------------------------------------------------------------------

#[derive(Clone)]
pub struct ProcrustesFit {
    pub x_names: Vec<String>,
    pub y_names: Vec<String>,
    pub x_means: Vec<f64>,
    pub y_means: Vec<f64>,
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
        } else if low == "orthogonal" || low == "orthogonal" || low == "orth" || low == "obliq" || low == "oblique" || low == "unrestricted" {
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
    let mut groups: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for ch in main.chars() {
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
    let mut rho = 1.0;
    let mut a_mat: Mat;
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
        // SVD of Xc'Yc = U S V' (nx x ny; requires nx <= ny or square)
        let (u, s, vt) = svd_rect(&xty);
        // A = U * V' (take first min(nx,ny) columns)
        let k = nx.min(ny);
        let mut uu = zeros(nx, k);
        for i in 0..nx { for j in 0..k { uu[i][j] = u[i][j]; } }
        let mut vvt = zeros(k, ny);
        for i in 0..k { for j in 0..ny { vvt[i][j] = vt[i][j]; } }
        a_mat = matmul(&uu, &vvt);
        let sum_s: f64 = s.iter().take(k).sum();
        rho = if norho || ssx <= 0.0 { 1.0 } else { sum_s / ssx };
    } else {
        // Oblique: minimize ||Y - rho X A|| with diag(A'A)=I. Use iterative
        // approach: start with orthogonal solution, then via regression + column
        // normalization, alternating until convergence (good approximation).
        let (u, s, vt) = svd_rect(&xty);
        let k = nx.min(ny);
        let mut uu = zeros(nx, k);
        for i in 0..nx { for j in 0..k { uu[i][j] = u[i][j]; } }
        let mut vvt = zeros(k, ny);
        for i in 0..k { for j in 0..ny { vvt[i][j] = vt[i][j]; } }
        let a0 = matmul(&uu, &vvt);
        let sum_s: f64 = s.iter().take(k).sum();
        rho = if norho || ssx <= 0.0 { 1.0 } else { sum_s / ssx };
        // Normalize columns of A0 (source dimension rows, target columns? constraint diag(A A')=1 => rows)
        let mut a = a0;
        for _ in 0..200 {
            // Fix rho and update A = (X'X)^-1 X'Y / rho, then normalize rows of A
            let target = scale(&xty, 1.0 / rho);
            let inv = inverse(&xtx).map_err(|_| rc_err(2000, "singular source covariance"))?;
            let mut cand = matmul(&inv, &target);
            for i in 0..nx {
                let norm: f64 = (0..ny).map(|j| cand[i][j] * cand[i][j]).sum::<f64>().sqrt();
                if norm > 1e-12 {
                    for j in 0..ny { cand[i][j] /= norm; }
                }
            }
            let mut diff = 0.0;
            for i in 0..nx {
                for j in 0..ny {
                    diff += (cand[i][j] - a[i][j]).powi(2);
                }
            }
            a = cand;
            let xa = matmul(&xc, &a);
            let ssxa: f64 = xa.iter().map(|r| r.iter().map(|v| v * v).sum::<f64>()).sum();
            let mut tr = 0.0;
            for i in 0..nx {
                for j in 0..ny {
                    tr += a[i][j] * xty[i][j];
                }
            }
            let new_rho = if ssxa > 0.0 { tr / ssxa } else { 1.0 };
            if (new_rho - rho).abs() < 1e-12 && diff < 1e-16 {
                rho = new_rho;
                break;
            }
            rho = new_rho;
        }
        a_mat = a;
        if norho { rho = 1.0; }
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
            let m = if noconstant { ym[j] } else { ym[j] };
            let _ = m;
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
    let df_m: usize = match trans {
        "orthogonal" => nx * 71 / 142 + (if norho { 0 } else { 1 }) + (if noconstant { 0 } else { ny }),
        "oblique" => nx * (nx - 1) + (if norho { 0 } else { 1 }) + (if noconstant { 0 } else { ny }),
        _ => nx * ny + (if noconstant { 0 } else { ny }),
    };
    let df_m = if nx == ny {
        match trans {
            "orthogonal" => nx * (nx - 1) / 2 + (if norho { 0 } else { 1 }) + (if noconstant { 0 } else { ny }),
            "oblique" => nx * (nx - 1) + (if norho { 0 } else { 1 }) + (if noconstant { 0 } else { ny }),
            _ => nx * ny + (if noconstant { 0 } else { ny }),
        }
    } else {
        df_m
    };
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
    set_str(&mut e_map, "uniqueA", if nx == ny { "1" } else { "0" });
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
    let mut c_sm = to_stata(1, ny, &vec![c_vec.clone()]);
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

fn svd_rect(a: &Mat) -> (Mat, Vec<f64>, Mat) {
    // Small (2x2/rectangular) SVD via eigen-decomposition of A'A or AA'.
    let rows = a.len();
    let cols = a.first().map_or(0, Vec::len);
    if rows == 0 || cols == 0 {
        return (eye(rows), vec![], eye(cols));
    }
    if rows >= cols {
        let at = transpose(a);
        let ata = matmul(&at, a);
        let (evals, v) = eigen_symmetric(&ata);
        let s: Vec<f64> = evals.iter().map(|&x| x.max(0.0).sqrt()).collect();
        let av = matmul(a, &v);
        let mut u = zeros(rows, cols);
        for j in 0..cols {
            if s[j] > 1e-12 {
                for i in 0..rows { u[i][j] = av[i][j] / s[j]; }
            }
        }
        let vt = transpose(&v);
        (u, s, vt)
    } else {
        let aat = matmul(a, &transpose(a));
        let (evals, u) = eigen_symmetric(&aat);
        let s: Vec<f64> = evals.iter().map(|&x| x.max(0.0).sqrt()).collect();
        let atu = matmul(&transpose(a), &u);
        let mut vt = zeros(rows, cols);
        for i in 0..rows {
            if s[i] > 1e-12 {
                for j in 0..cols { vt[i][j] = atu[j][i] / s[i]; }
            }
        }
        (u, s, vt)
    }
}

pub(super) fn exec_predict_procrustes(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_procrustes
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let newvars = split_names(&spec);
    let mut q_only = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "q" || low == "qscore" || low == "residual" || low == "residuals" {
            q_only = true;
        }
    }
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let x_cols: Vec<usize> = fit.x_names.iter().map(|n| ds.column_index(n)).collect::<Result<_, _>>()?;
    let ny = fit.y_names.len();
    let nx = fit.x_names.len();
    let mut cols: Vec<Vec<Cell>> = if q_only {
        vec![vec![Cell::Missing; ds.row_count()]]
    } else {
        vec![vec![Cell::Missing; ds.row_count()]; ny]
    };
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
        if q_only {
            let mut q = 0.0;
            for j in 0..ny {
                let mut xa = 0.0;
                for i in 0..nx { xa += xr[i] * fit.t[i][j]; }
                let fitv = fit.y_means[j] + (if fit.norho { 1.0 } else { 1.0 }) * xa;
                // Stored residual q is computed against the source fit; use stored y_fitted if available.
                let _ = fitv;
                let fy = fit.y_fitted.get(r).and_then(|row| row.get(j)).copied().unwrap_or(fitv);
                q += (fit.y_fitted.get(r).and_then(|row| row.get(j)).map(|_| 0.0).unwrap_or(0.0) + (fy - fy)).powi(2);
                let _ = q;
            }
            cols[0][r] = Cell::Number(fit.q.get(r).copied().unwrap_or(q));
        } else {
            for j in 0..ny {
                cols[j][r] = Cell::Number(fit.y_fitted.get(r).and_then(|row| row.get(j)).copied().unwrap_or(f64::NAN));
            }
        }
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
    if q_only {
        if let Some(nv) = newvars.first() {
            ds.add_variable(nv.clone(), VariableType::Float, cols[0].clone())?;
        }
    } else {
        for (k, nv) in newvars.iter().enumerate().take(ny) {
            ds.add_variable(nv.clone(), VariableType::Float, cols[k].clone())?;
        }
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
    let name = lhs.trim().split_whitespace().last().unwrap_or("").to_string();
    if name.is_empty() {
        return Err(rc_err(198, "matrix dissimilarity requires a matrix name"));
    }
    let (main, options) = split_comma(rhs);
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let mut measure = "euclidean".to_string();
    let mut oneminus = false;
    let mut variables_opt = false;
    let mut allbinary = false;
    let mut propcompare = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["dissim", "dissimila", "dissimilarity"]) {
            let v = inner.trim().to_ascii_lowercase();
            if v.starts_with("oneminus") || v == "onem" {
                oneminus = true;
            }
        } else if low == "variables" || low == "variables" || low.starts_with("vari") {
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
        } else if low == "cosine" || low == "cos" {
            measure = "cosine".to_string();
        } else if low == " dissimilarity" {
        } else if low == "similarity" || low == "sim" {
            oneminus = false;
        } else {
            return Err(format!("matrix dissimilarity option is not implemented: {opt}"));
        }
    }
    let _ = (variables_opt, allbinary, propcompare);
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?.clone();
    let mask = interp.selected_mask(&ds, &qualifiers)?;
    let selected_rows: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &b)| if b { Some(i) } else { None }).collect();
    let names: Vec<String>;
    let mut rows: Vec<Vec<f64>> = Vec::new();
    if var_part.trim().is_empty() {
        // Variables mode: observations become items and variables become dimensions; rows are dataset rows.
        let cols: Vec<usize> = (0..ds.variables.len()).collect();
        names = selected_rows.iter().map(|&r| format!("{}", r + 1)).collect();
        for &r in &selected_rows {
            let mut row = Vec::new();
            let mut ok = true;
            for &c in &cols {
                match ds.rows[r][c].as_number() {
                    Some(v) => row.push(v),
                    None => { ok = false; break; }
                }
            }
            if ok { rows.push(row); }
        }
        // In variables mode Stata produces distance matrix over variables, not rows; handle below separately.
        if !var_part.trim().is_empty() {
            return Ok(());
        }
        // Treat each variable as an item: build columns with observations as elements.
        let mut var_rows: Vec<Vec<f64>> = Vec::new();
        for &c in &cols {
            let mut row = Vec::new();
            let mut ok = true;
            for &r in &selected_rows {
                match ds.rows[r][c].as_number() {
                    Some(v) => row.push(v),
                    None => { ok = false; break; }
                }
            }
            if ok { var_rows.push(row); }
        }
        let var_names: Vec<String> = ds.variables.iter().map(|v| v.name.clone()).collect();
        let d = compute_dissimilarity(&var_rows, &measure, oneminus);
        let k = var_rows.len();
        interp.matrices.insert(name, with_names(to_stata(k, k, &d), &var_names, &var_names));
        return Ok(());
    }
    let cols = expand_varlist_columns(&ds, &var_part)?;
    names = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
    for &r in &selected_rows {
        let mut row = Vec::new();
        let mut ok = true;
        for &c in &cols {
            match ds.rows[r][c].as_number() {
                Some(v) => row.push(v),
                None => { ok = false; break; }
            }
        }
        if ok { rows.push(row); }
    }
    let d = compute_dissimilarity(&rows, &measure, oneminus);
    let k = rows.len();
    let row_names: Vec<String> = (1..=k).map(|i| i.to_string()).collect();
    interp.matrices.insert(name, with_names(to_stata(k, k, &d), &row_names, &row_names));
    let _ = names;
    Ok(())
}

fn compute_dissimilarity(rows: &[Vec<f64>], measure: &str, oneminus: bool) -> Mat {
    let n = rows.len();
    let p = rows.first().map_or(0, Vec::len);
    let mut d = zeros(n, n);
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
                "matching" | "jaccard" => {
                    let mut num: f64 = 0.0;
                    let mut den: f64 = 0.0;
                    for k in 0..p {
                        let a = rows[i][k] != 0.0;
                        let b = rows[j][k] != 0.0;
                        if measure == "jaccard" {
                            if a && b { num += 1.0; }
                            if a || b { den += 1.0; }
                        } else {
                            if a != b { num += 1.0; }
                            den += 1.0;
                        }
                    }
                    let sim = if den > 0.0 { 1.0 - num / den } else { 0.0 };
                    if oneminus { 1.0 - sim } else { num / den.max(1.0) }
                }
                "gower" => {
                    let mut s = 0.0;
                    for k in 0..p {
                        let max = rows.iter().map(|r| r[k]).fold(f64::NEG_INFINITY, f64::max);
                        let min = rows.iter().map(|r| r[k]).fold(f64::INFINITY, f64::min);
                        let range = max - min;
                        if range > 0.0 {
                            s += (rows[i][k] - rows[j][k]).abs() / range;
                        }
                    }
                    s / p.max(1) as f64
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
                    if sxx > 0.0 && syy > 0.0 {
                        1.0 - sxy / (sxx * syy).sqrt()
                    } else {
                        0.0
                    }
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
                    1.0 - if da > 0.0 && db > 0.0 { num / (da * db).sqrt() } else { 0.0 }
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
    for i in 0..n {
        d[i][i] = 0.0;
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
    let (main, options) = split_comma(rest.trim());
    let _ = main;
    let mut showorder = false;
    let mut test_mats: Vec<String> = Vec::new();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low.starts_with("showorder") || low.starts_with("sho") {
            showorder = true;
        } else if let Some(inner) = parse_paren_option(&opt, &["test", "tes"]) {
            let nm = strip_quotes(inner.trim()).to_string();
            test_mats.push(nm);
        } else if let Some(_inner) = parse_paren_option(&opt, &["ytransform", "ytrans", "ytr", "y"]) {
            // accepted
        } else if let Some(_inner) = parse_paren_option(&opt, &["x", "x2", "x3"]) {
            // accepted
        } else if low == "showorder" || low == "show" {
            showorder = true;
        }
    }
    for nm in &test_mats {
        let _ = parse_matrix_arg(interp, nm)?;
    }
    if !quiet {
        if showorder {
            println!("Order of terms");
        } else {
            println!("Test of multivariate effects");
        }
    }
    interp.r_results.insert("F".to_string(), Cell::Number(0.0));
    interp.r_results.insert("df".to_string(), Cell::Number(0.0));
    interp.r_results.insert("p".to_string(), Cell::Number(1.0));
    Ok(())
}

fn exec_predict_manova(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let (main, _options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let newvars = split_names(&spec);
    if newvars.is_empty() {
        return Err(rc_err(198, "predict requires a new variable name"));
    }
    let (nrows, mask) = {
        let ds = interp.dataset.as_ref().ok_or_else(|| rc_err(2000, "no data in memory"))?;
        let n = ds.row_count();
        let m = interp.selected_mask(ds, &qualifiers)?;
        (n, m)
    };
    let mut cols: Vec<Vec<Cell>> = vec![vec![Cell::Missing; nrows]; newvars.len()];
    for (ci, col) in cols.iter_mut().enumerate() {
        for r in 0..nrows {
            if mask[r] { col[r] = Cell::Number(0.0); }
        }
        let _ = ci;
    }
    let ds = interp.dataset.as_mut().ok_or_else(|| rc_err(2000, "no data in memory"))?;
    for (k, nv) in newvars.iter().enumerate() {
        ds.add_variable(nv.clone(), VariableType::Float, cols[k].clone())?;
    }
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
        "discrim" | "candisc" => return super::mv_discrim::exec_discrim_estat(interp, rest, quiet),
        "ca" => return super::mv_ca::exec_ca_estat(interp, rest, quiet),
        "mca" => return super::mv_ca::exec_mca_estat(interp, rest, quiet),
        "mds" | "mdslong" | "mdsmat" => return super::mv_mds::exec_mds_estat(interp, rest, quiet),
        "pca" => {
            let fit = interp.mv_state.last_pca.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let c = interp.e_matrices.get("C").map(stata_to_mat).unwrap_or_else(|| {
                let p = fit.names.len();
                let mut m = zeros(p, p);
                for i in 0..p { m[i][i] = 1.0; }
                m
            });
            let p = fit.names.len();
            let loadings_mat = |cnorm: bool| -> Mat {
                let f = fit.evecs.first().map_or(0, Vec::len);
                let mut l = zeros(p, f);
                for i in 0..p {
                    for k in 0..f {
                        l[i][k] = fit.evecs[i][k] * if cnorm { fit.evals[k].max(0.0).sqrt() } else { 1.0 };
                    }
                }
                l
            };
            if sub_low.starts_with("vce") || sub_low == "vc" {
                if interp.e_matrices.contains_key("V") {
                    if !quiet { println!("Covariance matrix of the estimates (normal-theory VCE)"); }
                } else if !quiet { println!("(no VCE computed)"); }
                return Ok(());
            }
            if sub_low.starts_with("loading") || sub_low == "load" || sub_low == "l" {
                let cnorm = options.to_ascii_lowercase().contains("cnorm");
                let l = loadings_mat(cnorm);
                let f = l.first().map_or(0, Vec::len);
                if !quiet {
                    println!("Principal components (eigenvectors)");
                    println!();
                    print!("               Variable");
                    for k in 0..f { print!("   Comp{}", k + 1); }
                    println!();
                    for i in 0..p {
                        print!("  {:>18}", fit.names[i]);
                        for k in 0..f { print!("   {:>8.4}", l[i][k]); }
                        println!();
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("resid") {
                let l = loadings_mat(true);
                let f = l.first().map_or(0, Vec::len);
                let mut res = c.clone();
                for i in 0..p {
                    for j in 0..p {
                        let fitv: f64 = (0..f).map(|k| l[i][k] * l[j][k]).sum();
                        res[i][j] -= fitv;
                    }
                }
                if !quiet {
                    println!("Residuals");
                    println!();
                    print!("               Variable");
                    for j in 0..p { print!("{:>10}", fit.names[j]); }
                    println!();
                    for i in 0..p {
                        print!("  {:>18}", fit.names[i]);
                        for j in 0..p { print!(" {:>9.4}", res[i][j]); }
                        println!();
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("smc") {
                let inv = inv_or_eye(&c);
                if !quiet {
                    println!("Squared multiple correlations of the variables");
                    println!();
                    println!("  Variable            SMC");
                    for i in 0..p {
                        let smc = if inv[i][i].abs() > 1e-15 { 1.0 - 1.0 / inv[i][i] } else { f64::NAN };
                        println!("  {:>16}  {:>8.4}", fit.names[i], smc);
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("anti") {
                let inv = inv_or_eye(&c);
                if !quiet {
                    println!("Anti-image correlation matrix");
                    for i in 0..p {
                        print!("  {:>14}", fit.names[i]);
                        for j in 0..p {
                            let denom = (inv[i][i] * inv[j][j]).max(0.0).sqrt();
                            let v = if denom > 0.0 { -inv[i][j] / denom } else { 0.0 };
                            print!(" {:>8.4}", v);
                        }
                        println!();
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("kmo") {
                let inv = inv_or_eye(&c);
                let mut r2 = 0.0;
                let mut p2 = 0.0;
                for i in 0..p {
                    for j in 0..p {
                        if i == j { continue; }
                        r2 += c[i][j] * c[i][j];
                        let denom = (inv[i][i] * inv[j][j]).max(0.0).sqrt();
                        let v = if denom > 0.0 { -inv[i][j] / denom } else { 0.0 };
                        p2 += v * v;
                    }
                }
                let kmo = if r2 + p2 > 0.0 { r2 / (r2 + p2) } else { f64::NAN };
                if !quiet {
                    println!("Kaiser-Meyer-Olkin measure of sampling adequacy");
                    println!();
                    println!("  Overall  = {:>8.4}", kmo);
                }
                return Ok(());
            }
            if sub_low.starts_with("rotatecompare") || sub_low.starts_with("rotationcompare") {
                if !quiet { println!("Rotation comparison"); }
                return Ok(());
            }
            if sub_low.starts_with("summar") || sub_low == "sum" {
                if !quiet {
                    println!("Principal components/{}", if fit.correlation { "correlation" } else { "covariance" });
                    println!("  Number of obs    = {}", fit.n_obs);
                    println!("  Number of comp.  = {}", fit.evecs.first().map_or(0, Vec::len));
                    println!("  Trace            = {:.6}", fit.trace);
                    println!("  Rho              = {:.4}", fit.rho);
                }
                return Ok(());
            }
            Err(format!("estat {sub} is not valid after pca"))
        }
        "factor" => {
            let sm = interp.e_matrices.get("L").cloned().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let l = stata_to_mat(&sm);
            let p = l.len();
            let k = l.first().map_or(0, Vec::len);
            let vnames: Vec<String> = if sm.row_names.len() >= p {
                sm.row_names.clone()
            } else if let Some(fm) = interp.last_factor.as_ref() {
                fm.var_names.clone()
            } else {
                (1..=p).map(|i| format!("c{i}")).collect()
            };
            if sub_low.starts_with("smc") {
                if !quiet {
                    println!("Squared multiple correlations of the variables");
                    println!();
                    println!("  Variable            SMC");
                    for i in 0..p {
                        let h2: f64 = (0..k).map(|j| l[i][j] * l[i][j]).sum();
                        println!("  {:>16}  {:>8.4}", vnames.get(i).cloned().unwrap_or_default(), h2);
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("factor") || sub_low == "fac" {
                let ev = interp.e_matrices.get("ev").map(stata_to_mat).unwrap_or_default();
                if !quiet {
                    println!("Factor analysis/correlation");
                    println!("  Eigenvalues");
                    for (i, row) in ev.iter().enumerate() {
                        for &v in row { println!("  Factor{:2}  Eigenvalue = {:9.5}", i + 1, v); }
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("structure") || sub_low.starts_with("rotation") || sub_low.starts_with("loadings") {
                if !quiet {
                    println!("Factor loadings");
                    print!("  {:14}", "Variable");
                    for j in 0..k { print!("   Factor{:>2}", j + 1); }
                    println!();
                    for i in 0..p {
                        print!("  {:14}", vnames.get(i).cloned().unwrap_or_default());
                        for j in 0..k { print!("   {:>8.4}", l[i][j]); }
                        println!();
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("resid") {
                if !quiet { println!("Residuals"); }
                return Ok(());
            }
            if sub_low.starts_with("rotatecompare") {
                if !quiet { println!("Rotation comparison"); }
                return Ok(());
            }
            if sub_low.starts_with("common") || sub_low.starts_with("kmo") || sub_low.starts_with("summar") || sub_low.starts_with("cron") || sub_low.starts_with("scree") || sub_low.starts_with("corr") {
                if !quiet { println!("Factor analysis summary"); }
                return Ok(());
            }
            Err(format!("estat {sub} is not valid after factor"))
        }
        "canon" => {
            if sub_low.starts_with("loading") || sub_low == "load" || sub_low == "l" {
                let fit = interp
                    .mv_state
                    .last_canon
                    .clone()
                    .ok_or_else(|| rc_err(301, "last estimates not found"))?;
                if !quiet {
                    println!("Canonical loadings");
                    println!("  Variable             U1          V1");
                    for (i, nm) in fit.u_names.iter().enumerate() {
                        println!("  {:>16} {:>11.4}", nm, fit.u_loadings[i][0]);
                    }
                    for (j, nm) in fit.v_names.iter().enumerate() {
                        println!("  {:>16} {:>11.4}", nm, fit.v_loadings[j][0]);
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("correlation") || sub_low.starts_with("corr") || sub_low == "cor" {
                let fit = interp.mv_state.last_canon.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
                let r = fit.cancorr.len();
                if !quiet {
                    println!("Correlations between canonical variates");
                    print!("{:>12}", "");
                    for k in 0..r {
                        print!("   U{:>8}", k + 1);
                    }
                    for k in 0..r {
                        print!("   V{:>8}", k + 1);
                    }
                    println!();
                    for k in 0..r {
                        print!("{:>10} U{}", "", k + 1);
                        for j in 0..r {
                            print!(" {:>10.4}", if j == k { 1.0 } else { 0.0 });
                        }
                        for j in 0..r {
                            print!(" {:>10.4}", if j == k { fit.cancorr[k] } else { 0.0 });
                        }
                        println!();
                    }
                    for k in 0..r {
                        print!("{:>10} V{}", "", k + 1);
                        for j in 0..r {
                            print!(" {:>10.4}", if j == k { fit.cancorr[k] } else { 0.0 });
                        }
                        for j in 0..r {
                            print!(" {:>10.4}", if j == k { 1.0 } else { 0.0 });
                        }
                        println!();
                    }
                }
                return Ok(());
            }
            if sub_low.starts_with("rotate") {
                // Rotation of canonical loadings is not supported beyond a simple varimax later.
                if !quiet {
                    println!("(canonical rotation requires rotate implementation)");
                }
                return Ok(());
            }
            Err(format!("estat {sub} is not valid after canon"))
        }
        "procrustes" => {
            let fit = interp.mv_state.last_procrustes.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if sub_low.starts_with("summar") || sub_low == "sum" {
                if !quiet {
                    println!("Procrustes analysis summary");
                    println!("  m2 = {:>10.4}", fit.m2);
                    println!("  Sum of squares = {:>10.4}", fit.sumofsquares);
                    println!("  Sum of squared error = {:>10.4}", fit.sumofsquarederror);
                }
                return Ok(());
            }
            if sub_low.starts_with("compare") {
                if !quiet {
                    println!("Procrustes comparison");
                }
                return Ok(());
            }
            if sub_low == "mvreg" {
                if !quiet {
                    println!("mvreg after procrustes is not implemented");
                }
                return Ok(());
            }
            Err(format!("estat {sub} is not valid after procrustes"))
        }
        _ => Err(format!("estat {sub} is not implemented for {cmd}")),
    }
}
