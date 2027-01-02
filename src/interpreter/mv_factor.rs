#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity)]
//! Stata 19 `[MV] factor`, `factormat`, and postestimation (`predict`, `estat`).
//!
//! Reference:
//! - <https://www.stata.com/manuals/mvfactor.pdf>
//! - <https://www.stata.com/manuals/mvfactorpostestimation.pdf>

use super::mv_cmds::{complete_matrix, covariance_to_corr, moment_mean_cov, parse_matrix_arg, put_variable};
use super::*;
use crate::mv::*;
use crate::output::{print, println};
use crate::regression::chi2_sf;

const DEFAULT_MINEIGEN_PF: f64 = 5e-6;
const HEYWOOD_FLOOR: f64 = 0.005;

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct FactorFit {
    pub names: Vec<String>,
    pub means: Vec<f64>,
    pub sds: Vec<f64>,
    pub corr: Mat,
    pub method: String,
    pub n_obs: usize,
    pub n_factors: usize,
    pub evals: Vec<f64>,
    pub unrot_l: Mat,
    pub rot_l: Option<Mat>,
    pub rot_t: Option<Mat>,
    pub rot_phi: Option<Mat>,
    pub rot_label: Option<String>,
    pub rot_class: Option<String>,
    pub psi: Vec<f64>,
    pub smc: Vec<f64>,
    pub altdivisor: bool,
    pub heywood: bool,
    pub sample_mask: Vec<bool>,
    pub from_matrix: bool,
    pub ll: Option<f64>,
    pub ll_0: Option<f64>,
    pub chi2_1: Option<f64>,
    pub df_1: Option<i64>,
    pub chi2_i: f64,
    pub df_i: usize,
    pub p_i: f64,
}

impl FactorFit {
    pub fn active_l(&self, norotated: bool) -> &Mat {
        if norotated {
            &self.unrot_l
        } else {
            self.rot_l.as_ref().unwrap_or(&self.unrot_l)
        }
    }

    pub fn active_phi(&self, norotated: bool) -> Mat {
        let f = self.n_factors;
        if norotated {
            eye(f)
        } else {
            self.rot_phi.clone().unwrap_or_else(|| eye(f))
        }
    }
}

fn mtitle_for(method: &str) -> &'static str {
    match method {
        "pcf" => "principal-component factors",
        "ipf" => "iterated principal factors",
        "ml" => "maximum-likelihood factors",
        _ => "principal factors",
    }
}

fn extract_from_reduced(r_red: &Mat, p: usize, n_fac_req: Option<usize>, min_ev: f64) -> (Vec<f64>, Mat, Vec<f64>, usize) {
    let (evals, mut evecs) = eigen_symmetric(r_red);
    canonicalize_eigenvectors(&mut evecs);
    let n_min = evals.iter().filter(|&&ev| ev >= min_ev).count();
    let n_fac = match n_fac_req {
        Some(mf) => mf.min(n_min).min(p),
        None => n_min.min(p),
    };
    let mut loadings = zeros(p, n_fac);
    let mut h2 = vec![0.0; p];
    for j in 0..p {
        let mut s = 0.0;
        for k in 0..n_fac {
            let lam = evals[k].max(0.0);
            let ljk = lam.sqrt() * evecs[j][k];
            loadings[j][k] = ljk;
            s += ljk * ljk;
        }
        h2[j] = s;
    }
    (evals, loadings, h2, n_fac)
}

/// Jöreskog (1967) ML discrepancy for given diagonal uniquenesses `psi`.
/// Returns `(discrepancy, optimal_L, gradient_wrt_psi, heywood)`.
fn ml_eval_psi(r: &Mat, psi: &[f64], f: usize) -> Option<(f64, Mat, Vec<f64>, bool)> {
    let p = r.len();
    let mut inv_sqrt = vec![0.0; p];
    let mut sqrt_psi = vec![0.0; p];
    for j in 0..p {
        if psi[j] <= 0.0 || !psi[j].is_finite() {
            return None;
        }
        sqrt_psi[j] = psi[j].sqrt();
        inv_sqrt[j] = 1.0 / sqrt_psi[j];
    }
    let mut r_star = zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            r_star[i][j] = r[i][j] * inv_sqrt[i] * inv_sqrt[j];
        }
    }
    let (theta, mut omega) = eigen_symmetric(&r_star);
    canonicalize_eigenvectors(&mut omega);
    // Discrepancy at optimal L given Psi: sum over k >= f AND any clamped k < f with theta_k < 1.
    let mut disc = 0.0;
    for (k, &tk) in theta.iter().enumerate() {
        if k >= f || tk < 1.0 {
            if tk <= 1e-12 {
                return None;
            }
            disc += tk - tk.ln() - 1.0;
        }
    }
    let mut loadings = zeros(p, f);
    for k in 0..f {
        let scale_k = (theta[k] - 1.0).max(0.0).sqrt();
        for i in 0..p {
            loadings[i][k] = sqrt_psi[i] * omega[i][k] * scale_k;
        }
    }
    // Gradient: dF/dpsi_j = ((L L' + Psi - R)_{jj}) / psi_j^2
    let mut grad = vec![0.0; p];
    for j in 0..p {
        let mut s_jj = psi[j];
        for k in 0..f {
            s_jj += loadings[j][k] * loadings[j][k];
        }
        grad[j] = (s_jj - r[j][j]) / (psi[j] * psi[j]);
    }
    let heywood = psi.iter().any(|&v| v <= HEYWOOD_FLOOR + 1e-7);
    Some((disc, loadings, grad, heywood))
}

fn fit_ml_single(r: &Mat, f: usize, init_psi: &[f64], maxiter: usize, tol: f64) -> Option<(f64, Mat, Vec<f64>, bool)> {
    let p = r.len();
    let mut psi: Vec<f64> = init_psi.iter().map(|&v| v.clamp(HEYWOOD_FLOOR, 1.0)).collect();
    let (mut cur_f, mut cur_l, mut cur_g, mut hey) = ml_eval_psi(r, &psi, f)?;
    // Use EM warm-up followed by projected Barzilai-Borwein gradient descent with Armijo backtracking.
    let mut prev_psi: Option<Vec<f64>> = None;
    let mut prev_g: Option<Vec<f64>> = None;
    for iter in 0..maxiter {
        let mut step = if let (Some(pp), Some(pg)) = (&prev_psi, &prev_g) {
            let mut s_dot_s = 0.0;
            let mut s_dot_y = 0.0;
            for j in 0..p {
                let s = psi[j] - pp[j];
                let y = cur_g[j] - pg[j];
                s_dot_s += s * s;
                s_dot_y += s * y;
            }
            if s_dot_y > 1e-18 && s_dot_s > 0.0 {
                (s_dot_s / s_dot_y).clamp(1e-6, 10.0)
            } else {
                0.5
            }
        } else {
            0.5
        };
        let mut accepted = false;
        let mut best_cand: Option<(f64, Mat, Vec<f64>, bool, Vec<f64>)> = None;
        for _ in 0..25 {
            let mut cand = vec![0.0; p];
            for j in 0..p {
                cand[j] = (psi[j] - step * cur_g[j]).clamp(HEYWOOD_FLOOR, 1.0);
            }
            if let Some((cf, cl, cg, ch)) = ml_eval_psi(r, &cand, f) {
                if cf <= cur_f + 1e-12 {
                    let max_d = cand
                        .iter()
                        .zip(&psi)
                        .map(|(a, b)| (a - b).abs())
                        .fold(0.0_f64, f64::max);
                    prev_psi = Some(psi);
                    prev_g = Some(cur_g);
                    psi = cand;
                    cur_f = cf;
                    cur_l = cl;
                    cur_g = cg;
                    hey = ch;
                    accepted = true;
                    if iter > 2 && max_d < tol {
                        return Some((cur_f, cur_l, psi, hey));
                    }
                    break;
                }
                if best_cand.as_ref().is_none_or(|(bf, ..)| cf < *bf) {
                    best_cand = Some((cf, cl, cg, ch, cand));
                }
            }
            step *= 0.5;
        }
        if !accepted {
            // Fallback EM update step (guaranteed non-increasing on interior).
            let mut psi_em = vec![0.0; p];
            for j in 0..p {
                let h2: f64 = (0..f).map(|k| cur_l[j][k] * cur_l[j][k]).sum();
                psi_em[j] = (1.0 - h2).clamp(HEYWOOD_FLOOR, 1.0);
            }
            if let Some((cf, cl, cg, ch)) = ml_eval_psi(r, &psi_em, f) {
                if cf < cur_f - 1e-13 {
                    prev_psi = Some(psi);
                    prev_g = Some(cur_g);
                    psi = psi_em;
                    cur_f = cf;
                    cur_l = cl;
                    cur_g = cg;
                    hey = ch;
                    continue;
                }
            }
            if let Some((cf, cl, _cg, ch, cand)) = best_cand {
                if cf < cur_f {
                    cur_f = cf;
                    cur_l = cl;
                    psi = cand;
                    hey = ch;
                }
            }
            break;
        }
    }
    Some((cur_f, cur_l, psi, hey))
}

fn fit_ml_factors(
    r: &Mat,
    f: usize,
    n_obs: usize,
    protect: usize,
    random_start: bool,
    seed: Option<u64>,
    maxiter: usize,
    tol: f64,
) -> Result<(Vec<f64>, Mat, Vec<f64>, bool, f64, f64, f64, i64), String> {
    let p = r.len();
    let ld_r = log_det_pd(r).ok_or_else(|| rc_err(506, "correlation matrix is not positive definite for ml"))?;
    let smc = smc_from_corr(r);
    let smc_init: Vec<f64> = smc
        .iter()
        .map(|&s| (1.0 - s).clamp(HEYWOOD_FLOOR, 0.995))
        .collect();
    let mut best: Option<(f64, Mat, Vec<f64>, bool)> = None;
    let mut rng_state: u64 = seed.unwrap_or(123456789).max(1);
    let mut next_u = || -> f64 {
        rng_state ^= rng_state << 13;
        rng_state ^= rng_state >> 7;
        rng_state ^= rng_state << 17;
        ((rng_state as f64) / (u64::MAX as f64)).clamp(0.01, 0.99)
    };
    let n_starts = if random_start { protect.max(1) } else { protect + 1 };
    for s_idx in 0..n_starts {
        let init: Vec<f64> = if s_idx == 0 && !random_start {
            smc_init.clone()
        } else {
            (0..p).map(|_| 0.1 + 0.8 * next_u()).collect()
        };
        if let Some(res) = fit_ml_single(r, f, &init, maxiter, tol) {
            if best.as_ref().is_none_or(|(bf, ..)| res.0 < *bf) {
                best = Some(res);
            }
        }
    }
    let (disc, loadings, psi, hey) = best.ok_or_else(|| rc_err(430, "factor ml did not converge"))?;
    // Eigenvalues of R - Psi (sorted descending)
    let mut r_red = r.clone();
    for (j, row) in r_red.iter_mut().enumerate() {
        row[j] = 1.0 - psi[j];
    }
    let (evals, _) = eigen_symmetric(&r_red);
    // Log-likelihoods (correlation scale, Stata convention: ll_0 = -(n/2)*(p*ln(2*pi) + p + ln|R_0|), R_0 = I)
    let nf = n_obs as f64;
    let two_pi = 2.0 * std::f64::consts::PI;
    let ll_sat = -0.5 * nf * (p as f64 * two_pi.ln() + ld_r + p as f64);
    let ll_0 = -0.5 * nf * (p as f64 * two_pi.ln() + p as f64);
    let ll = ll_sat - 0.5 * nf * disc.max(0.0);
    // Bartlett-corrected LR test of f factors vs saturated
    let df_1 = (((p as i64 - f as i64).pow(2) - p as i64 - f as i64) / 2).max(0);
    let bartlett = nf - 1.0 - (2.0 * p as f64 + 5.0) / 6.0 - (2.0 * f as f64) / 3.0;
    let chi2_1 = (bartlett * disc.max(0.0)).max(0.0);
    Ok((evals, loadings, psi, hey, ll, ll_0, chi2_1, df_1))
}

fn fit_factor_core(
    corr: &Mat,
    names: Vec<String>,
    means: Vec<f64>,
    sds: Vec<f64>,
    n_obs: usize,
    method: &str,
    max_factors: Option<usize>,
    mineigen_opt: Option<f64>,
    citerate_opt: Option<usize>,
    altdivisor: bool,
    protect: usize,
    random_start: bool,
    seed: Option<u64>,
    maxiter: usize,
    tol: f64,
    sample_mask: Vec<bool>,
    from_matrix: bool,
) -> Result<FactorFit, String> {
    let p = corr.len();
    let smc = smc_from_corr(corr);
    let (evals, unrot_l, psi, heywood, n_fac, ll, ll_0, chi2_1, df_1) = match method {
        "pcf" => {
            // If factors() is explicitly given without mineigen(), allow retaining up to factors().
            let min_ev = mineigen_opt.unwrap_or(if max_factors.is_some() { DEFAULT_MINEIGEN_PF } else { 1.0 }).max(DEFAULT_MINEIGEN_PF);
            let (ev, l, h2, nf) = extract_from_reduced(corr, p, max_factors, min_ev);
            let psi: Vec<f64> = h2.iter().map(|&h| (1.0 - h).max(0.0)).collect();
            (ev, l, psi, false, nf, None, None, None, None)
        }
        "ipf" => {
            let min_ev = mineigen_opt.unwrap_or(DEFAULT_MINEIGEN_PF).max(DEFAULT_MINEIGEN_PF);
            let mut r_red = corr.clone();
            for j in 0..p {
                r_red[j][j] = smc[j];
            }
            let (mut ev, mut l, mut h2, mut nf) = extract_from_reduced(&r_red, p, max_factors, min_ev);
            let max_ci = citerate_opt.unwrap_or(25);
            let mut hey = false;
            for _ in 0..max_ci {
                let old_h2 = h2.clone();
                for j in 0..p {
                    let v = h2[j];
                    if v >= 1.0 {
                        hey = true;
                        r_red[j][j] = 1.0;
                    } else {
                        r_red[j][j] = v.max(0.0);
                    }
                }
                let (ev2, l2, h2_2, nf2) = extract_from_reduced(&r_red, p, Some(nf.max(1)), -1.0);
                ev = ev2;
                l = l2;
                h2 = h2_2;
                nf = nf2;
                let diff = h2
                    .iter()
                    .zip(&old_h2)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0_f64, f64::max);
                if diff < tol {
                    break;
                }
            }
            let psi: Vec<f64> = h2.iter().map(|&h| (1.0 - h).max(0.0)).collect();
            (ev, l, psi, hey, nf, None, None, None, None)
        }
        "ml" => {
            if p < 3 {
                return Err(rc_err(102, "factor, ml requires at least 3 variables"));
            }
            let f_max_ledermann = {
                let s = ((2.0 * p as f64 + 1.0) - (8.0 * p as f64 + 1.0).sqrt()) / 2.0;
                (s.floor() as usize).max(1)
            };
            let nf = max_factors.unwrap_or(f_max_ledermann).min(p - 1).max(1);
            let (ev, l, psi, hey, ll, ll_0, chi2_1, df_1) =
                fit_ml_factors(corr, nf, n_obs, protect, random_start, seed, maxiter, tol)?;
            (ev, l, psi, hey, nf, Some(ll), Some(ll_0), Some(chi2_1), Some(df_1))
        }
        _ => {
            // Default: pf (principal factors with SMC diagonal)
            let min_ev = mineigen_opt.unwrap_or(DEFAULT_MINEIGEN_PF).max(DEFAULT_MINEIGEN_PF);
            let mut r_red = corr.clone();
            for j in 0..p {
                r_red[j][j] = smc[j];
            }
            let (ev, l, h2, nf) = extract_from_reduced(&r_red, p, max_factors, min_ev);
            let psi: Vec<f64> = h2.iter().map(|&h| (1.0 - h).max(0.0)).collect();
            (ev, l, psi, false, nf, None, None, None, None)
        }
    };
    let df_i = p * (p - 1) / 2;
    let (chi2_i, p_i) = if let Some(ld) = log_det_pd(corr) {
        let c = -((n_obs as f64) - 1.0 - (2.0 * p as f64 + 5.0) / 6.0) * ld;
        (c, chi2_sf(c, df_i as f64))
    } else {
        (f64::NAN, f64::NAN)
    };
    Ok(FactorFit {
        names,
        means,
        sds,
        corr: corr.clone(),
        method: method.to_string(),
        n_obs,
        n_factors: n_fac,
        evals,
        unrot_l,
        rot_l: None,
        rot_t: None,
        rot_phi: None,
        rot_label: None,
        rot_class: None,
        psi,
        smc,
        altdivisor,
        heywood,
        sample_mask,
        from_matrix,
        ll,
        ll_0,
        chi2_1,
        df_1,
        chi2_i,
        df_i,
        p_i,
    })
}

fn store_factor_results(interp: &mut Interpreter, fit: &FactorFit, cmdline: &str, matname: Option<&str>) {
    let p = fit.names.len();
    let f = fit.n_factors;
    let evsum: f64 = fit.evals.iter().sum();
    let df_m = (p * f).saturating_sub(f * (f.saturating_sub(1)) / 2);
    let df_r = (p * (p + 1) / 2).saturating_sub(df_m + p);
    let mut e_map = HashMap::new();
    e_map.insert("cmd".to_string(), Cell::String("factor".to_string()));
    e_map.insert("cmdline".to_string(), Cell::String(cmdline.to_string()));
    e_map.insert("method".to_string(), Cell::String(fit.method.clone()));
    e_map.insert("title".to_string(), Cell::String("Factor analysis".to_string()));
    e_map.insert("mtitle".to_string(), Cell::String(mtitle_for(&fit.method).to_string()));
    e_map.insert("properties".to_string(), Cell::String("nob noV eigen".to_string()));
    e_map.insert("rotate_cmd".to_string(), Cell::String("factor_rotate".to_string()));
    e_map.insert("estat_cmd".to_string(), Cell::String("factor_estat".to_string()));
    e_map.insert("predict".to_string(), Cell::String("factor_p".to_string()));
    e_map.insert("N".to_string(), Cell::Number(fit.n_obs as f64));
    e_map.insert("f".to_string(), Cell::Number(f as f64));
    e_map.insert("evsum".to_string(), Cell::Number(evsum));
    e_map.insert("df_m".to_string(), Cell::Number(df_m as f64));
    e_map.insert("df_r".to_string(), Cell::Number(df_r as f64));
    e_map.insert("chi2_i".to_string(), Cell::Number(fit.chi2_i));
    e_map.insert("df_i".to_string(), Cell::Number(fit.df_i as f64));
    e_map.insert("p_i".to_string(), Cell::Number(fit.p_i));
    if fit.heywood {
        e_map.insert("heywood".to_string(), Cell::String("Heywood case".to_string()));
    }
    if let Some(mn) = matname {
        e_map.insert("matrixname".to_string(), Cell::String(mn.to_string()));
    }
    if let (Some(ll), Some(ll0), Some(chi2_1), Some(df_1)) = (fit.ll, fit.ll_0, fit.chi2_1, fit.df_1) {
        let k_parms = (df_m + p) as f64;
        e_map.insert("ll".to_string(), Cell::Number(ll));
        e_map.insert("ll_0".to_string(), Cell::Number(ll0));
        e_map.insert("chi2_1".to_string(), Cell::Number(chi2_1));
        e_map.insert("df_1".to_string(), Cell::Number(df_1 as f64));
        e_map.insert("aic".to_string(), Cell::Number(-2.0 * ll + 2.0 * k_parms));
        e_map.insert("bic".to_string(), Cell::Number(-2.0 * ll + k_parms * (fit.n_obs as f64).ln()));
    }
    interp.e_results = e_map;
    interp.e_matrices.clear();
    let fnames: Vec<String> = (1..=f).map(|k| format!("Factor{k}")).collect();
    let mut c_sm = to_stata_matrix(p, p, &fit.corr);
    c_sm.row_names = fit.names.clone();
    c_sm.col_names = fit.names.clone();
    interp.e_matrices.insert("C".to_string(), c_sm);
    let mut ev_sm = StataMatrix::new(1, p, fit.evals.clone());
    ev_sm.col_names = (1..=p).map(|k| format!("Factor{k}")).collect();
    interp.e_matrices.insert("Ev".to_string(), ev_sm.clone());
    interp.e_matrices.insert("ev".to_string(), ev_sm);
    let mut l_sm = to_stata_matrix(p, f, &fit.unrot_l);
    l_sm.row_names = fit.names.clone();
    l_sm.col_names = fnames.clone();
    interp.e_matrices.insert("L".to_string(), l_sm);
    let mut psi_sm = StataMatrix::new(1, p, fit.psi.clone());
    psi_sm.col_names = fit.names.clone();
    interp.e_matrices.insert("Psi".to_string(), psi_sm);
    let mut phi_sm = to_stata_matrix(f, f, &eye(f));
    phi_sm.row_names = fnames.clone();
    phi_sm.col_names = fnames.clone();
    interp.e_matrices.insert("Phi".to_string(), phi_sm);
    let mut m_sm = StataMatrix::new(1, p, fit.means.clone());
    m_sm.col_names = fit.names.clone();
    interp.e_matrices.insert("means".to_string(), m_sm);
    let mut s_sm = StataMatrix::new(1, p, fit.sds.clone());
    s_sm.col_names = fit.names.clone();
    interp.e_matrices.insert("sds".to_string(), s_sm);
    if !fit.sample_mask.is_empty() {
        interp.e_sample = Some(fit.sample_mask.clone());
    }
    interp.mv_state.last_factor_fit = Some(fit.clone());
}

fn print_factor_fit(fit: &FactorFit, blanks: Option<f64>, norotated: bool) {
    let p = fit.names.len();
    let f = fit.n_factors;
    let l = fit.active_l(norotated);
    let rot_txt = if !norotated {
        fit.rot_label.as_deref().unwrap_or("unrotated")
    } else {
        "unrotated"
    };
    println!("Factor analysis/correlation                      Number of obs    = {:>9}", fit.n_obs);
    println!("    Method: {:<34} Retained factors = {:>9}", mtitle_for(&fit.method), f);
    println!("    Rotation: ({:<30}) Number of params = {:>9}", rot_txt, (p * f).saturating_sub(f * (f.saturating_sub(1)) / 2));
    if fit.heywood {
        println!("    (Heywood case encountered)");
    }
    println!();
    let div = if fit.altdivisor {
        trace(&fit.corr)
    } else {
        fit.evals.iter().sum::<f64>()
    };
    println!("         Factor      Eigenvalue     Difference        Proportion   Cumulative");
    let mut cum = 0.0;
    for k in 0..p {
        let ev = fit.evals[k];
        let diff = if k + 1 < p { format!("{:.5}", ev - fit.evals[k + 1]) } else { ".".to_string() };
        let prop = if div.abs() > 1e-15 { ev / div } else { 0.0 };
        cum += prop;
        println!("        Factor{:<2}     {:>10.5}     {:>10}        {:>10.4}   {:>10.4}", k + 1, ev, diff, prop, cum);
    }
    if let (Some(chi2_1), Some(df_1)) = (fit.chi2_1, fit.df_1) {
        let p_1 = if df_1 > 0 { chi2_sf(chi2_1, df_1 as f64) } else { f64::NAN };
        println!("    LR test: independent vs. saturated:  chi2({}) = {:>8.2} Prob>chi2 = {:>6.4}", fit.df_i, fit.chi2_i, fit.p_i);
        println!("    LR test: {} factors vs. saturated:     chi2({}) = {:>8.2} Prob>chi2 = {:>6.4}", f, df_1, chi2_1, p_1);
    } else {
        println!("    LR test: independent vs. saturated:  chi2({}) = {:>8.2} Prob>chi2 = {:>6.4}", fit.df_i, fit.chi2_i, fit.p_i);
    }
    println!();
    println!("Factor loadings (pattern matrix) and unique variances");
    print!("    {:>14}", "Variable");
    for k in 0..f {
        print!("   Factor{:<2}", k + 1);
    }
    println!("   Uniqueness");
    for j in 0..p {
        print!("    {:>14}", fit.names[j]);
        for k in 0..f {
            let v = l[j][k];
            if let Some(b) = blanks {
                if v.abs() < b {
                    print!("           ");
                    continue;
                }
            }
            print!("   {:>8.4}", v);
        }
        println!("     {:>8.4}", fit.psi[j]);
    }
}

pub(super) fn compute_scoring_matrix(fit: &FactorFit, mode: &str, norotated: bool) -> Result<Mat, String> {
    let p = fit.names.len();
    let f = fit.n_factors;
    if f == 0 {
        return Ok(zeros(p, 0));
    }
    let l = fit.active_l(norotated);
    let phi = fit.active_phi(norotated);
    if mode == "bartlett" {
        let mut psi_inv_l = zeros(p, f);
        for i in 0..p {
            let w = if fit.psi[i] > 1e-10 { 1.0 / fit.psi[i] } else { 0.0 };
            for k in 0..f {
                psi_inv_l[i][k] = w * l[i][k];
            }
        }
        let gram = matmul(&transpose(l), &psi_inv_l);
        let gram_inv = inverse(&gram).unwrap_or_else(|_| eye(f));
        Ok(matmul(&psi_inv_l, &gram_inv))
    } else {
        // Regression (Thomson): W = R^{-1} * L * Phi
        let r_inv = inverse(&fit.corr).unwrap_or_else(|_| eye(p));
        let rl = matmul(&r_inv, l);
        Ok(matmul(&rl, &phi))
    }
}

fn parse_factor_options(options: &str) -> Result<(String, Option<usize>, Option<f64>, Option<usize>, Option<f64>, bool, bool, usize, bool, Option<u64>, usize, f64), String> {
    let mut method = "pf".to_string();
    let mut max_factors: Option<usize> = None;
    let mut mineigen: Option<f64> = None;
    let mut citerate: Option<usize> = None;
    let mut blanks: Option<f64> = None;
    let mut altdivisor = false;
    let mut norotated = false;
    let mut protect = 0usize;
    let mut random_start = false;
    let mut seed: Option<u64> = None;
    let mut maxiter = 300usize;
    let mut tol = 1e-7_f64;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low == "pf" || low == "principal" {
            method = "pf".to_string();
        } else if low == "pcf" {
            method = "pcf".to_string();
        } else if low == "ipf" || low == "iterated" {
            method = "ipf".to_string();
        } else if low == "ml" {
            method = "ml".to_string();
        } else if low == "altdivisor" || low == "alt" {
            altdivisor = true;
        } else if low == "norotated" || low == "norot" {
            norotated = true;
        } else if low == "random" || low == "rand" {
            random_start = true;
        } else if low == "nolog" || low == "log" || low == "trace" {
            // display flags accepted
        } else if let Some(inner) = parse_paren_option(&opt, &["factors", "factor", "facto", "fact", "fac", "fa", "f"]) {
            max_factors = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid factors({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["mineigen", "mineig", "minei", "mine"]) {
            mineigen = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid mineigen({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["citerate", "citer", "cit"]) {
            citerate = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid citerate({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["blanks", "blank"]) {
            blanks = Some(inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid blanks({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["protect", "prot"]) {
            protect = inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid protect({inner})")))?;
        } else if let Some(inner) = parse_paren_option(&opt, &["seed"]) {
            seed = Some(inner.trim().parse::<u64>().map_err(|_| rc_err(198, format!("invalid seed({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter", "maxiter"]) {
            maxiter = inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid iterate({inner})")))?;
        } else if let Some(inner) = parse_paren_option(&opt, &["tolerance", "tol", "ltolerance", "ltol"]) {
            tol = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid tolerance({inner})")))?;
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    Ok((method, max_factors, mineigen, citerate, blanks, altdivisor, norotated, protect, random_start, seed, maxiter, tol))
}

pub(super) fn exec_factor_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let (method, max_factors, mineigen, citerate, blanks, altdivisor, norotated, protect, random_start, seed, maxiter, tol) =
        parse_factor_options(options)?;
    if main.trim().is_empty() {
        let fit = interp
            .mv_state
            .last_factor_fit
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if !quiet {
            print_factor_fit(&fit, blanks, norotated);
        }
        return Ok(());
    }
    let (var_part, qualifiers) = split_qualifiers(main)?;
    let (names, rows, used, _) = complete_matrix(interp, &var_part, &qualifiers)?;
    let p = names.len();
    if p < 2 {
        return Err(rc_err(102, "factor requires at least 2 variables"));
    }
    let (means, cov) = moment_mean_cov(&rows);
    let n_obs = rows.len();
    let sds: Vec<f64> = (0..p).map(|j| cov[j][j].max(0.0).sqrt()).collect();
    let corr = covariance_to_corr(&cov);
    if n_obs < p + 1 {
        return Err(rc_err(2001, "insufficient observations for factor"));
    }
    if sds.iter().any(|&s| s <= 0.0 || !s.is_finite()) {
        return Err(rc_err(498, "one or more variables are constant"));
    }
    let fit = fit_factor_core(
        &corr,
        names,
        means,
        sds,
        n_obs,
        &method,
        max_factors,
        mineigen,
        citerate,
        altdivisor,
        protect,
        random_start,
        seed,
        maxiter,
        tol,
        used,
        false,
    )?;
    store_factor_results(interp, &fit, &format!("factor {rest}"), None);
    if !quiet {
        print_factor_fit(&fit, blanks, false);
    }
    Ok(())
}

pub(super) fn exec_factormat_cmd(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let (main, options) = split_comma(rest);
    let toks: Vec<&str> = main.split_whitespace().collect();
    if toks.is_empty() {
        return Err(rc_err(198, "factormat requires a matrix name"));
    }
    let mat_name = toks[0];
    let mut n_obs: Option<usize> = None;
    let mut shape = "full".to_string();
    let mut names_opt: Option<Vec<String>> = None;
    let mut sds_opt: Option<Mat> = None;
    let mut means_opt: Option<Mat> = None;
    let mut forcepsd = false;
    let mut remaining: Vec<String> = Vec::new();
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if let Some(inner) = parse_paren_option(&opt, &["shape", "shap"]) {
            shape = inner.trim().to_ascii_lowercase();
        } else if let Some(inner) = parse_paren_option(&opt, &["names", "name"]) {
            names_opt = Some(split_names(strip_quotes(inner.trim())));
        } else if let Some(inner) = parse_paren_option(&opt, &["n", "nobs"]) {
            n_obs = Some(inner.trim().parse::<usize>().map_err(|_| rc_err(198, format!("invalid n({inner})")))?);
        } else if let Some(inner) = parse_paren_option(&opt, &["sds", "sd"]) {
            sds_opt = Some(parse_matrix_arg(interp, &inner)?);
        } else if let Some(inner) = parse_paren_option(&opt, &["means", "mean"]) {
            means_opt = Some(parse_matrix_arg(interp, &inner)?);
        } else if low == "forcepsd" {
            forcepsd = true;
        } else {
            remaining.push(opt);
        }
    }
    let (method, max_factors, mineigen, citerate, blanks, altdivisor, _norot, protect, random_start, seed, maxiter, tol) =
        parse_factor_options(&remaining.join(" "))?;
    let n_obs = n_obs.ok_or_else(|| rc_err(198, "option n() is required with factormat"))?;
    let sm_orig = interp.eval_matrix_expr(mat_name).ok();
    let raw = parse_matrix_arg(interp, mat_name)?;
    let mut mat = match shape.as_str() {
        "full" => {
            let p = raw.len();
            if p < 2 || raw.iter().any(|r| r.len() != p) {
                return Err(rc_err(503, "matrix must be square"));
            }
            raw
        }
        "lower" | "low" | "l" => {
            let r_raw = raw.len();
            let c_raw = raw.first().map_or(0, Vec::len);
            if r_raw == c_raw && r_raw >= 2 && raw.iter().all(|r| r.len() == r_raw) {
                let mut m = zeros(r_raw, r_raw);
                for i in 0..r_raw {
                    for j in 0..r_raw {
                        m[i][j] = if j <= i { raw[i][j] } else { raw[j][i] };
                    }
                }
                m
            } else {
                let flat: Vec<f64> = raw.iter().flatten().copied().collect();
                let p = (((1.0 + 8.0 * flat.len() as f64).sqrt() - 1.0) / 2.0).round() as usize;
                if p < 2 || p * (p + 1) / 2 != flat.len() {
                    return Err(rc_err(503, "matrix is not a lower triangular vector"));
                }
                let mut m = zeros(p, p);
                let mut k = 0;
                for i in 0..p {
                    for j in 0..=i {
                        m[i][j] = flat[k];
                        m[j][i] = flat[k];
                        k += 1;
                    }
                }
                m
            }
        }
        "upper" | "upp" | "u" => {
            let r_raw = raw.len();
            let c_raw = raw.first().map_or(0, Vec::len);
            if r_raw == c_raw && r_raw >= 2 && raw.iter().all(|r| r.len() == r_raw) {
                let mut m = zeros(r_raw, r_raw);
                for i in 0..r_raw {
                    for j in 0..r_raw {
                        m[i][j] = if j >= i { raw[i][j] } else { raw[j][i] };
                    }
                }
                m
            } else {
                let flat: Vec<f64> = raw.iter().flatten().copied().collect();
                let p = (((1.0 + 8.0 * flat.len() as f64).sqrt() - 1.0) / 2.0).round() as usize;
                if p < 2 || p * (p + 1) / 2 != flat.len() {
                    return Err(rc_err(503, "matrix is not an upper triangular vector"));
                }
                let mut m = zeros(p, p);
                let mut k = 0;
                for i in 0..p {
                    for j in i..p {
                        m[i][j] = flat[k];
                        m[j][i] = flat[k];
                        k += 1;
                    }
                }
                m
            }
        }
        other => return Err(rc_err(198, format!("unknown shape({other})"))),
    };
    let p = mat.len();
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
    let sds_vec: Vec<f64> = if let Some(ref sm) = sds_opt {
        sm.iter().flatten().copied().collect()
    } else {
        (0..p).map(|i| mat[i][i].max(0.0).sqrt()).collect()
    };
    let means_vec: Vec<f64> = means_opt
        .as_ref()
        .map(|m| m.iter().flatten().copied().collect())
        .unwrap_or_else(|| vec![0.0; p]);
    // Convert covariance matrix to correlation matrix if needed.
    let corr = super::mv_cmds::covariance_to_corr(&mat);
    let var_names: Vec<String> = if let Some(ns) = names_opt {
        ns
    } else if let Some(sm) = sm_orig.filter(|s| s.row_names.len() == p) {
        sm.row_names
    } else {
        (1..=p).map(|i| format!("c{i}")).collect()
    };
    if var_names.len() != p {
        return Err(rc_err(198, "names() length does not match matrix dimension"));
    }
    let fit = fit_factor_core(
        &corr,
        var_names,
        means_vec,
        sds_vec,
        n_obs,
        &method,
        max_factors,
        mineigen,
        citerate,
        altdivisor,
        protect,
        random_start,
        seed,
        maxiter,
        tol,
        Vec::new(),
        true,
    )?;
    store_factor_results(interp, &fit, &format!("factormat {rest}"), Some(mat_name));
    if !quiet {
        print_factor_fit(&fit, blanks, false);
    }
    Ok(())
}

pub(super) fn exec_predict_factor_cmd(interp: &mut Interpreter, rest: &str) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_factor_fit
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest);
    let (spec, qualifiers) = split_qualifiers(main)?;
    let mut mode = "regression";
    let mut norotated = false;
    for opt in split_option_tokens(options) {
        let low = opt.to_ascii_lowercase();
        if low.starts_with("bart") {
            mode = "bartlett";
        } else if low.starts_with("reg") {
            mode = "regression";
        } else if low == "norotated" || low == "norot" {
            norotated = true;
        } else if low == "notable" || low.starts_with("format(") {
            // accepted
        } else {
            return Err(rc_err(198, format!("option {opt} not allowed")));
        }
    }
    let newvars = split_names(&spec);
    if newvars.is_empty() {
        return Err(rc_err(198, "predict requires a new variable name"));
    }
    let w = compute_scoring_matrix(&fit, mode, norotated)?;
    let n_fac = fit.n_factors;
    let expanded: Vec<String> = if newvars.len() == 1 && newvars[0].ends_with('*') {
        let prefix = newvars[0].trim_end_matches('*');
        (1..=n_fac).map(|k| format!("{prefix}{k}")).collect()
    } else {
        newvars
    };
    let n_out = expanded.len().min(n_fac);
    let ds = interp.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
    let mask = interp.selected_mask(ds, &qualifiers)?;
    let col_idx: Vec<usize> = fit.names.iter().map(|n| ds.column_index(n)).collect::<Result<_, _>>()?;
    let n_rows = ds.row_count();
    let mut out = vec![vec![Cell::Missing; n_rows]; n_out];
    for r in 0..n_rows {
        if !mask[r] {
            continue;
        }
        let mut z = Vec::with_capacity(fit.names.len());
        let mut ok = true;
        for (j, &c) in col_idx.iter().enumerate() {
            match ds.rows[r][c].as_number() {
                Some(v) => z.push((v - fit.means[j]) / fit.sds[j].max(1e-30)),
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
            let s: f64 = z.iter().enumerate().map(|(j, &zj)| zj * w[j][k]).sum();
            out[k][r] = Cell::Number(s);
        }
    }
    for (k, vals) in out.into_iter().enumerate() {
        put_variable(interp, &expanded[k], VariableType::Float, vals)?;
    }
    Ok(())
}

pub(super) fn exec_factor_estat(interp: &mut Interpreter, rest: &str, quiet: bool) -> Result<(), String> {
    let fit = interp
        .mv_state
        .last_factor_fit
        .clone()
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
    let (main, options) = split_comma(rest.trim());
    let (sub, _) = split_word(main.trim());
    let sub_low = sub.to_ascii_lowercase();
    let opt_low = options.to_ascii_lowercase();
    let norotated = opt_low.contains("norot");
    let p = fit.names.len();
    let f = fit.n_factors;
    interp.r_results.clear();
    interp.r_matrices.clear();
    if sub_low.starts_with("smc") {
        if !quiet {
            println!("Squared multiple correlations of variables with all other variables");
            println!();
            println!("    {:>14}      smc", "Variable");
            for i in 0..p {
                println!("    {:>14}   {:>7.4}", fit.names[i], fit.smc[i]);
            }
        }
        let mut sm = StataMatrix::new(1, p, fit.smc.clone());
        sm.col_names = fit.names.clone();
        interp.r_matrices.insert("smc".to_string(), sm);
        return Ok(());
    }
    if sub_low.starts_with("kmo") {
        let (kmo_var, overall) = compute_kmo(&fit.corr);
        if !quiet {
            println!("Kaiser-Meyer-Olkin measure of sampling adequacy");
            println!();
            println!("    {:>14}      kmo", "Variable");
            for i in 0..p {
                println!("    {:>14}   {:>7.4}", fit.names[i], kmo_var[i]);
            }
            println!("    {:>14}   {:>7.4}", "Overall", overall);
        }
        let mut sm = StataMatrix::new(1, p, kmo_var);
        sm.col_names = fit.names.clone();
        interp.r_matrices.insert("kmow".to_string(), sm);
        interp.r_results.insert("kmo".to_string(), Cell::Number(overall));
        return Ok(());
    }
    if sub_low.starts_with("anti") {
        let (acov, acorr) = compute_anti_image(&fit.corr);
        if !quiet && !opt_low.contains("nocov") {
            println!("Anti-image covariance matrix");
            print_named_mat(&fit.names, &acov);
        }
        if !quiet && !opt_low.contains("nocorr") {
            println!("Anti-image correlation matrix");
            print_named_mat(&fit.names, &acorr);
        }
        let mut m1 = to_stata_matrix(p, p, &acov);
        m1.row_names = fit.names.clone();
        m1.col_names = fit.names.clone();
        let mut m2 = to_stata_matrix(p, p, &acorr);
        m2.row_names = fit.names.clone();
        m2.col_names = fit.names.clone();
        interp.r_matrices.insert("acov".to_string(), m1);
        interp.r_matrices.insert("acorr".to_string(), m2);
        return Ok(());
    }
    if sub_low.starts_with("common") {
        let phi = fit.active_phi(norotated);
        let fnames: Vec<String> = (1..=f).map(|k| format!("Factor{k}")).collect();
        if !quiet {
            println!("Correlation matrix of the common factors");
            print_named_mat(&fnames, &phi);
        }
        let mut sm = to_stata_matrix(f, f, &phi);
        sm.row_names = fnames.clone();
        sm.col_names = fnames;
        interp.r_matrices.insert("Phi".to_string(), sm);
        return Ok(());
    }
    if sub_low.starts_with("struct") {
        let l = fit.active_l(norotated);
        let phi = fit.active_phi(norotated);
        let st = matmul(l, &phi);
        let fnames: Vec<String> = (1..=f).map(|k| format!("Factor{k}")).collect();
        if !quiet {
            println!("Factor structure matrix (correlations between variables and common factors)");
            print_rect_mat(&fit.names, &fnames, &st);
        }
        let mut sm = to_stata_matrix(p, f, &st);
        sm.row_names = fit.names.clone();
        sm.col_names = fnames;
        interp.r_matrices.insert("st".to_string(), sm);
        return Ok(());
    }
    if sub_low.starts_with("resid") {
        let l = fit.active_l(norotated);
        let phi = fit.active_phi(norotated);
        let fitted = add(&matmul(&matmul(l, &phi), &transpose(l)), &diag_mat(&fit.psi));
        let res = crate::mv::sub(&fit.corr, &fitted);
        if !quiet {
            if opt_low.contains("obs") {
                println!("Observed correlation matrix");
                print_named_mat(&fit.names, &fit.corr);
            }
            if opt_low.contains("fit") {
                println!("Fitted correlation matrix");
                print_named_mat(&fit.names, &fitted);
            }
            println!("Raw residuals (observed - fitted)");
            print_named_mat(&fit.names, &res);
        }
        let mut sm = to_stata_matrix(p, p, &res);
        sm.row_names = fit.names.clone();
        sm.col_names = fit.names.clone();
        interp.r_matrices.insert("res".to_string(), sm);
        if opt_low.contains("sres") {
            let nf = (fit.n_obs as f64).sqrt();
            let mut sres = zeros(p, p);
            for i in 0..p {
                for j in 0..p {
                    let denom = (fitted[i][j] * fitted[i][j] + fitted[i][i] * fitted[j][j]).max(1e-30).sqrt();
                    sres[i][j] = nf * (fit.corr[i][j] - fitted[i][j]) / denom;
                }
            }
            if !quiet {
                println!("Standardized residuals (Joreskog and Sorbom)");
                print_named_mat(&fit.names, &sres);
            }
            let mut ssm = to_stata_matrix(p, p, &sres);
            ssm.row_names = fit.names.clone();
            ssm.col_names = fit.names.clone();
            interp.r_matrices.insert("sres".to_string(), ssm);
        }
        return Ok(());
    }
    if sub_low.starts_with("rotatecompare") {
        let fnames: Vec<String> = (1..=f).map(|k| format!("Factor{k}")).collect();
        if !quiet {
            println!("Unrotated factor loadings");
            print_rect_mat(&fit.names, &fnames, &fit.unrot_l);
            if let Some(ref rl) = fit.rot_l {
                println!("Rotated factor loadings ({})", fit.rot_label.as_deref().unwrap_or("rotated"));
                print_rect_mat(&fit.names, &fnames, rl);
            } else {
                println!("(no rotated solution available)");
            }
        }
        return Ok(());
    }
    if sub_low.starts_with("factor") || sub_low == "fac" {
        if p < 3 {
            return Err(rc_err(102, "estat factors requires at least 3 variables"));
        }
        let max_k = split_option_tokens(options)
            .iter()
            .find_map(|o| parse_paren_option(o, &["factors", "fac", "f"]).and_then(|s| s.trim().parse::<usize>().ok()))
            .unwrap_or(f.max(1))
            .min(p - 1);
        let mut stats = zeros(max_k, 5);
        if !quiet {
            println!("Factor analysis with different numbers of factors (maximum likelihood)");
            println!("    #factors       loglik    df_m   df_r          AIC          BIC");
        }
        for q in 1..=max_k {
            if let Ok((_ev, _l, _psi, _hey, ll, _ll0, _c1, df1)) =
                fit_ml_factors(&fit.corr, q, fit.n_obs, 0, false, None, 200, 1e-6)
            {
                let df_m = (p * q).saturating_sub(q * (q.saturating_sub(1)) / 2) + p;
                let aic = -2.0 * ll + 2.0 * df_m as f64;
                let bic = -2.0 * ll + df_m as f64 * (fit.n_obs as f64).ln();
                stats[q - 1] = vec![ll, df_m as f64, df1 as f64, aic, bic];
                if !quiet {
                    println!("    {:>8}   {:>10.5}   {:>5}  {:>5}   {:>10.4}   {:>10.4}", q, ll, df_m, df1, aic, bic);
                }
            }
        }
        let mut sm = to_stata_matrix(max_k, 5, &stats);
        sm.col_names = vec!["ll".into(), "df_m".into(), "df_r".into(), "AIC".into(), "BIC".into()];
        interp.r_matrices.insert("stats".to_string(), sm);
        return Ok(());
    }
    if sub_low.starts_with("summar") || sub_low == "sum" {
        if fit.from_matrix {
            return Err(rc_err(321, "estat summarize not valid after factormat"));
        }
        if !quiet {
            println!("Estimation sample summary (factor, N = {})", fit.n_obs);
            println!("    {:>14} {:>12} {:>12}", "Variable", "Mean", "Std. dev.");
            for i in 0..p {
                println!("    {:>14} {:>12.5} {:>12.5}", fit.names[i], fit.means[i], fit.sds[i]);
            }
        }
        return Ok(());
    }
    Err(rc_err(321, format!("estat {sub} is not valid after factor")))
}

pub(super) fn compute_anti_image(corr: &Mat) -> (Mat, Mat) {
    let p = corr.len();
    let inv = inverse(corr).unwrap_or_else(|_| eye(p));
    let mut acov = zeros(p, p);
    let mut acorr = zeros(p, p);
    for i in 0..p {
        for j in 0..p {
            let dii = inv[i][i].abs().max(1e-30);
            let djj = inv[j][j].abs().max(1e-30);
            acov[i][j] = if i == j { 1.0 / dii } else { inv[i][j] / (dii * djj) };
            acorr[i][j] = if i == j {
                1.0
            } else {
                -inv[i][j] / (dii * djj).sqrt()
            };
        }
    }
    (acov, acorr)
}

pub(super) fn compute_kmo(corr: &Mat) -> (Vec<f64>, f64) {
    let p = corr.len();
    let (_, acorr) = compute_anti_image(corr);
    let mut total_r2 = 0.0;
    let mut total_p2 = 0.0;
    let mut per_var = vec![0.0; p];
    for i in 0..p {
        let mut r2 = 0.0;
        let mut p2 = 0.0;
        for j in 0..p {
            if i == j {
                continue;
            }
            r2 += corr[i][j] * corr[i][j];
            p2 += acorr[i][j] * acorr[i][j];
        }
        per_var[i] = if r2 + p2 > 0.0 { r2 / (r2 + p2) } else { f64::NAN };
        total_r2 += r2;
        total_p2 += p2;
    }
    let overall = if total_r2 + total_p2 > 0.0 {
        total_r2 / (total_r2 + total_p2)
    } else {
        f64::NAN
    };
    (per_var, overall)
}

fn diag_mat(d: &[f64]) -> Mat {
    let mut m = zeros(d.len(), d.len());
    for (i, &v) in d.iter().enumerate() {
        m[i][i] = v;
    }
    m
}

fn print_named_mat(names: &[String], m: &Mat) {
    let p = names.len();
    print!("{:>14}", "");
    for nm in names {
        print!(" {:>9}", nm);
    }
    println!();
    for i in 0..p {
        print!("{:>14}", names[i]);
        for j in 0..p {
            print!(" {:>9.4}", m[i][j]);
        }
        println!();
    }
}

fn print_rect_mat(rnames: &[String], cnames: &[String], m: &Mat) {
    print!("{:>14}", "");
    for nm in cnames {
        print!(" {:>9}", nm);
    }
    println!();
    for (i, rn) in rnames.iter().enumerate() {
        print!("{:>14}", rn);
        for j in 0..cnames.len() {
            print!(" {:>9.4}", m[i][j]);
        }
        println!();
    }
}
