#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments, dead_code)]
//! `meta psycorr` — Psychometric meta-analysis (Schmidt & Hunter 2015,
//! Hunter, Schmidt & Le 2006, Le et al. 2016, Dahlke & Wiernik 2020).

use std::f64::consts::FRAC_1_SQRT_2;

use dta::stata::dta::variable_type::VariableType;

use crate::dataset::Dataset;
use crate::errors::rc_err;
use crate::regression::normal_inv_cdf;
use crate::rng::Mt64;

use super::{
    clear_meta_all, fmt_level, get_char, read_num_col, read_str_col, set_char,
    set_or_replace_num_var, set_or_replace_str_var, z_crit, MetaMethod, MetaModel, MetaSettings,
    METAPSYCH_MARKER,
};

pub fn serialize_dich(d: &DichSpec) -> String {
    match d {
        DichSpec::Constant(v) => format!("const:{v}"),
        DichSpec::Var(s) => format!("var:{s}"),
    }
}

pub fn deserialize_dich(s: &str) -> Option<DichSpec> {
    if let Some(rest) = s.strip_prefix("const:") {
        rest.parse::<f64>().ok().map(DichSpec::Constant)
    } else if let Some(rest) = s.strip_prefix("var:") {
        if rest.is_empty() { None } else { Some(DichSpec::Var(rest.to_string())) }
    } else if let Ok(v) = s.parse::<f64>() {
        Some(DichSpec::Constant(v))
    } else if !s.is_empty() {
        Some(DichSpec::Var(s.to_string()))
    } else {
        None
    }
}

pub fn serialize_impute(spec: &ImputeSpec) -> String {
    match spec {
        ImputeSpec::Perfect => "perfect".to_string(),
        ImputeSpec::Mean => "mean".to_string(),
        ImputeSpec::Wmean => "wmean".to_string(),
        ImputeSpec::None => "none".to_string(),
        ImputeSpec::Bootstrap { seed: Some(s) } => format!("bootstrap:{s}"),
        ImputeSpec::Bootstrap { seed: None } => "bootstrap".to_string(),
    }
}

pub fn deserialize_impute(s: &str) -> ImputeSpec {
    let t = s.trim();
    if let Some(seed_s) = t.strip_prefix("bootstrap:") {
        return ImputeSpec::Bootstrap {
            seed: seed_s.parse::<u64>().ok(),
        };
    }
    match t.to_ascii_lowercase().as_str() {
        "perfect" => ImputeSpec::Perfect,
        "mean" => ImputeSpec::Mean,
        "wmean" => ImputeSpec::Wmean,
        "none" => ImputeSpec::None,
        _ => ImputeSpec::Bootstrap { seed: None },
    }
}

pub fn load_psycorr_options_from_dataset(ds: &Dataset, ms: &MetaSettings) -> MetaPsycorrOptions {
    let relx_idvar = get_char(ds, "_meta_relx_idvar").filter(|s| !s.is_empty());
    let relx_idrest = get_char(ds, "_meta_relx_idrest").as_deref() == Some("1");
    let rely_idvar = get_char(ds, "_meta_rely_idvar").filter(|s| !s.is_empty());
    let rely_idrest = get_char(ds, "_meta_rely_idrest").as_deref() == Some("1");
    let ux_idvar = get_char(ds, "_meta_ux_idvar").filter(|s| !s.is_empty());
    let ux_idobs = get_char(ds, "_meta_ux_idobs").as_deref() == Some("1");
    let uy_idvar = get_char(ds, "_meta_uy_idvar").filter(|s| !s.is_empty());
    let uy_idobs = get_char(ds, "_meta_uy_idobs").as_deref() == Some("1");

    let xrel = get_char(ds, "_meta_rxxu")
        .filter(|s| !s.is_empty())
        .map(|v| RelSpec {
            var: v,
            unrestricted: true,
            idvar: relx_idvar.clone(),
            idvar_is_restricted: relx_idrest,
        })
        .or_else(|| {
            get_char(ds, "_meta_rxxr").filter(|s| !s.is_empty()).map(|v| RelSpec {
                var: v,
                unrestricted: false,
                idvar: relx_idvar,
                idvar_is_restricted: relx_idrest,
            })
        });
    let yrel = get_char(ds, "_meta_ryyu")
        .filter(|s| !s.is_empty())
        .map(|v| RelSpec {
            var: v,
            unrestricted: true,
            idvar: rely_idvar.clone(),
            idvar_is_restricted: rely_idrest,
        })
        .or_else(|| {
            get_char(ds, "_meta_ryyr").filter(|s| !s.is_empty()).map(|v| RelSpec {
                var: v,
                unrestricted: false,
                idvar: rely_idvar,
                idvar_is_restricted: rely_idrest,
            })
        });
    let xuratio = get_char(ds, "_meta_ut")
        .filter(|s| !s.is_empty())
        .map(|v| URatioSpec {
            var: v,
            is_true: true,
            idvar: ux_idvar.clone(),
            idvar_is_observed: ux_idobs,
        })
        .or_else(|| {
            get_char(ds, "_meta_ux").filter(|s| !s.is_empty()).map(|v| URatioSpec {
                var: v,
                is_true: false,
                idvar: ux_idvar,
                idvar_is_observed: ux_idobs,
            })
        });
    let yuratio = get_char(ds, "_meta_up")
        .filter(|s| !s.is_empty())
        .map(|v| URatioSpec {
            var: v,
            is_true: true,
            idvar: uy_idvar.clone(),
            idvar_is_observed: uy_idobs,
        })
        .or_else(|| {
            get_char(ds, "_meta_uy").filter(|s| !s.is_empty()).map(|v| URatioSpec {
                var: v,
                is_true: false,
                idvar: uy_idvar,
                idvar_is_observed: uy_idobs,
            })
        });

    let direct = match get_char(ds, "_meta_psy_direct").as_deref() {
        Some("1") => true,
        Some("0") => false,
        _ => get_char(ds, "_meta_rrtype").unwrap_or_default().contains("drr"),
    };
    let xdich = get_char(ds, "_meta_xdich_spec")
        .as_deref()
        .and_then(deserialize_dich);
    let ydich = get_char(ds, "_meta_ydich_spec")
        .as_deref()
        .and_then(deserialize_dich);
    let impute = get_char(ds, "_meta_impute_spec")
        .as_deref()
        .map(deserialize_impute)
        .unwrap_or(ImputeSpec::Bootstrap { seed: None });

    MetaPsycorrOptions {
        xrel,
        yrel,
        xuratio,
        yuratio,
        direct,
        nu_var: get_char(ds, "_meta_nu").filter(|s| !s.is_empty()),
        signrxz_var: get_char(ds, "_meta_signrxzvar").filter(|s| !s.is_empty()),
        signryz_var: get_char(ds, "_meta_signryzvar").filter(|s| !s.is_empty()),
        xdich,
        ydich,
        small: get_char(ds, "_meta_small").as_deref() == Some("small"),
        impute,
        studylabel: ms.studylabel_var.clone(),
        eslabel: Some(ms.eslabel.clone()),
        level: ms.level,
        nometashow: ms.nometashow,
        model: ms.model,
        method: ms.method,
        cmdline: ms.setcmdline.clone(),
    }
}

#[derive(Debug, Clone)]
pub struct RelSpec {
    pub var: String,
    pub unrestricted: bool,
    pub idvar: Option<String>,
    pub idvar_is_restricted: bool,
}

#[derive(Debug, Clone)]
pub struct URatioSpec {
    pub var: String,
    pub is_true: bool,
    pub idvar: Option<String>,
    pub idvar_is_observed: bool,
}

#[derive(Debug, Clone)]
pub enum ImputeSpec {
    Bootstrap { seed: Option<u64> },
    Perfect,
    Mean,
    Wmean,
    None,
}

impl ImputeSpec {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Bootstrap { .. } => "bootstrap",
            Self::Perfect => "perfect",
            Self::Mean => "mean",
            Self::Wmean => "wmean",
            Self::None => "none",
        }
    }
}

#[derive(Debug, Clone)]
pub enum DichSpec {
    Constant(f64),
    Var(String),
}

#[derive(Debug, Clone)]
pub struct MetaPsycorrOptions {
    pub xrel: Option<RelSpec>,
    pub yrel: Option<RelSpec>,
    pub xuratio: Option<URatioSpec>,
    pub yuratio: Option<URatioSpec>,
    pub direct: bool,
    pub nu_var: Option<String>,
    pub signrxz_var: Option<String>,
    pub signryz_var: Option<String>,
    pub xdich: Option<DichSpec>,
    pub ydich: Option<DichSpec>,
    pub small: bool,
    pub impute: ImputeSpec,
    pub studylabel: Option<String>,
    pub eslabel: Option<String>,
    pub level: f64,
    pub nometashow: bool,
    pub model: MetaModel,
    pub method: MetaMethod,
    pub cmdline: String,
}

fn std_norm_pdf(x: f64) -> f64 {
    (FRAC_1_SQRT_2 / std::f64::consts::PI.sqrt()) * (-0.5 * x * x).exp()
}

/// Thorndike Case II transformation `h(u, r)`.
fn h_rr(u: f64, r: f64) -> f64 {
    if !u.is_finite() || !r.is_finite() || u <= 0.0 {
        return f64::NAN;
    }
    let u2 = u * u;
    r / (u * (((1.0 / u2) - 1.0) * r * r + 1.0).sqrt())
}

fn impute_artifact(vals: &mut [f64], n_obs: &[f64], mask: &[bool], spec: &ImputeSpec, rng: &mut Mt64) -> usize {
    let available: Vec<(f64, f64)> = vals
        .iter()
        .zip(n_obs.iter())
        .enumerate()
        .filter(|(i, (&v, &nn))| mask[*i] && v.is_finite() && v > 0.0 && v <= 1.0 && nn.is_finite() && nn > 0.0)
        .map(|(_, (&v, &nn))| (v, nn))
        .collect();
    let mut n_imp = 0usize;
    if available.is_empty() {
        return 0;
    }
    match spec {
        ImputeSpec::None => return 0,
        ImputeSpec::Perfect => {
            for (i, v) in vals.iter_mut().enumerate() {
                if mask[i] && !v.is_finite() {
                    *v = 1.0;
                    n_imp += 1;
                }
            }
        }
        ImputeSpec::Mean => {
            let m = available.iter().map(|(v, _)| *v).sum::<f64>() / available.len() as f64;
            for (i, v) in vals.iter_mut().enumerate() {
                if mask[i] && !v.is_finite() {
                    *v = m;
                    n_imp += 1;
                }
            }
        }
        ImputeSpec::Wmean => {
            let sw = available.iter().map(|(_, nn)| *nn).sum::<f64>();
            let wm = available.iter().map(|(v, nn)| v * nn).sum::<f64>() / sw;
            for (i, v) in vals.iter_mut().enumerate() {
                if mask[i] && !v.is_finite() {
                    *v = wm;
                    n_imp += 1;
                }
            }
        }
        ImputeSpec::Bootstrap { .. } => {
            let len = available.len();
            for (i, v) in vals.iter_mut().enumerate() {
                if mask[i] && !v.is_finite() {
                    let idx = (((rng.next_u64() as f64) / ((u64::MAX as f64) + 1.0)) * len as f64)
                        .floor() as usize;
                    let idx = idx.min(len - 1);
                    *v = available[idx].0;
                    n_imp += 1;
                }
            }
        }
    }
    n_imp
}

/// Approximate sampling variance of sqrt(r_xx) for Dahlke & Wiernik (2020) BVIRR.
fn var_q_from_rxx(rxx: f64, n: f64) -> f64 {
    if !rxx.is_finite() || !n.is_finite() || n <= 1.0 || rxx <= 0.0 {
        return 0.0;
    }
    let var_r = ((1.0 - rxx * rxx) * (1.0 - rxx * rxx)) / (n - 1.0);
    // Delta method: d(sqrt(r))/dr = 1/(2*sqrt(r))
    var_r / (4.0 * rxx)
}

#[derive(Debug, Clone)]
pub struct PsycorrReport {
    pub settings: MetaSettings,
    pub xrel_imp: usize,
    pub yrel_imp: usize,
    pub ux_imp: usize,
    pub uy_imp: usize,
    pub impute_method: String,
    pub has_initial_artifacts: bool,
    pub xrel_type: Option<String>,
    pub yrel_type: Option<String>,
    pub ux_type: Option<String>,
    pub uy_type: Option<String>,
    pub rr_type_label: Option<String>,
}

pub fn run_meta_psycorr(
    ds: &mut Dataset,
    rvar: &str,
    nvar: &str,
    opts: &MetaPsycorrOptions,
    mask: &[bool],
) -> Result<PsycorrReport, String> {
    let k = ds.row_count();
    let r_raw = read_num_col(ds, rvar)?;
    let n_raw = read_num_col(ds, nvar)?;

    let xrel_id = if let Some(ref s) = opts.xrel {
        if let Some(ref idv) = s.idvar {
            Some(read_num_col(ds, idv)?)
        } else {
            None
        }
    } else {
        None
    };
    let yrel_id = if let Some(ref s) = opts.yrel {
        if let Some(ref idv) = s.idvar {
            Some(read_num_col(ds, idv)?)
        } else {
            None
        }
    } else {
        None
    };
    let ux_id = if let Some(ref s) = opts.xuratio {
        if let Some(ref idv) = s.idvar {
            Some(read_num_col(ds, idv)?)
        } else {
            None
        }
    } else {
        None
    };
    let uy_id = if let Some(ref s) = opts.yuratio {
        if let Some(ref idv) = s.idvar {
            Some(read_num_col(ds, idv)?)
        } else {
            None
        }
    } else {
        None
    };

    // Check nu() requirement for BVIRR with unrestricted reliability (including mixed indicators)
    let is_bivariate_rr = opts.xuratio.is_some() && opts.yuratio.is_some();
    let is_bvirr = is_bivariate_rr && !opts.direct;
    let is_bvdrr = is_bivariate_rr && opts.direct;
    let rel_has_unrest = |spec: &Option<RelSpec>, id_col: &Option<Vec<f64>>| -> bool {
        match (spec, id_col) {
            (Some(s), Some(idv)) => (0..k).any(|i| {
                mask[i]
                    && idv[i].is_finite()
                    && ((s.idvar_is_restricted && idv[i] == 0.0)
                        || (!s.idvar_is_restricted && idv[i] != 0.0))
            }),
            (Some(s), None) => s.unrestricted,
            (None, _) => false,
        }
    };
    let has_unrest_rel = rel_has_unrest(&opts.xrel, &xrel_id) || rel_has_unrest(&opts.yrel, &yrel_id);
    if is_bvirr && has_unrest_rel && opts.nu_var.is_none() {
        return Err(rc_err(
            198,
            "nu() is required with bivariate indirect range restriction and unrestricted reliability estimates",
        ));
    }

    // Step 1: initial artifacts (dichotomization and small-sample bias)
    let xdich_vals: Option<Vec<f64>> = match opts.xdich {
        Some(DichSpec::Constant(p)) => Some(vec![p; k]),
        Some(DichSpec::Var(ref vn)) => Some(read_num_col(ds, vn)?),
        None => None,
    };
    let ydich_vals: Option<Vec<f64>> = match opts.ydich {
        Some(DichSpec::Constant(p)) => Some(vec![p; k]),
        Some(DichSpec::Var(ref vn)) => Some(read_num_col(ds, vn)?),
        None => None,
    };
    let has_init = xdich_vals.is_some() || ydich_vals.is_some() || opts.small;

    // Sample-size weighted average of raw observed correlations for var(r)
    let mut sum_n_raw = 0.0;
    let mut sum_nr_raw = 0.0;
    for i in 0..k {
        if mask[i] && r_raw[i].is_finite() && n_raw[i].is_finite() && n_raw[i] > 1.0 {
            sum_n_raw += n_raw[i];
            sum_nr_raw += n_raw[i] * r_raw[i];
        }
    }
    let _rbar_raw = if sum_n_raw > 0.0 { sum_nr_raw / sum_n_raw } else { 0.0 };

    let mut r_star = vec![f64::NAN; k];
    let mut n_star = vec![f64::NAN; k];
    let mut a_pre_vec = vec![1.0_f64; k];
    for i in 0..k {
        if !mask[i] {
            continue;
        }
        if !(r_raw[i].is_finite() && n_raw[i].is_finite() && n_raw[i] > 1.0) {
            continue;
        }
        let mut a_pre = 1.0;
        if let Some(ref xv) = xdich_vals {
            let p = xv[i];
            if !p.is_finite() || p <= 0.0 || p >= 1.0 {
                continue;
            }
            let z = normal_inv_cdf(p);
            a_pre *= std_norm_pdf(z) / (p * (1.0 - p)).sqrt();
        }
        if let Some(ref yv) = ydich_vals {
            let p = yv[i];
            if !p.is_finite() || p <= 0.0 || p >= 1.0 {
                continue;
            }
            let z = normal_inv_cdf(p);
            a_pre *= std_norm_pdf(z) / (p * (1.0 - p)).sqrt();
        }
        if opts.small {
            a_pre *= (2.0 * n_raw[i] - 2.0) / (2.0 * n_raw[i] - 1.0);
        }
        a_pre_vec[i] = a_pre;
        let rs = r_raw[i] / a_pre;
        r_star[i] = rs;
        if has_init {
            let var_r_obs = ((1.0 - r_raw[i] * r_raw[i]) * (1.0 - r_raw[i] * r_raw[i]))
                / (n_raw[i] - 1.0);
            let var_rs = var_r_obs / (a_pre * a_pre);
            let om = 1.0 - rs * rs;
            let ns = ((om * om) / var_rs + 1.0).ceil();
            n_star[i] = ns.max(2.0);
        } else {
            n_star[i] = n_raw[i];
        }
    }

    // Recompute sample-size weighted mean of r_star
    let mut sum_ns = 0.0;
    let mut sum_nrs = 0.0;
    for i in 0..k {
        if mask[i] && r_star[i].is_finite() && n_star[i].is_finite() && n_star[i] > 1.0 {
            sum_ns += n_star[i];
            sum_nrs += n_star[i] * r_star[i];
        }
    }
    let rbar = if sum_ns > 0.0 { sum_nrs / sum_ns } else { 0.0 };
    let v_obs: Vec<f64> = (0..k)
        .map(|i| {
            if n_star[i].is_finite() && n_star[i] > 1.0 {
                let om = 1.0 - rbar * rbar;
                (om * om) / (n_star[i] - 1.0)
            } else {
                f64::NAN
            }
        })
        .collect();

    // Seed RNG for bootstrap imputation
    let seed = match opts.impute {
        ImputeSpec::Bootstrap { seed: Some(s) } => s,
        _ => 123456789u64,
    };
    let mut rng = Mt64::new(seed);

    // Read and impute artifacts
    let mut xrel_raw = if let Some(ref s) = opts.xrel {
        Some(read_num_col(ds, &s.var)?)
    } else {
        None
    };
    let mut yrel_raw = if let Some(ref s) = opts.yrel {
        Some(read_num_col(ds, &s.var)?)
    } else {
        None
    };
    let mut ux_raw = if let Some(ref s) = opts.xuratio {
        Some(read_num_col(ds, &s.var)?)
    } else {
        None
    };
    let mut uy_raw = if let Some(ref s) = opts.yuratio {
        Some(read_num_col(ds, &s.var)?)
    } else {
        None
    };
    let nu_vals = if let Some(ref vn) = opts.nu_var {
        Some(read_num_col(ds, vn)?)
    } else {
        None
    };
    let srxz_vals = if let Some(ref vn) = opts.signrxz_var {
        Some(read_num_col(ds, vn)?)
    } else {
        None
    };
    let sryz_vals = if let Some(ref vn) = opts.signryz_var {
        Some(read_num_col(ds, vn)?)
    } else {
        None
    };

    let xrel_imp = if let Some(ref mut v) = xrel_raw {
        impute_artifact(v, &n_star, mask, &opts.impute, &mut rng)
    } else {
        0
    };
    let yrel_imp = if let Some(ref mut v) = yrel_raw {
        impute_artifact(v, &n_star, mask, &opts.impute, &mut rng)
    } else {
        0
    };
    let ux_imp = if let Some(ref mut v) = ux_raw {
        impute_artifact(v, &n_star, mask, &opts.impute, &mut rng)
    } else {
        0
    };
    let uy_imp = if let Some(ref mut v) = uy_raw {
        impute_artifact(v, &n_star, mask, &opts.impute, &mut rng)
    } else {
        0
    };

    let mut es_out = vec![f64::NAN; k];
    let mut se_out = vec![f64::NAN; k];
    let mut a_big = vec![f64::NAN; k];
    let mut a_small = vec![1.0_f64; k];
    let mut rxxr_out = vec![f64::NAN; k];
    let mut rxxu_out = vec![f64::NAN; k];
    let mut ryyr_out = vec![f64::NAN; k];
    let mut ryyu_out = vec![f64::NAN; k];
    let mut ux_out = vec![f64::NAN; k];
    let mut ut_out = vec![f64::NAN; k];
    let mut uy_out = vec![f64::NAN; k];
    let mut up_out = vec![f64::NAN; k];
    let mut rty_out = vec![f64::NAN; k];
    let mut rxp_out = vec![f64::NAN; k];
    let mut rtp_out = vec![f64::NAN; k];

    let has_xrr = opts.xuratio.is_some();
    let has_yrr = opts.yuratio.is_some();
    let is_uvx = has_xrr && !has_yrr;
    let is_uvy = has_yrr && !has_xrr;
    let is_barebones = opts.xrel.is_none()
        && opts.yrel.is_none()
        && !has_xrr
        && !has_yrr
        && !has_init;

    // Precompute sample-size weighted artifact means for BVIRR delta-method variances
    // (Dahlke & Wiernik 2020 Appendix C, matching Stata 19 `meta psycorr`).
    let wmean_col = |vals: Option<&Vec<f64>>, sqrt_vals: bool| -> f64 {
        let Some(col) = vals else { return 1.0 };
        let mut sw = 0.0;
        let mut sv = 0.0;
        for i in 0..k {
            if mask[i] && n_star[i].is_finite() && n_star[i] > 1.0 && col[i].is_finite() {
                let x = if sqrt_vals { col[i].max(0.0).sqrt() } else { col[i] };
                sw += n_star[i];
                sv += n_star[i] * x;
            }
        }
        if sw > 0.0 { sv / sw } else { 1.0 }
    };
    let ux_bar = wmean_col(ux_raw.as_ref(), false);
    let uy_bar = wmean_col(uy_raw.as_ref(), false);
    let qxr_bar = wmean_col(xrel_raw.as_ref(), true);
    let qyr_bar = wmean_col(yrel_raw.as_ref(), true);

    for i in 0..k {
        if !mask[i] {
            continue;
        }
        let rxy = r_star[i];
        let nn = n_star[i];
        let vj = v_obs[i];
        if !rxy.is_finite() || !nn.is_finite() || !vj.is_finite() {
            continue;
        }
        // Skip observations with missing active indicator variables
        if xrel_id.as_ref().is_some_and(|idv| !idv[i].is_finite())
            || yrel_id.as_ref().is_some_and(|idv| !idv[i].is_finite())
            || ux_id.as_ref().is_some_and(|idv| !idv[i].is_finite())
            || uy_id.as_ref().is_some_and(|idv| !idv[i].is_finite())
        {
            continue;
        }
        // Determine whether study i's x/y reliability is restricted
        let x_is_rest = match (&opts.xrel, &xrel_id) {
            (Some(spec), Some(idv)) => {
                if spec.idvar_is_restricted {
                    idv[i] != 0.0
                } else {
                    idv[i] == 0.0
                }
            }
            (Some(spec), None) => !spec.unrestricted,
            (None, _) => true,
        };
        let y_is_rest = match (&opts.yrel, &yrel_id) {
            (Some(spec), Some(idv)) => {
                if spec.idvar_is_restricted {
                    idv[i] != 0.0
                } else {
                    idv[i] == 0.0
                }
            }
            (Some(spec), None) => !spec.unrestricted,
            (None, _) => true,
        };
        let ux_is_obs = match (&opts.xuratio, &ux_id) {
            (Some(spec), Some(idv)) => {
                if spec.idvar_is_observed {
                    idv[i] != 0.0
                } else {
                    idv[i] == 0.0
                }
            }
            (Some(spec), None) => !spec.is_true,
            (None, _) => true,
        };
        let uy_is_obs = match (&opts.yuratio, &uy_id) {
            (Some(spec), Some(idv)) => {
                if spec.idvar_is_observed {
                    idv[i] != 0.0
                } else {
                    idv[i] == 0.0
                }
            }
            (Some(spec), None) => !spec.is_true,
            (None, _) => true,
        };

        let rx_val = xrel_raw.as_ref().map(|v| v[i]).unwrap_or(1.0);
        let ry_val = yrel_raw.as_ref().map(|v| v[i]).unwrap_or(1.0);
        if (opts.xrel.is_some() && !rx_val.is_finite())
            || (opts.yrel.is_some() && !ry_val.is_finite())
        {
            continue;
        }
        let ux_val = ux_raw.as_ref().map(|v| v[i]).unwrap_or(1.0);
        let uy_val = uy_raw.as_ref().map(|v| v[i]).unwrap_or(1.0);
        if (has_xrr && !ux_val.is_finite()) || (has_yrr && !uy_val.is_finite()) {
            continue;
        }

        if is_barebones {
            es_out[i] = rxy;
            se_out[i] = vj.sqrt();
            a_big[i] = 1.0;
            a_small[i] = 1.0;
            continue;
        }

        if !has_xrr && !has_yrr {
            // Measurement error only (or initial artifacts only)
            let rxx = rx_val;
            let ryy = ry_val;
            rxxr_out[i] = rxx;
            ryyr_out[i] = ryy;
            let rty = rxy / rxx.sqrt();
            let rxp = rxy / ryy.sqrt();
            let rtp = rxy / (rxx * ryy).sqrt();
            rty_out[i] = rty;
            rxp_out[i] = rxp;
            rtp_out[i] = rtp;
            let att = (rxx * ryy).sqrt();
            a_big[i] = att;
            a_small[i] = 1.0;
            es_out[i] = rtp;
            se_out[i] = (vj / (att * att)).sqrt();
            continue;
        }

        if is_uvx {
            // Univariate range restriction in X (direct or indirect)
            let (ux, ut, rxxr, rxxu) = resolve_uni_artifacts(
                ux_val, ux_is_obs, rx_val, x_is_rest, opts.direct,
            );
            let ryy_r = if y_is_rest {
                ry_val
            } else {
                let u_eff = if opts.direct { ux } else { ut };
                1.0 - (1.0 - ry_val) * (1.0 - rxy * rxy * (1.0 - 1.0 / (u_eff * u_eff)))
            };
            let ryy_u = if !y_is_rest {
                ry_val
            } else {
                let u_eff = if opts.direct { ux } else { ut };
                1.0 - (1.0 - ry_val) / (1.0 - rxy * rxy * (1.0 - 1.0 / (u_eff * u_eff)))
            };
            ux_out[i] = ux;
            ut_out[i] = ut;
            rxxr_out[i] = rxxr;
            rxxu_out[i] = rxxu;
            ryyr_out[i] = ryy_r;
            ryyu_out[i] = ryy_u;
            let rtp_r = rxy / (rxxr * ryy_r).sqrt();
            let rtp_u = if opts.direct {
                let rxp_r = rxy / ryy_r.sqrt();
                h_rr(ux, rxp_r) / rxxu.sqrt()
            } else {
                h_rr(ut, rtp_r)
            };
            let u_dag = if opts.direct { ux } else { ut };
            let a_ref = 1.0 / ((1.0 / (u_dag * u_dag) - 1.0) * rxy * rxy + 1.0);
            let att = if rtp_u.abs() > 1e-12 { rxy / rtp_u } else { 1.0 };
            let var_corr = (a_ref * a_ref * vj) / (att * att);
            rtp_out[i] = rtp_u;
            a_big[i] = att;
            a_small[i] = a_ref;
            es_out[i] = rtp_u;
            se_out[i] = var_corr.max(0.0).sqrt();
            continue;
        }

        if is_uvy {
            // Univariate range restriction in Y (symmetric to X)
            let (uy, up, ryyr, ryyu) = resolve_uni_artifacts(
                uy_val, uy_is_obs, ry_val, y_is_rest, opts.direct,
            );
            let rxx_r = if x_is_rest {
                rx_val
            } else {
                let u_eff = if opts.direct { uy } else { up };
                1.0 - (1.0 - rx_val) * (1.0 - rxy * rxy * (1.0 - 1.0 / (u_eff * u_eff)))
            };
            let rxx_u = if !x_is_rest {
                rx_val
            } else {
                let u_eff = if opts.direct { uy } else { up };
                1.0 - (1.0 - rx_val) / (1.0 - rxy * rxy * (1.0 - 1.0 / (u_eff * u_eff)))
            };
            uy_out[i] = uy;
            up_out[i] = up;
            rxxr_out[i] = rxx_r;
            rxxu_out[i] = rxx_u;
            ryyr_out[i] = ryyr;
            ryyu_out[i] = ryyu;
            let rtp_r = rxy / (rxx_r * ryyr).sqrt();
            let rtp_u = if opts.direct {
                let rty_r = rxy / rxx_r.sqrt();
                h_rr(uy, rty_r) / ryyu.sqrt()
            } else {
                h_rr(up, rtp_r)
            };
            let u_dag = if opts.direct { uy } else { up };
            let a_ref = 1.0 / ((1.0 / (u_dag * u_dag) - 1.0) * rxy * rxy + 1.0);
            let att = if rtp_u.abs() > 1e-12 { rxy / rtp_u } else { 1.0 };
            let var_corr = (a_ref * a_ref * vj) / (att * att);
            rtp_out[i] = rtp_u;
            a_big[i] = att;
            a_small[i] = a_ref;
            es_out[i] = rtp_u;
            se_out[i] = var_corr.max(0.0).sqrt();
            continue;
        }

        // Bivariate range restriction (BVDRR or BVIRR)
        let (ux, ut, rxxr, rxxu) = resolve_uni_artifacts(
            ux_val, ux_is_obs, rx_val, x_is_rest, opts.direct,
        );
        let (uy, up, ryyr, ryyu) = resolve_uni_artifacts(
            uy_val, uy_is_obs, ry_val, y_is_rest, opts.direct,
        );
        ux_out[i] = ux;
        ut_out[i] = ut;
        uy_out[i] = uy;
        up_out[i] = up;
        rxxr_out[i] = rxxr;
        rxxu_out[i] = rxxu;
        ryyr_out[i] = ryyr;
        ryyu_out[i] = ryyu;
        let qxu = rxxu.sqrt();
        let qyu = ryyu.sqrt();
        if qxu <= 0.0 || qyu <= 0.0 {
            continue;
        }

        if is_bvdrr {
            let sgn = if rxy >= 0.0 { 1.0 } else { -1.0 };
            let rtp_u = if rxy.abs() < 1e-12 {
                0.0
            } else {
                let r2 = rxy * rxy;
                let term = (r2 - 1.0) * ux * uy / (2.0 * rxy)
                    + sgn * (((1.0 - r2) * (1.0 - r2) / (4.0 * r2)) * ux * ux * uy * uy + 1.0).sqrt();
                term / (qxu * qyu)
            };
            let att = if rtp_u.abs() > 1e-12 { rxy / rtp_u } else { 1.0 };
            rtp_out[i] = rtp_u;
            a_big[i] = att;
            a_small[i] = 1.0;
            es_out[i] = rtp_u;
            se_out[i] = (vj / (att * att)).max(0.0).sqrt();
        } else {
            // BVIRR (Case V, Bryant & Gokhale 1972; Le et al. 2016; Dahlke & Wiernik 2020)
            let sxz = srxz_vals.as_ref().map(|v| if v[i] >= 0.0 { 1.0 } else { -1.0 }).unwrap_or(1.0);
            let syz = sryz_vals.as_ref().map(|v| if v[i] >= 0.0 { 1.0 } else { -1.0 }).unwrap_or(1.0);
            let d_ux = (1.0 - ux * ux).abs();
            let d_uy = (1.0 - uy * uy).abs();
            let min_x = ux.min(1.0 / ux);
            let min_y = uy.min(1.0 / uy);
            let s1x = if 1.0 - ux >= 0.0 { 1.0 } else { -1.0 };
            let s1y = if 1.0 - uy >= 0.0 { 1.0 } else { -1.0 };
            let outer_sgn = if sxz * syz * (1.0 - ux) * (1.0 - uy) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            let lambda = outer_sgn * (s1x * min_x + s1y * min_y) / (min_x + min_y);
            let rtp_u = (rxy * ux * uy + lambda * (d_ux * d_uy).sqrt()) / (qxu * qyu);

            // Delta method variance (Eq. 12 in Stata 19 [META] meta psycorr)
            let b1 = -rtp_u / qxu;
            let b2 = -rtp_u / qyu;
            let b3 = if d_ux > 1e-12 {
                (rxy * uy - lambda * ux * (1.0 - ux * ux) * d_uy.sqrt() / d_ux.powf(1.5))
                    / (qxu * qyu)
            } else {
                0.0
            };
            let b4 = if d_uy > 1e-12 {
                (rxy * ux - lambda * uy * (1.0 - uy * uy) * d_ux.sqrt() / d_uy.powf(1.5))
                    / (qxu * qyu)
            } else {
                0.0
            };
            let b5 = ux * uy / (qxu * qyu);

            let nu_i = nu_vals.as_ref().map(|v| v[i]).filter(|&x| x.is_finite() && x > 1.0);
            let var_ux = if let Some(nu) = nu_i {
                0.5 * ux_bar * ux_bar * (1.0 / (nn - 1.0) + 1.0 / (nu - 1.0))
            } else {
                0.5 * ux_bar * ux_bar / (nn - 1.0)
            };
            let var_uy = if let Some(nu) = nu_i {
                0.5 * uy_bar * uy_bar * (1.0 / (nn - 1.0) + 1.0 / (nu - 1.0))
            } else {
                0.5 * uy_bar * uy_bar / (nn - 1.0)
            };
            let var_qxu = if !x_is_rest {
                let d_q = nu_i.unwrap_or(nn) - 1.0;
                let rxxb = qxr_bar * qxr_bar;
                ((1.0 - rxxb * rxxb).powi(2)) / (4.0 * rxxb * d_q.max(1.0))
            } else {
                let qxu_e = ((qxr_bar * qxr_bar - 1.0) * ux * ux + 1.0).max(1e-12).sqrt();
                let rxxb = qxr_bar * qxr_bar;
                let vqxr = ((1.0 - rxxb * rxxb).powi(2)) / (4.0 * rxxb * (nn - 1.0));
                let dq_dr = (qxr_bar * ux * ux) / qxu_e;
                let dq_du = ((qxr_bar * qxr_bar - 1.0) * ux) / qxu_e;
                dq_dr * dq_dr * vqxr + dq_du * dq_du * var_ux
            };
            let var_qyu = if !y_is_rest {
                let d_q = nu_i.unwrap_or(nn) - 1.0;
                let ryyb = qyr_bar * qyr_bar;
                ((1.0 - ryyb * ryyb).powi(2)) / (4.0 * ryyb * d_q.max(1.0))
            } else {
                let qyu_e = ((qyr_bar * qyr_bar - 1.0) * uy * uy + 1.0).max(1e-12).sqrt();
                let ryyb = qyr_bar * qyr_bar;
                let vqyr = ((1.0 - ryyb * ryyb).powi(2)) / (4.0 * ryyb * (nn - 1.0));
                let dq_dr = (qyr_bar * uy * uy) / qyu_e;
                let dq_du = ((qyr_bar * qyr_bar - 1.0) * uy) / qyu_e;
                dq_dr * dq_dr * vqyr + dq_du * dq_du * var_uy
            };
            let var_corr = b1 * b1 * var_qxu
                + b2 * b2 * var_qyu
                + b3 * b3 * var_ux
                + b4 * b4 * var_uy
                + b5 * b5 * vj;
            let att = if var_corr > 0.0 {
                (vj / var_corr).sqrt()
            } else {
                1.0
            };
            rtp_out[i] = rtp_u;
            a_big[i] = att;
            a_small[i] = 1.0;
            es_out[i] = rtp_u;
            se_out[i] = var_corr.max(0.0).sqrt();
        }
    }

    let z = z_crit(opts.level);
    let mut cil_out = vec![f64::NAN; k];
    let mut ciu_out = vec![f64::NAN; k];
    let mut ids = vec![f64::NAN; k];
    let mut valid_k = 0usize;
    for i in 0..k {
        if !mask[i] {
            continue;
        }
        ids[i] = (i + 1) as f64;
        if es_out[i].is_finite() && se_out[i].is_finite() && se_out[i] > 0.0 {
            let lo = es_out[i] - z * se_out[i];
            let hi = es_out[i] + z * se_out[i];
            cil_out[i] = lo.clamp(-1.0, 1.0);
            ciu_out[i] = hi.clamp(-1.0, 1.0);
            valid_k += 1;
        }
    }
    if valid_k == 0 {
        return Err(rc_err(2000, "no observations"));
    }

    let slabels: Vec<String> = if let Some(ref sv) = opts.studylabel {
        read_str_col(ds, sv)?
    } else {
        (1..=k).map(|i| format!("Study {i}")).collect()
    };

    clear_meta_all(ds);
    set_or_replace_num_var(ds, "_meta_id", VariableType::Long, "Study ID", ids)?;
    set_or_replace_str_var(ds, "_meta_studylabel", "Study label", slabels)?;
    set_or_replace_num_var(ds, "_meta_es", VariableType::Double, "Corrected correlation", es_out)?;
    set_or_replace_num_var(ds, "_meta_se", VariableType::Double, "Std. err. for ES", se_out)?;
    set_or_replace_num_var(ds, "_meta_cil", VariableType::Double, "Lower CI limit", cil_out)?;
    set_or_replace_num_var(ds, "_meta_ciu", VariableType::Double, "Upper CI limit", ciu_out)?;
    set_or_replace_num_var(ds, "_meta_studysize", VariableType::Double, "Study size", n_star)?;
    set_or_replace_num_var(ds, "_meta_var", VariableType::Double, "Observed sampling var", v_obs)?;
    set_or_replace_num_var(ds, "_meta_A", VariableType::Double, "Compound attenuation factor", a_big)?;
    set_or_replace_num_var(ds, "_meta_a", VariableType::Double, "Refining factor", a_small)?;
    set_or_replace_num_var(ds, "_meta_rxy", VariableType::Double, "Pre-corrected correlation", r_star)?;
    if opts.xrel.is_some() {
        set_or_replace_num_var(ds, "_meta_rxxr", VariableType::Double, "Restricted rel. X", rxxr_out)?;
        set_or_replace_num_var(ds, "_meta_rxxu", VariableType::Double, "Unrestricted rel. X", rxxu_out)?;
        set_or_replace_num_var(ds, "_meta_rty", VariableType::Double, "T-Y correlation", rty_out)?;
    }
    if opts.yrel.is_some() {
        set_or_replace_num_var(ds, "_meta_ryyr", VariableType::Double, "Restricted rel. Y", ryyr_out)?;
        set_or_replace_num_var(ds, "_meta_ryyu", VariableType::Double, "Unrestricted rel. Y", ryyu_out)?;
        set_or_replace_num_var(ds, "_meta_rxp", VariableType::Double, "X-P correlation", rxp_out)?;
    }
    if has_xrr {
        set_or_replace_num_var(ds, "_meta_ux", VariableType::Double, "Observed u-ratio X", ux_out)?;
        set_or_replace_num_var(ds, "_meta_ut", VariableType::Double, "True u-ratio X", ut_out)?;
    }
    if has_yrr {
        set_or_replace_num_var(ds, "_meta_uy", VariableType::Double, "Observed u-ratio Y", uy_out)?;
        set_or_replace_num_var(ds, "_meta_up", VariableType::Double, "True u-ratio Y", up_out)?;
    }
    if !is_barebones {
        set_or_replace_num_var(ds, "_meta_rtp", VariableType::Double, "Disattenuated corr", rtp_out)?;
    }

    let rrtype_code = if is_bvirr {
        Some("bvirr")
    } else if is_bvdrr {
        Some("bvdrr")
    } else if is_uvx && opts.direct {
        Some("uvdrrx")
    } else if is_uvx {
        Some("uvirrx")
    } else if is_uvy && opts.direct {
        Some("uvdrry")
    } else if is_uvy {
        Some("uvirry")
    } else {
        None
    };

    let eslabel = opts.eslabel.clone().unwrap_or_else(|| {
        if is_barebones {
            "Correlation".to_string()
        } else {
            "Corrected correlation".to_string()
        }
    });
    set_char(ds, "_meta_marker", METAPSYCH_MARKER)?;
    set_char(ds, "_meta_K", &valid_k.to_string())?;
    set_char(ds, "_meta_datatype", "psycorr")?;
    set_char(ds, "_meta_datavars", &format!("{rvar} {nvar}"))?;
    set_char(ds, "_meta_rvar", rvar)?;
    set_char(ds, "_meta_nvar", nvar)?;
    set_char(ds, "_meta_estype", "correlation")?;
    set_char(ds, "_meta_eslabel", &eslabel)?;
    set_char(ds, "_meta_eslabeldb", &eslabel)?;
    set_char(ds, "_meta_esvardb", "_meta_es")?;
    set_char(ds, "_meta_studylabel", opts.studylabel.as_deref().unwrap_or("Generic"))?;
    set_char(ds, "_meta_studysize", "_meta_studysize")?;
    set_char(ds, "_meta_model", opts.model.as_str())?;
    set_char(ds, "_meta_modellabel", opts.model.label())?;
    set_char(ds, "_meta_method", opts.method.as_str())?;
    let method_lbl = if opts.method == MetaMethod::Icma {
        if is_barebones { "Bare-bones MA" } else { "Individual-correction MA" }
    } else {
        opts.method.label()
    };
    set_char(ds, "_meta_methodlabel", method_lbl)?;
    set_char(ds, "_meta_level", &fmt_level(opts.level))?;
    if opts.nometashow {
        set_char(ds, "_meta_show", "nometashow")?;
    }
    if let Some(ref s) = opts.xrel {
        set_char(ds, if s.unrestricted { "_meta_rxxu" } else { "_meta_rxxr" }, &s.var)?;
        if let Some(ref idv) = s.idvar {
            set_char(ds, "_meta_relx_idvar", idv)?;
            set_char(ds, "_meta_relx_idrest", if s.idvar_is_restricted { "1" } else { "0" })?;
        }
    }
    if let Some(ref s) = opts.yrel {
        set_char(ds, if s.unrestricted { "_meta_ryyu" } else { "_meta_ryyr" }, &s.var)?;
        if let Some(ref idv) = s.idvar {
            set_char(ds, "_meta_rely_idvar", idv)?;
            set_char(ds, "_meta_rely_idrest", if s.idvar_is_restricted { "1" } else { "0" })?;
        }
    }
    if let Some(ref s) = opts.xuratio {
        set_char(ds, if s.is_true { "_meta_ut" } else { "_meta_ux" }, &s.var)?;
        if let Some(ref idv) = s.idvar {
            set_char(ds, "_meta_ux_idvar", idv)?;
            set_char(ds, "_meta_ux_idobs", if s.idvar_is_observed { "1" } else { "0" })?;
        }
    }
    if let Some(ref s) = opts.yuratio {
        set_char(ds, if s.is_true { "_meta_up" } else { "_meta_uy" }, &s.var)?;
        if let Some(ref idv) = s.idvar {
            set_char(ds, "_meta_uy_idvar", idv)?;
            set_char(ds, "_meta_uy_idobs", if s.idvar_is_observed { "1" } else { "0" })?;
        }
    }
    if let Some(rt) = rrtype_code {
        set_char(ds, "_meta_rrtype", rt)?;
    }
    set_char(ds, "_meta_psy_direct", if opts.direct { "1" } else { "0" })?;
    if let Some(ref nu) = opts.nu_var {
        set_char(ds, "_meta_nu", nu)?;
    }
    if let Some(ref s) = opts.signrxz_var {
        set_char(ds, "_meta_signrxzvar", s)?;
    }
    if let Some(ref s) = opts.signryz_var {
        set_char(ds, "_meta_signryzvar", s)?;
    }
    if let Some(ref xd) = opts.xdich {
        set_char(ds, "_meta_xdich", "1")?;
        set_char(ds, "_meta_xdich_spec", &serialize_dich(xd))?;
    }
    if let Some(ref yd) = opts.ydich {
        set_char(ds, "_meta_ydich", "1")?;
        set_char(ds, "_meta_ydich_spec", &serialize_dich(yd))?;
    }
    if opts.small {
        set_char(ds, "_meta_small", "small")?;
    }
    set_char(ds, "_meta_impute_spec", &serialize_impute(&opts.impute))?;
    set_char(ds, "_meta_setcmdline", &opts.cmdline)?;

    let settings = MetaSettings::from_dataset(ds)?;
    let xrel_type = opts.xrel.as_ref().map(|s| {
        if let Some(ref idv) = s.idvar {
            if s.idvar_is_restricted {
                format!("restricted, identified by {idv}")
            } else {
                format!("unrestricted, identified by {idv}")
            }
        } else if s.unrestricted {
            "unrestricted".to_string()
        } else {
            "restricted".to_string()
        }
    });
    let yrel_type = opts.yrel.as_ref().map(|s| {
        if let Some(ref idv) = s.idvar {
            if s.idvar_is_restricted {
                format!("restricted, identified by {idv}")
            } else {
                format!("unrestricted, identified by {idv}")
            }
        } else if s.unrestricted {
            "unrestricted".to_string()
        } else {
            "restricted".to_string()
        }
    });
    let ux_type = opts.xuratio.as_ref().map(|s| {
        if let Some(ref idv) = s.idvar {
            if s.idvar_is_observed {
                format!("observed, identified by {idv}")
            } else {
                format!("true, identified by {idv}")
            }
        } else if s.is_true {
            "true".to_string()
        } else {
            "observed".to_string()
        }
    });
    let uy_type = opts.yuratio.as_ref().map(|s| {
        if let Some(ref idv) = s.idvar {
            if s.idvar_is_observed {
                format!("observed, identified by {idv}")
            } else {
                format!("true, identified by {idv}")
            }
        } else if s.is_true {
            "true".to_string()
        } else {
            "observed".to_string()
        }
    });
    let rr_type_label = if has_xrr || has_yrr {
        Some(if opts.direct { "direct".to_string() } else { "indirect".to_string() })
    } else {
        None
    };

    Ok(PsycorrReport {
        settings,
        xrel_imp,
        yrel_imp,
        ux_imp,
        uy_imp,
        impute_method: opts.impute.as_str().to_string(),
        has_initial_artifacts: has_init,
        xrel_type,
        yrel_type,
        ux_type,
        uy_type,
        rr_type_label,
    })
}

/// Convert between `(ux, ut)` and `(rxxr, rxxu)` for direct or indirect RR.
fn resolve_uni_artifacts(
    u_val: f64,
    u_is_obs: bool,
    rxx_val: f64,
    rxx_is_rest: bool,
    direct: bool,
) -> (f64, f64, f64, f64) {
    if direct {
        // u_val is ux (direct selection on X)
        let ux = u_val;
        let (rxxr, rxxu) = if rxx_is_rest {
            let ru = rxx_val / (rxx_val + ux * ux - rxx_val * ux * ux);
            (rxx_val, ru)
        } else {
            let rr = (rxx_val * ux * ux) / (rxx_val * ux * ux - rxx_val + 1.0);
            (rr, rxx_val)
        };
        (ux, ux, rxxr, rxxu)
    } else if u_is_obs {
        let ux = u_val;
        let (rxxr, rxxu) = if rxx_is_rest {
            let ru = 1.0 - ux * ux * (1.0 - rxx_val);
            (rxx_val, ru)
        } else {
            let rr = 1.0 - (1.0 - rxx_val) / (ux * ux);
            (rr, rxx_val)
        };
        let ut = ((rxxr * ux * ux) / (1.0 + rxxr * ux * ux - ux * ux)).max(0.0).sqrt();
        (ux, ut, rxxr, rxxu)
    } else {
        let ut = u_val;
        let (rxxr, rxxu) = if rxx_is_rest {
            let ru = rxx_val / (rxx_val + ut * ut - rxx_val * ut * ut);
            (rxx_val, ru)
        } else {
            let rr = (rxx_val * ut * ut) / (rxx_val * ut * ut - rxx_val + 1.0);
            (rr, rxx_val)
        };
        let ux = (rxxu * ut * ut - rxxu + 1.0).max(0.0).sqrt();
        (ux, ut, rxxr, rxxu)
    }
}
