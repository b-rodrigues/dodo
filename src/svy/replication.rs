//! Replication variance estimation math helpers for BRR, jackknife,
//! bootstrap (including mean bootstrap `bsn`), and SDR.
#![allow(clippy::needless_range_loop)]

use std::collections::HashMap;

use crate::matrix::StataMatrix;
use crate::svy::JkrVarMeta;

/// Variance estimation method for replication.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RepMethod {
    Brr,
    Jackknife,
    Bootstrap,
    Sdr,
}

impl RepMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            RepMethod::Brr => "brr",
            RepMethod::Jackknife => "jackknife",
            RepMethod::Bootstrap => "bootstrap",
            RepMethod::Sdr => "sdr",
        }
    }

    pub fn col_header(self, mse: bool) -> &'static str {
        match (self, mse) {
            (RepMethod::Brr, false) => "BRR",
            (RepMethod::Brr, true) => "BRR *",
            (RepMethod::Jackknife, false) => "Jackknife",
            (RepMethod::Jackknife, true) => "Jknife *",
            (RepMethod::Bootstrap, false) => "Bootstrap",
            (RepMethod::Bootstrap, true) => "BS *",
            (RepMethod::Sdr, false) => "SDR",
            (RepMethod::Sdr, true) => "SDR *",
        }
    }

    pub fn default_title(self) -> &'static str {
        match self {
            RepMethod::Brr => "BRR results",
            RepMethod::Jackknife => "Jackknife results",
            RepMethod::Bootstrap => "Bootstrap results",
            RepMethod::Sdr => "SDR results",
        }
    }

    #[allow(dead_code)]
    pub fn dots_label(self) -> &'static str {
        match self {
            RepMethod::Brr => "BRR replications",
            RepMethod::Jackknife => "Jackknife replications",
            RepMethod::Bootstrap => "Bootstrap replications",
            RepMethod::Sdr => "SDR replications",
        }
    }
}

/// Metadata for a single replicate weight vector in jackknife.
#[derive(Debug, Clone)]
pub struct JkRepInfo {
    pub stratum_key: String,
    pub fpc: f64,        // sampling rate f_h in [0, 1]
    pub multiplier: f64, // m_h (defaults to (n_h - 1) / n_h)
}

/// Compute the replicate variance-covariance matrix (`k x k`) and replicate
/// mean vector (`k`) for BRR, Bootstrap, or SDR.
///
/// `reps` is a slice of valid replicate estimate vectors, each of length `k`.
/// `observed` is the full-sample estimate vector of length `k`.
pub fn compute_simple_rep_vcov(
    method: RepMethod,
    reps: &[Vec<f64>],
    observed: &[f64],
    mse: bool,
    fay: f64,
    bsn: usize,
    sdr_fpc: f64,
) -> (Vec<f64>, Vec<f64>) {
    let k = observed.len();
    let r = reps.len();
    let mut mean_vec = vec![0.0_f64; k];
    let mut vcov = vec![0.0_f64; k * k];
    if r == 0 || k == 0 {
        return (mean_vec, vcov);
    }
    let rf = r as f64;
    for rep in reps {
        for j in 0..k {
            mean_vec[j] += rep[j];
        }
    }
    for j in 0..k {
        mean_vec[j] /= rf;
    }
    let center = if mse { observed } else { mean_vec.as_slice() };
    let scale = match method {
        RepMethod::Brr => {
            let denom = (1.0 - fay).powi(2);
            if denom > 0.0 {
                1.0 / (rf * denom)
            } else {
                0.0
            }
        }
        RepMethod::Bootstrap => (bsn.max(1) as f64) / rf,
        RepMethod::Sdr => (1.0 - sdr_fpc.clamp(0.0, 1.0)) * (4.0 / rf),
        RepMethod::Jackknife => 1.0, // handled by compute_jackknife_vcov
    };
    for rep in reps {
        for a in 0..k {
            let da = rep[a] - center[a];
            for b in a..k {
                let db = rep[b] - center[b];
                let inc = scale * da * db;
                vcov[a * k + b] += inc;
                if a != b {
                    vcov[b * k + a] += inc;
                }
            }
        }
    }
    (mean_vec, vcov)
}

/// Compute the stratified jackknife variance-covariance matrix (`k x k`) and
/// mean vector (`k`).
///
/// Follows `[SVY] Variance estimation` ("The delete-one jackknife"):
/// - If `mse == true`: `V = sum_h (1 - f_h) m_h sum_i (theta_{(h,i)} - theta)(theta_{(h,i)} - theta)'`
/// - If `mse == false`: `V = sum_h (1 - f_h) m_h sum_i (theta_{(h,i)} - theta_h)(theta_{(h,i)} - theta_h)'`
pub fn compute_jackknife_vcov(
    reps: &[Vec<f64>],
    rep_info: &[JkRepInfo],
    observed: &[f64],
    mse: bool,
) -> (Vec<f64>, Vec<f64>) {
    let k = observed.len();
    let r = reps.len();
    let mut mean_vec = vec![0.0_f64; k];
    let mut vcov = vec![0.0_f64; k * k];
    if r == 0 || k == 0 {
        return (mean_vec, vcov);
    }
    let rf = r as f64;
    for rep in reps {
        for j in 0..k {
            mean_vec[j] += rep[j];
        }
    }
    for j in 0..k {
        mean_vec[j] /= rf;
    }

    // Group replicate indices by stratum
    let mut by_stratum: HashMap<&str, Vec<usize>> = HashMap::new();
    for (idx, info) in rep_info.iter().enumerate() {
        by_stratum
            .entry(info.stratum_key.as_str())
            .or_default()
            .push(idx);
    }

    for idxs in by_stratum.values() {
        let nh = idxs.len();
        if nh == 0 {
            continue;
        }
        let mut h_mean = vec![0.0_f64; k];
        if mse {
            h_mean.copy_from_slice(observed);
        } else {
            for &idx in idxs {
                for j in 0..k {
                    h_mean[j] += reps[idx][j];
                }
            }
            for j in 0..k {
                h_mean[j] /= nh as f64;
            }
        }
        for &idx in idxs {
            let info = &rep_info[idx];
            let fpc_m = (1.0 - info.fpc.clamp(0.0, 1.0)).max(0.0);
            let scale = fpc_m * info.multiplier;
            let rep = &reps[idx];
            for a in 0..k {
                let da = rep[a] - h_mean[a];
                for b in a..k {
                    let db = rep[b] - h_mean[b];
                    let inc = scale * da * db;
                    vcov[a * k + b] += inc;
                    if a != b {
                        vcov[b * k + a] += inc;
                    }
                }
            }
        }
    }
    (mean_vec, vcov)
}

/// Resolve `JkRepInfo` for a list of jackknife replicate weight variables.
pub fn resolve_jkr_meta(
    vars: &[String],
    meta_map: &HashMap<String, JkrVarMeta>,
) -> Vec<JkRepInfo> {
    // Count how many replicate weights belong to each stratum
    let mut st_counts: HashMap<String, usize> = HashMap::new();
    let raw_strata: Vec<String> = vars
        .iter()
        .map(|v| {
            let m = meta_map.get(v).or_else(|| meta_map.get(&v.to_ascii_lowercase()));
            let s = m
                .and_then(|mm| mm.stratum)
                .map(|x| format!("{}", x.round() as i64))
                .unwrap_or_else(|| "1".to_string());
            *st_counts.entry(s.clone()).or_insert(0) += 1;
            s
        })
        .collect();
    vars.iter()
        .enumerate()
        .map(|(i, v)| {
            let m = meta_map.get(v).or_else(|| meta_map.get(&v.to_ascii_lowercase()));
            let s = raw_strata[i].clone();
            let nh = *st_counts.get(&s).unwrap_or(&vars.len());
            let default_mult = if nh > 0 {
                ((nh - 1) as f64) / (nh as f64)
            } else {
                1.0
            };
            let mult = m.and_then(|mm| mm.multiplier).unwrap_or(default_mult);
            let fpc_raw = m.and_then(|mm| mm.fpc).unwrap_or(0.0);
            let fpc = crate::svy::variance::fpc_rate(Some(fpc_raw), nh);
            JkRepInfo {
                stratum_key: s,
                fpc,
                multiplier: mult,
            }
        })
        .collect()
}

/// Validate a Hadamard matrix for BRR: must be square, entries +/-1, and
/// `dim >= n_strata`.
pub fn validate_hadamard(mat: &StataMatrix, n_strata: usize) -> Result<usize, String> {
    if mat.rows != mat.cols || mat.rows == 0 {
        return Err(crate::errors::rc_err(
            505,
            "hadamard() matrix must be square and non-empty",
        ));
    }
    if mat.rows < n_strata {
        return Err(crate::errors::rc_err(
            503,
            format!(
                "hadamard() matrix order ({}) must be at least the number of strata ({n_strata})",
                mat.rows
            ),
        ));
    }
    for &v in &mat.data {
        if (v.abs() - 1.0).abs() > 1e-9 {
            return Err(crate::errors::rc_err(
                506,
                "hadamard() matrix elements must be +1 or -1",
            ));
        }
    }
    Ok(mat.rows)
}
