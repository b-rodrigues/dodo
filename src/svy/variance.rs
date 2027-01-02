//! Multistage Taylor-linearized variance estimation, certainty/singleton
//! stratum handling, FPC calculation, and SRS/SRSSUBPOP/MSP reference variances.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

use std::collections::{HashMap, HashSet};

use crate::dataset::Dataset;
use crate::regression::cell_key_string;
use crate::svy::{SvyDesign, SvyStage};

/// Stage-level stratum diagnostics returned by linearized variance estimation.
#[derive(Debug, Clone, Default)]
pub struct StageSummary {
    pub n_strata: usize,
    pub n_single: usize,
    pub n_certain: usize,
    pub scale_factor: f64,
}

/// Complete output of `compute_multistage_cov`.
#[derive(Debug, Clone)]
pub struct LinearizedCovResult {
    /// Row-major `k x k` variance-covariance matrix.
    pub cov: Vec<f64>,
    /// True if any non-certainty singleton stratum forced missing SE under
    /// `singleunit(missing)` or `singleunit(scaled)` with no multi-unit strata.
    pub has_single_missing: bool,
    /// True if stage 1 has a 100% sampling rate (all certainty / census).
    pub has_census: bool,
    /// Per-stage diagnostics (`len() == effective_stages.len()`).
    pub stages: Vec<StageSummary>,
    /// Number of stage-1 PSUs in the estimation sample.
    pub n_psu: usize,
    /// Number of stage-1 PSUs containing at least one subpopulation obs.
    pub n_subpsu: usize,
    /// Number of stage-1 strata omitted (no subpopulation members).
    pub n_strata_omit: usize,
    /// Default design df (`n_psu - n_strata_stage1`).
    pub df_r: usize,
}

/// Compute FPC multiplier `1 - f_h` from raw FPC cell value and stratum unit
/// count `nh`.
/// - `fpc <= 0` or missing/non-finite -> `f_h = 0.0`, `mult = 1.0`.
/// - `0 < fpc <= 1` -> sampling rate `f_h = fpc`, `mult = 1.0 - fpc`.
/// - `fpc > 1` -> population count `N_h`, `f_h = min(nh / fpc, 1.0)`, `mult = max(1 - f_h, 0)`.
pub fn fpc_rate(fpc_opt: Option<f64>, nh: usize) -> f64 {
    let Some(fpc) = fpc_opt else {
        return 0.0;
    };
    if !fpc.is_finite() || fpc <= 0.0 {
        return 0.0;
    }
    if fpc <= 1.0 {
        fpc.clamp(0.0, 1.0)
    } else {
        ((nh as f64) / fpc).clamp(0.0, 1.0)
    }
}

/// Resolve the effective stage list for variance estimation: if stage 1 has no
/// FPC variable, later stages are ignored (matches Stata `svyset` semantics).
pub fn effective_stages(design: &SvyDesign) -> Vec<SvyStage> {
    if design.stages.is_empty() {
        return vec![SvyStage {
            su: design
                .psu
                .clone()
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| "_n".to_string()),
            strata: design.strata.clone(),
            fpc: design.fpc.clone(),
            weight: design.pweight.clone(),
        }];
    }
    let mut out = Vec::with_capacity(design.stages.len());
    for (i, st) in design.stages.iter().enumerate() {
        out.push(st.clone());
        if i == 0 && st.fpc.as_deref().map(|s| s.trim().is_empty()).unwrap_or(true) {
            break;
        }
    }
    out
}

/// Extracted stage IDs and FPC values for a slice of sample observations.
#[derive(Debug, Clone)]
pub struct StageColumns {
    pub stages: Vec<StageColData>,
}

#[derive(Debug, Clone)]
pub struct StageColData {
    /// Stratum key per observation (length = `n_rows`).
    pub strata_keys: Vec<String>,
    /// Sampling unit key per observation (length = `n_rows`).
    /// For `_n`, each row gets its unique dataset row index as string.
    pub su_keys: Vec<String>,
    /// FPC value per observation (`None` when no FPC declared for this stage).
    pub fpc_vals: Vec<Option<f64>>,
    /// Whether this stage has an FPC variable declared.
    pub has_fpc: bool,
}

impl StageColumns {
    /// Extract stage column data for the given `row_indices` of `ds`.
    pub fn extract(
        ds: &Dataset,
        design: &SvyDesign,
        row_indices: &[usize],
        all_stages_for_describe: bool,
    ) -> Result<Self, String> {
        let stage_defs = if all_stages_for_describe {
            if design.stages.is_empty() {
                vec![SvyStage {
                    su: design
                        .psu
                        .clone()
                        .filter(|s| !s.is_empty())
                        .unwrap_or_else(|| "_n".to_string()),
                    strata: design.strata.clone(),
                    fpc: design.fpc.clone(),
                    weight: design.pweight.clone(),
                }]
            } else {
                design.stages.clone()
            }
        } else {
            effective_stages(design)
        };
        let n = row_indices.len();
        let mut stages = Vec::with_capacity(stage_defs.len());
        for st in &stage_defs {
            let strata_col = match st.strata.as_deref() {
                Some(s) if !s.trim().is_empty() && s != "_n" => Some(ds.column_index(s)?),
                _ => None,
            };
            let su_col = if st.su.trim().is_empty() || st.su == "_n" {
                None
            } else {
                Some(ds.column_index(&st.su)?)
            };
            let fpc_col = match st.fpc.as_deref() {
                Some(f) if !f.trim().is_empty() => Some(ds.column_index(f)?),
                _ => None,
            };
            let mut strata_keys = Vec::with_capacity(n);
            let mut su_keys = Vec::with_capacity(n);
            let mut fpc_vals = Vec::with_capacity(n);
            for &r in row_indices {
                let sk = strata_col
                    .map(|c| cell_key_string(&ds.rows[r][c]))
                    .unwrap_or_else(|| "1".to_string());
                let uk = su_col
                    .map(|c| cell_key_string(&ds.rows[r][c]))
                    .unwrap_or_else(|| r.to_string());
                let fv = fpc_col.and_then(|c| ds.rows[r][c].as_number());
                strata_keys.push(sk);
                su_keys.push(uk);
                fpc_vals.push(fv);
            }
            stages.push(StageColData {
                strata_keys,
                su_keys,
                fpc_vals,
                has_fpc: fpc_col.is_some(),
            });
        }
        Ok(Self { stages })
    }
}

/// Compute recursive multistage Taylor-linearized covariance matrix.
///
/// `weighted_scores[param][obs]` holds `w_j * z_j(param)` for each observation
/// `obs in 0..n` (length `n`). A `None` entry marks an undefined parameter whose
/// row/column in `cov` is set to `NaN`.
///
/// `in_sub` optionally flags which observations belong to the subpopulation
/// (used for `n_subpsu` and omitting empty stage-1 strata).
pub fn compute_multistage_cov(
    weighted_scores: &[Option<Vec<f64>>],
    stage_cols: &StageColumns,
    in_sub: Option<&[bool]>,
    singleunit: &str,
) -> LinearizedCovResult {
    let k = weighted_scores.len();
    let n_stages = stage_cols.stages.len();
    let n_rows = stage_cols
        .stages
        .first()
        .map(|s| s.strata_keys.len())
        .unwrap_or(0);
    let su_mode = singleunit.to_ascii_lowercase();

    let mut total_cov = vec![0.0_f64; k * k];
    for a in 0..k {
        if weighted_scores[a].is_none() {
            for b in 0..k {
                total_cov[a * k + b] = f64::NAN;
                total_cov[b * k + a] = f64::NAN;
            }
        }
    }

    if n_stages == 0 || n_rows == 0 || k == 0 {
        return LinearizedCovResult {
            cov: total_cov,
            has_single_missing: false,
            has_census: false,
            stages: Vec::new(),
            n_psu: 0,
            n_subpsu: 0,
            n_strata_omit: 0,
            df_r: 0,
        };
    }

    // Track per-observation cumulative parent path and cumulative sampling rate product.
    let mut parent_path: Vec<u64> = vec![0u64; n_rows];
    let mut f_prefix: Vec<f64> = vec![1.0_f64; n_rows];
    let mut stage_summaries = Vec::with_capacity(n_stages);
    let mut has_single_missing = false;
    let mut has_census = false;
    let mut stage1_n_psu = 0usize;
    let mut stage1_n_subpsu = 0usize;
    let mut stage1_n_strata_omit = 0usize;
    let mut stage1_n_strata = 0usize;

    let valid_params: Vec<usize> = (0..k)
        .filter(|&a| weighted_scores[a].is_some())
        .collect();

    for si in 0..n_stages {
        let sc = &stage_cols.stages[si];
        // Build strata within each parent unit from the previous stage.
        // Key: (parent_id, stratum_key)
        let mut stratum_map: HashMap<(u64, &str), usize> = HashMap::new();
        let mut strata_unit_maps: Vec<HashMap<&str, usize>> = Vec::new();
        let mut strata_unit_rows: Vec<Vec<Vec<usize>>> = Vec::new();
        let mut strata_fpc_raw: Vec<Option<f64>> = Vec::new();
        let mut strata_parent_f: Vec<f64> = Vec::new();
        let mut strata_has_sub: Vec<bool> = Vec::new();
        let mut row_unit_id: Vec<usize> = vec![0usize; n_rows];
        let mut row_stratum_id: Vec<usize> = vec![0usize; n_rows];
        let mut unit_has_sub: HashSet<(usize, usize)> = HashSet::new();
        let mut next_parent_map: HashMap<(usize, usize), u64> = HashMap::new();
        let mut next_parent_id: u64 = 1;

        for r in 0..n_rows {
            // Skip rows whose parent stage had f_prefix == 0 (cannot contribute to later stages)
            if si > 0 && f_prefix[r] == 0.0 {
                continue;
            }
            let key = (parent_path[r], sc.strata_keys[r].as_str());
            let sid = match stratum_map.get(&key) {
                Some(&id) => id,
                None => {
                    let id = strata_unit_maps.len();
                    stratum_map.insert(key, id);
                    strata_unit_maps.push(HashMap::new());
                    strata_unit_rows.push(Vec::new());
                    strata_fpc_raw.push(sc.fpc_vals[r]);
                    strata_parent_f.push(f_prefix[r]);
                    strata_has_sub.push(false);
                    id
                }
            };
            if let Some(sub) = in_sub {
                if sub[r] {
                    strata_has_sub[sid] = true;
                }
            } else {
                strata_has_sub[sid] = true;
            }
            let uk = sc.su_keys[r].as_str();
            let uid = match strata_unit_maps[sid].get(uk) {
                Some(&id) => id,
                None => {
                    let id = strata_unit_rows[sid].len();
                    strata_unit_maps[sid].insert(uk, id);
                    strata_unit_rows[sid].push(Vec::new());
                    id
                }
            };
            strata_unit_rows[sid][uid].push(r);
            row_stratum_id[r] = sid;
            row_unit_id[r] = uid;
            if in_sub.map(|s| s[r]).unwrap_or(true) {
                unit_has_sub.insert((sid, uid));
            }
        }

        // For stage 1, strata with zero subpopulation observations are omitted
        // (matching Stata's `Note: # strata omitted because they contain no subpopulation members`).
        let mut n_strata_stage = 0usize;
        let mut n_single = 0usize;
        let mut n_certain = 0usize;
        let mut n_non_cert = 0usize;
        let mut n_non_single = 0usize;

        // Precompute unit totals per stratum: unit_totals[sid][uid * valid_k + vi]
        let vk = valid_params.len();
        let mut active_sids: Vec<usize> = Vec::new();
        let mut unit_totals_by_stratum: Vec<Vec<f64>> = vec![Vec::new(); strata_unit_rows.len()];
        let mut strata_f: Vec<f64> = vec![0.0; strata_unit_rows.len()];
        let mut strata_is_cert: Vec<bool> = vec![false; strata_unit_rows.len()];

        for sid in 0..strata_unit_rows.len() {
            if si == 0 && !strata_has_sub[sid] {
                stage1_n_strata_omit += 1;
                continue;
            }
            let nh = strata_unit_rows[sid].len();
            if nh == 0 {
                continue;
            }
            let fh = if sc.has_fpc {
                fpc_rate(strata_fpc_raw[sid], nh)
            } else {
                0.0
            };
            strata_f[sid] = fh;
            let is_cert = sc.has_fpc && (fh >= 1.0 - 1e-12);
            strata_is_cert[sid] = is_cert;

            n_strata_stage += 1;
            if is_cert {
                n_certain += 1;
            } else if nh == 1 {
                n_single += 1;
                n_non_cert += 1;
            } else {
                n_non_cert += 1;
                n_non_single += 1;
            }

            if si == 0 {
                stage1_n_psu += nh;
                for uid in 0..nh {
                    if unit_has_sub.contains(&(sid, uid)) {
                        stage1_n_subpsu += 1;
                    }
                }
            }

            // Aggregate unit totals for this stratum
            let mut ut = vec![0.0_f64; nh * vk];
            for uid in 0..nh {
                for &r in &strata_unit_rows[sid][uid] {
                    for (vi, &pa) in valid_params.iter().enumerate() {
                        ut[uid * vk + vi] += weighted_scores[pa].as_ref().unwrap()[r];
                    }
                }
            }
            unit_totals_by_stratum[sid] = ut;
            active_sids.push(sid);
        }

        if si == 0 {
            stage1_n_strata = n_strata_stage;
            if n_strata_stage > 0 && n_certain == n_strata_stage {
                has_census = true;
            }
        }

        // Compute scale factor for singleunit(scaled)
        let scale_factor = if matches!(su_mode.as_str(), "scaled" | "scal") {
            if n_single > 0 && n_non_single > 0 {
                (n_non_cert as f64) / (n_non_single as f64)
            } else {
                1.0
            }
        } else {
            1.0
        };

        // Grand mean across non-certainty units in this stage for singleunit(centered)
        let mut grand_mean = vec![0.0_f64; vk];
        if matches!(su_mode.as_str(), "centered" | "cent") && n_single > 0 {
            let mut cnt = 0usize;
            for &sid in &active_sids {
                if strata_is_cert[sid] {
                    continue;
                }
                let nh = strata_unit_rows[sid].len();
                let ut = &unit_totals_by_stratum[sid];
                for uid in 0..nh {
                    for vi in 0..vk {
                        grand_mean[vi] += ut[uid * vk + vi];
                    }
                    cnt += 1;
                }
            }
            if cnt > 0 {
                for v in &mut grand_mean {
                    *v /= cnt as f64;
                }
            }
        }

        let mut stage_cov = vec![0.0_f64; vk * vk];
        let mut stage_missing = false;

        for &sid in &active_sids {
            if strata_is_cert[sid] {
                continue;
            }
            let nh = strata_unit_rows[sid].len();
            let fpc_m = (1.0 - strata_f[sid]).max(0.0);
            let pf = strata_parent_f[sid];
            let ut = &unit_totals_by_stratum[sid];
            if nh == 1 {
                match su_mode.as_str() {
                    "certainty" | "cert" => {}
                    "centered" | "cent" => {
                        let mult = pf * fpc_m;
                        for va in 0..vk {
                            let da = ut[va] - grand_mean[va];
                            for vb in va..vk {
                                let db = ut[vb] - grand_mean[vb];
                                stage_cov[va * vk + vb] += mult * da * db;
                            }
                        }
                    }
                    "scaled" | "scal" => {
                        if n_non_single == 0 {
                            stage_missing = true;
                        }
                    }
                    _ => {
                        // missing
                        stage_missing = true;
                    }
                }
                continue;
            }
            let nh_f = nh as f64;
            let mut mean_h = vec![0.0_f64; vk];
            for uid in 0..nh {
                for vi in 0..vk {
                    mean_h[vi] += ut[uid * vk + vi];
                }
            }
            for v in &mut mean_h {
                *v /= nh_f;
            }
            let mult = pf * fpc_m * (nh_f / (nh_f - 1.0));
            for uid in 0..nh {
                let base = uid * vk;
                for va in 0..vk {
                    let da = ut[base + va] - mean_h[va];
                    for vb in va..vk {
                        let db = ut[base + vb] - mean_h[vb];
                        stage_cov[va * vk + vb] += mult * da * db;
                    }
                }
            }
        }

        if stage_missing {
            has_single_missing = true;
        } else {
            let mult_stage = if matches!(su_mode.as_str(), "scaled" | "scal") {
                scale_factor
            } else {
                1.0
            };
            for va in 0..vk {
                let pa = valid_params[va];
                for vb in va..vk {
                    let pb = valid_params[vb];
                    let val = stage_cov[va * vk + vb] * mult_stage;
                    total_cov[pa * k + pb] += val;
                    if pa != pb {
                        total_cov[pb * k + pa] += val;
                    }
                }
            }
        }

        stage_summaries.push(StageSummary {
            n_strata: n_strata_stage,
            n_single,
            n_certain,
            scale_factor,
        });

        // Update parent_path and f_prefix for next stage
        if si + 1 < n_stages {
            for r in 0..n_rows {
                if si > 0 && f_prefix[r] == 0.0 {
                    continue;
                }
                let sid = row_stratum_id[r];
                let uid = row_unit_id[r];
                if si == 0 && !strata_has_sub[sid] {
                    f_prefix[r] = 0.0;
                    continue;
                }
                let fh = strata_f[sid];
                f_prefix[r] *= fh;
                let pid = *next_parent_map.entry((sid, uid)).or_insert_with(|| {
                    let id = next_parent_id;
                    next_parent_id += 1;
                    id
                });
                parent_path[r] = pid;
            }
        }
    }

    if has_single_missing {
        for a in 0..k {
            for b in 0..k {
                total_cov[a * k + b] = f64::NAN;
            }
        }
    }

    let df_r = stage1_n_psu.saturating_sub(stage1_n_strata);
    LinearizedCovResult {
        cov: total_cov,
        has_single_missing,
        has_census,
        stages: stage_summaries,
        n_psu: stage1_n_psu,
        n_subpsu: stage1_n_subpsu,
        n_strata_omit: stage1_n_strata_omit,
        df_r,
    }
}

/// Compute Stata's SRS without-replacement and with-replacement variance
/// matrices (`V_srs`, `V_srswr`) for linearized score variables.
///
/// Follows `[SVY] estat` Eq. (1):
/// `V_srswr(Z) = (M_hat / (m - 1)) * sum_j w_j * (z_j - z_bar) (z_j - z_bar)'`
/// `V_srswor = (1 - f) * V_srswr`, where `f = m / M_hat` if stage 1 has FPC, else 0.
///
/// For subpopulation estimates with `srssubpop == false`, `w_j` is zeroed outside
/// the subpopulation while sums still run over all `m` observations.
/// For `srssubpop == true`, sums run only over the `m_S` subpopulation rows.
pub fn compute_srs_cov(
    raw_scores: &[Option<Vec<f64>>],
    weights: &[f64],
    in_sub: Option<&[bool]>,
    has_fpc: bool,
    srssubpop: bool,
) -> (Vec<f64>, Vec<f64>) {
    let k = raw_scores.len();
    let n = weights.len();
    let mut v_srswr = vec![0.0_f64; k * k];
    let mut v_srswor = vec![0.0_f64; k * k];
    if k == 0 || n < 2 {
        return (v_srswor, v_srswr);
    }
    let valid_params: Vec<usize> = (0..k).filter(|&a| raw_scores[a].is_some()).collect();
    let vk = valid_params.len();

    let mut m_eff = 0usize;
    let mut m_hat = 0.0_f64;
    let mut z_sum = vec![0.0_f64; vk];
    for r in 0..n {
        let is_s = in_sub.map(|s| s[r]).unwrap_or(true);
        if srssubpop && !is_s {
            continue;
        }
        m_eff += 1;
        let w = if is_s { weights[r] } else { 0.0 };
        m_hat += w;
        for (vi, &pa) in valid_params.iter().enumerate() {
            let z = if is_s {
                raw_scores[pa].as_ref().unwrap()[r]
            } else {
                0.0
            };
            z_sum[vi] += w * z;
        }
    }
    if m_eff < 2 || m_hat <= 0.0 {
        return (v_srswor, v_srswr);
    }
    let z_bar: Vec<f64> = z_sum.iter().map(|s| s / m_hat).collect();
    let scale = m_hat / ((m_eff - 1) as f64);
    let f = if has_fpc {
        ((m_eff as f64) / m_hat).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let fpc_m = (1.0 - f).max(0.0);

    // Note: in Stata Eq. (1), for subpopulation with srssubpop==false, w_S_j = I_S(j)*w_j
    // and M_hat is the full population weight sum, while Z_bar is (sum w_S_j z_j)/M_hat.
    let m_hat_pop = if srssubpop {
        m_hat
    } else {
        weights.iter().sum::<f64>()
    };
    let scale_pop = m_hat_pop / ((m_eff - 1) as f64);
    let z_bar_pop: Vec<f64> = z_sum.iter().map(|s| s / m_hat_pop).collect();
    let f_pop = if has_fpc {
        ((m_eff as f64) / m_hat_pop).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let fpc_m_pop = (1.0 - f_pop).max(0.0);

    let _ = (scale, z_bar, fpc_m);
    for r in 0..n {
        let is_s = in_sub.map(|s| s[r]).unwrap_or(true);
        if srssubpop && !is_s {
            continue;
        }
        let w = if is_s { weights[r] } else { 0.0 };
        if w == 0.0 {
            // For srssubpop == false, out-of-subpop rows have w_S_j = 0 so contribute 0.
            continue;
        }
        for va in 0..vk {
            let pa = valid_params[va];
            let za = raw_scores[pa].as_ref().unwrap()[r] - z_bar_pop[va];
            for vb in va..vk {
                let pb = valid_params[vb];
                let zb = raw_scores[pb].as_ref().unwrap()[r] - z_bar_pop[vb];
                let inc = scale_pop * w * za * zb;
                v_srswr[pa * k + pb] += inc;
                if pa != pb {
                    v_srswr[pb * k + pa] += inc;
                }
            }
        }
    }
    for i in 0..(k * k) {
        v_srswor[i] = fpc_m_pop * v_srswr[i];
    }
    for a in 0..k {
        if raw_scores[a].is_none() {
            for b in 0..k {
                v_srswor[a * k + b] = f64::NAN;
                v_srswor[b * k + a] = f64::NAN;
                v_srswr[a * k + b] = f64::NAN;
                v_srswr[b * k + a] = f64::NAN;
            }
        }
    }
    (v_srswor, v_srswr)
}

/// Compute misspecified SRS variance matrix `V_msp` (ignoring weights, strata,
/// and clustering) for `estat effects, meff meft`.
///
/// Follows `[SVY] estat`:
/// `V_msp(Y_msp) = (M_hat^2 / (m * (m - 1))) * sum (z_j - z_bar)^2`
/// (with `m_S`, `M_hat_S` for subpopulations).
pub fn compute_msp_cov(
    raw_scores: &[Option<Vec<f64>>],
    weights: &[f64],
    in_sub: Option<&[bool]>,
) -> Vec<f64> {
    let k = raw_scores.len();
    let n = weights.len();
    let mut v_msp = vec![0.0_f64; k * k];
    if k == 0 || n < 2 {
        return v_msp;
    }
    let valid_params: Vec<usize> = (0..k).filter(|&a| raw_scores[a].is_some()).collect();
    let vk = valid_params.len();
    let mut m_sub = 0usize;
    let mut m_hat_sub = 0.0_f64;
    let mut sums = vec![0.0_f64; vk];
    for r in 0..n {
        if !in_sub.map(|s| s[r]).unwrap_or(true) {
            continue;
        }
        m_sub += 1;
        m_hat_sub += weights[r];
        for (vi, &pa) in valid_params.iter().enumerate() {
            sums[vi] += raw_scores[pa].as_ref().unwrap()[r];
        }
    }
    if m_sub < 2 {
        return v_msp;
    }
    let means: Vec<f64> = sums.iter().map(|s| s / (m_sub as f64)).collect();
    let scale = (m_hat_sub * m_hat_sub) / ((m_sub as f64) * ((m_sub - 1) as f64));
    for r in 0..n {
        if !in_sub.map(|s| s[r]).unwrap_or(true) {
            continue;
        }
        for va in 0..vk {
            let pa = valid_params[va];
            let da = raw_scores[pa].as_ref().unwrap()[r] - means[va];
            for vb in va..vk {
                let pb = valid_params[vb];
                let db = raw_scores[pb].as_ref().unwrap()[r] - means[vb];
                let inc = scale * da * db;
                v_msp[pa * k + pb] += inc;
                if pa != pb {
                    v_msp[pb * k + pa] += inc;
                }
            }
        }
    }
    for a in 0..k {
        if raw_scores[a].is_none() {
            for b in 0..k {
                v_msp[a * k + b] = f64::NAN;
                v_msp[b * k + a] = f64::NAN;
            }
        }
    }
    v_msp
}

/// Compute `V_msp` specifically for `svy: mean` / `svy: proportion` where
/// `V_msp = s^2_unw / m_S` (matches `ci means` unweighted variance!).
pub fn compute_msp_mean_cov(
    values_per_param: &[Vec<f64>],
    in_sub: Option<&[bool]>,
    group_of_row: Option<&[Option<usize>]>,
    param_group: Option<&[usize]>,
) -> Vec<f64> {
    let k = values_per_param.len();
    let n = values_per_param.first().map(|v| v.len()).unwrap_or(0);
    let mut v_msp = vec![0.0_f64; k * k];
    if k == 0 || n == 0 {
        return v_msp;
    }
    // For each param, determine its active row mask
    let is_active = |p: usize, r: usize| -> bool {
        if !in_sub.map(|s| s[r]).unwrap_or(true) {
            return false;
        }
        if let (Some(gor), Some(pg)) = (group_of_row, param_group) {
            return gor[r] == Some(pg[p]);
        }
        true
    };
    let mut counts = vec![0usize; k];
    let mut means = vec![0.0_f64; k];
    for p in 0..k {
        let mut s = 0.0;
        let mut c = 0usize;
        for r in 0..n {
            if is_active(p, r) {
                s += values_per_param[p][r];
                c += 1;
            }
        }
        counts[p] = c;
        means[p] = if c > 0 { s / (c as f64) } else { 0.0 };
    }
    for a in 0..k {
        if counts[a] < 2 {
            continue;
        }
        for b in a..k {
            if counts[b] < 2 {
                continue;
            }
            // Disjoint over() groups have zero misspecified covariance
            if let Some(pg) = param_group {
                if pg[a] != pg[b] {
                    continue;
                }
            }
            let c = counts[a] as f64;
            let mut ss = 0.0;
            for r in 0..n {
                if is_active(a, r) && is_active(b, r) {
                    ss += (values_per_param[a][r] - means[a])
                        * (values_per_param[b][r] - means[b]);
                }
            }
            let val = ss / (c * (c - 1.0));
            v_msp[a * k + b] = val;
            v_msp[b * k + a] = val;
        }
    }
    v_msp
}

/// Compute Stata's adjusted Wald F test statistic:
/// `F_adj = ((df_r - k + 1) / (k * df_r)) * W` with `(k, df_r - k + 1)` df,
/// or unadjusted `F = W / k` with `(k, df_r)` df when `adjust == false`.
pub fn wald_f_stat(
    b: &[f64],
    vcov: &[f64],
    param_indices: &[usize],
    df_r: f64,
    adjust: bool,
) -> Option<(f64, f64, f64, f64)> {
    let k = param_indices.len();
    let total_p = b.len();
    if k == 0 || !df_r.is_finite() || df_r <= 0.0 {
        return None;
    }
    let mut sub_b = Vec::with_capacity(k);
    let mut sub_v = vec![vec![0.0_f64; k]; k];
    for (i, &pi) in param_indices.iter().enumerate() {
        let bi = b[pi];
        if !bi.is_finite() {
            return None;
        }
        sub_b.push(bi);
        for (j, &pj) in param_indices.iter().enumerate() {
            let vij = vcov[pi * total_p + pj];
            if !vij.is_finite() {
                return None;
            }
            sub_v[i][j] = vij;
        }
    }
    let v_inv = crate::regression::invert_matrix(&sub_v).ok()?;
    let mut w = 0.0_f64;
    for i in 0..k {
        for j in 0..k {
            w += sub_b[i] * v_inv[i][j] * sub_b[j];
        }
    }
    if !w.is_finite() || w < 0.0 {
        return None;
    }
    let kf = k as f64;
    let (f_val, df2) = if adjust {
        let d2 = df_r - kf + 1.0;
        if d2 <= 0.0 {
            return None;
        }
        ((d2 / (kf * df_r)) * w, d2)
    } else {
        (w / kf, df_r)
    };
    let p_val = crate::regression::f_sf(f_val, kf, df2);
    Some((f_val, kf, df2, p_val))
}

/// Symmetrize a flattened row-major `k x k` matrix.
pub fn symmetrize_flat(m: &mut [f64], k: usize) {
    for i in 0..k {
        for j in (i + 1)..k {
            let a = m[i * k + j];
            let b = m[j * k + i];
            if a.is_finite() && b.is_finite() {
                let avg = 0.5 * (a + b);
                m[i * k + j] = avg;
                m[j * k + i] = avg;
            }
        }
    }
}
