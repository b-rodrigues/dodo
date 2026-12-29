#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity
)]

//! Choice Models (`[CM]`) numerical engines and shared state types.
//!
//! Covers:
//! - `CmSettings` stored in `Dataset.characteristics` (`_cm_*`)
//! - Quasi-Monte Carlo sequences (Halton, Hammersley, MT64 random, antithetics)
//! - Exact Stata 19 default `intpoints()` formulas
//! - `cmclogit`: Conditional logit (McFadden's) choice model
//! - `cmrologit`: Rank-ordered logit (exact marginal DP, Efron, Breslow, none)
//! - `nlogit`: RUM-consistent and nonnormalized nested logit
//! - `cmmixlogit` / `cmxtmixlogit`: Mixed logit MSL with analytical gradients
//! - `cmmprobit` / `cmroprobit`: Multinomial & rank-ordered probit via GHK

use std::collections::{BTreeMap, HashMap};

use dta::stata::dta::characteristic::CharacteristicTarget;

use crate::dataset::{Cell, Dataset};
use crate::regression::{
    chi2_sf, invert_matrix, jacobi_eigen_symmetric, normal_cdf, normal_inv_cdf, sandwich_matrix,
    DesignTerm, VceMode,
};
use crate::rng::Mt64;

// ---------------------------------------------------------------------------
// CM Settings (persisted in Dataset.characteristics)
// ---------------------------------------------------------------------------

pub const CHAR_CM_CASEID: &str = "_cm_caseid";
pub const CHAR_CM_ALTVAR: &str = "_cm_altvar";
pub const CHAR_CM_PANELVAR: &str = "_cm_panelvar";
pub const CHAR_CM_TIMEVAR: &str = "_cm_timevar";
pub const CHAR_CM_PANELALTID: &str = "_cm_panelaltid";
pub const CHAR_CM_NOALTS: &str = "_cm_noalternatives";

#[derive(Debug, Clone, Default)]
pub struct CmSettings {
    pub caseid: String,
    pub altvar: Option<String>,
    pub panelvar: Option<String>,
    pub timevar: Option<String>,
    pub panelaltid: Option<String>,
    pub noalternatives: bool,
}

impl CmSettings {
    pub fn is_panel(&self) -> bool {
        self.panelvar.is_some() && self.timevar.is_some()
    }
}

pub fn get_dataset_char(ds: &Dataset, name: &str) -> Option<String> {
    ds.characteristics
        .iter()
        .find(|c| matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name)
        .map(|c| c.value().trim().to_string())
        .filter(|s| !s.is_empty())
}

pub fn set_dataset_char(ds: &mut Dataset, name: &str, value: &str) {
    ds.characteristics
        .retain(|c| !(matches!(c.target(), CharacteristicTarget::Dataset) && c.name() == name));
    if !value.is_empty() {
        if let Ok(ch) =
            crate::dataset::make_characteristic(CharacteristicTarget::Dataset, name, value)
        {
            ds.characteristics.push(ch);
        }
    }
}

pub fn get_cm_settings(ds: &Dataset) -> Option<CmSettings> {
    let caseid = get_dataset_char(ds, CHAR_CM_CASEID)?;
    let noalt = get_dataset_char(ds, CHAR_CM_NOALTS).as_deref() == Some("1");
    let altvar = if noalt {
        None
    } else {
        get_dataset_char(ds, CHAR_CM_ALTVAR)
    };
    Some(CmSettings {
        caseid,
        altvar,
        panelvar: get_dataset_char(ds, CHAR_CM_PANELVAR),
        timevar: get_dataset_char(ds, CHAR_CM_TIMEVAR),
        panelaltid: get_dataset_char(ds, CHAR_CM_PANELALTID),
        noalternatives: noalt,
    })
}

pub fn set_cm_settings(ds: &mut Dataset, s: &CmSettings) {
    set_dataset_char(ds, CHAR_CM_CASEID, &s.caseid);
    set_dataset_char(
        ds,
        CHAR_CM_ALTVAR,
        s.altvar.as_deref().unwrap_or(""),
    );
    set_dataset_char(
        ds,
        CHAR_CM_PANELVAR,
        s.panelvar.as_deref().unwrap_or(""),
    );
    set_dataset_char(
        ds,
        CHAR_CM_TIMEVAR,
        s.timevar.as_deref().unwrap_or(""),
    );
    set_dataset_char(
        ds,
        CHAR_CM_PANELALTID,
        s.panelaltid.as_deref().unwrap_or(""),
    );
    set_dataset_char(
        ds,
        CHAR_CM_NOALTS,
        if s.noalternatives { "1" } else { "" },
    );
}

pub fn clear_cm_settings(ds: &mut Dataset) {
    for key in [
        CHAR_CM_CASEID,
        CHAR_CM_ALTVAR,
        CHAR_CM_PANELVAR,
        CHAR_CM_TIMEVAR,
        CHAR_CM_PANELALTID,
        CHAR_CM_NOALTS,
    ] {
        set_dataset_char(ds, key, "");
    }
}

// ---------------------------------------------------------------------------
// Alternatives & Shared Model State Types
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct AltLevel {
    pub numeric_val: Option<f64>,
    pub string_val: Option<String>,
    pub label: String,
    pub eq_name: String,
}

impl AltLevel {
    pub fn matches_cell(&self, cell: &Cell) -> bool {
        match (self.numeric_val, &self.string_val, cell) {
            (Some(nv), _, Cell::Number(cv)) => (*cv - nv).abs() < 1e-12,
            (_, Some(sv), Cell::String(cs)) => cs == sv,
            _ => false,
        }
    }
}

pub fn sanitize_eq_name(label: &str, fallback: &str) -> String {
    let trimmed = label.trim();
    if trimmed.is_empty() {
        return fallback.to_string();
    }
    trimmed.to_string()
}

pub fn collect_alt_levels(ds: &Dataset, alt_col: usize, rows: &[usize]) -> Vec<AltLevel> {
    let meta = &ds.variables[alt_col];
    let vl = if !meta.value_label.is_empty() {
        ds.value_labels.iter().find(|s| s.name() == meta.value_label)
    } else {
        None
    };
    let is_str = matches!(
        meta.storage_type,
        dta::stata::dta::variable_type::VariableType::FixedString(_)
            | dta::stata::dta::variable_type::VariableType::LongString
    );
    if is_str {
        let mut vals: Vec<String> = Vec::new();
        for &r in rows {
            if let Cell::String(s) = &ds.rows[r][alt_col] {
                if !vals.contains(s) {
                    vals.push(s.clone());
                }
            }
        }
        vals.sort();
        vals.into_iter()
            .enumerate()
            .map(|(i, s)| {
                let eq = sanitize_eq_name(&s, &format!("alt{}", i + 1));
                AltLevel {
                    numeric_val: None,
                    string_val: Some(s.clone()),
                    label: s,
                    eq_name: eq,
                }
            })
            .collect()
    } else {
        let mut nums: Vec<f64> = Vec::new();
        for &r in rows {
            if let Some(v) = ds.rows[r][alt_col].as_number() {
                if !nums.iter().any(|&x| (x - v).abs() < 1e-12) {
                    nums.push(v);
                }
            }
        }
        nums.sort_by(|a, b| a.total_cmp(b));
        nums.into_iter()
            .enumerate()
            .map(|(i, v)| {
                let lbl = if v.fract() == 0.0 && v.abs() < i32::MAX as f64 {
                    let iv = v.round() as i32;
                    vl.and_then(|s| s.entries().iter().find(|e| e.value() == iv).map(|e| e.label().to_string()))
                        .unwrap_or_else(|| format!("{iv}"))
                } else {
                    format!("{v}")
                };
                let eq = sanitize_eq_name(&lbl, &format!("alt{}", i + 1));
                AltLevel {
                    numeric_val: Some(v),
                    string_val: None,
                    label: lbl,
                    eq_name: eq,
                }
            })
            .collect()
    }
}

pub fn cell_to_key(c: &Cell) -> String {
    match c {
        Cell::Number(v) => {
            if v.fract() == 0.0 && v.abs() < 1e15 {
                format!("{}", *v as i64)
            } else {
                format!("{:.15e}", v)
            }
        }
        Cell::String(s) => format!("S:{s}"),
        Cell::Missing => "M:.".to_string(),
        Cell::ExtendedMissing(m) => format!("M:{m}"),
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChoiceModelKind {
    CmClogit,
    CmMixlogit,
    CmXtMixlogit,
    CmMprobit,
    CmRologit,
    CmRoprobit,
    Nlogit,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntMethod {
    Hammersley,
    Halton,
    Random,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AntitheticMode {
    None,
    Uni,
    Multi,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MixDist {
    Normal,
    Lognormal,
    Tnormal,
    Uniform,
    Triangular,
    Correlated,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MixCorrMetric {
    Correlation,
    Covariance,
    Cholesky,
}

#[derive(Debug, Clone)]
pub struct MixGroupSpec {
    pub dist: MixDist,
    pub term_indices: Vec<usize>, // indices into model's `rand_terms`
}

#[derive(Debug, Clone)]
pub enum ProbitCovSpec {
    /// Default differenced Cholesky (`(J-1) x (J-1)` differenced against `base_idx`).
    DiffCholesky,
    /// Structural `J x J` unstructured covariance (base var=1, scale var=1, base corr=0).
    StructuralUnstructured,
    /// Factor covariance of dimension `d` (`Sigma = I + C*C'` or `Omega = I + C*C'`).
    Factor { dim: usize, structural: bool },
    /// General pattern/fixed covariance matrix on `J x J` latent errors (structural).
    Pattern {
        /// `std_map[j]`: `None` => fixed value in `std_fixed[j]`, `Some(p)` => 0-based param index `p`.
        std_map: Vec<Option<usize>>,
        std_fixed: Vec<f64>,
        n_std_params: usize,
        /// `cor_map[i][j]` for `i > j`: `None` => fixed value in `cor_fixed[i][j]`, `Some(p)` => param index `p`.
        cor_map: Vec<Vec<Option<usize>>>,
        cor_fixed: Vec<Vec<f64>>,
        n_cor_params: usize,
    },
}

#[derive(Debug, Clone)]
pub struct ProbitState {
    pub cov_spec: ProbitCovSpec,
    pub structural: bool,
    pub base_idx: usize,
    pub scale_idx: usize,
    pub cov_param_start: usize, // index into full parameter vector theta
    pub int_method: IntMethod,
    pub int_points: usize,
    pub int_burn: usize,
    pub int_seed: u64,
    pub antithetics: bool,
}

#[derive(Debug, Clone)]
pub struct MixLogitState {
    pub rand_term_names: Vec<String>,
    pub rand_terms: Vec<DesignTerm>,
    pub groups: Vec<MixGroupSpec>,
    pub corr_metric: MixCorrMetric,
    pub cov_param_start: usize,
    pub int_method: IntMethod,
    pub int_points: usize,
    pub draws: Vec<Vec<f64>>, // [M][d] cached uniform draws
}

#[derive(Debug, Clone)]
pub struct NlogitLevelSpec {
    pub var_name: String,
    pub var_col: usize,
    pub levels: Vec<AltLevel>,
    pub byalt_term_names: Vec<String>,
    pub byalt_terms: Vec<DesignTerm>,
    pub base_idx: usize,
    pub noconstant: bool,
}

#[derive(Debug, Clone)]
pub struct NlogitState {
    pub level1: NlogitLevelSpec,
    pub level2_var_name: String,
    pub level2_var_col: usize,
    pub level2_levels: Vec<AltLevel>,
    pub alt_byalt_term_names: Vec<String>,
    pub alt_byalt_terms: Vec<DesignTerm>,
    pub alt_base_idx: usize,
    pub alt_noconstant: bool,
    pub nonnormalized: bool,
    pub tau_start: usize,
    pub branch_param_start: usize,
}

#[derive(Debug, Clone)]
pub struct ChoiceModelState {
    pub kind: ChoiceModelKind,
    pub depvar_name: String,
    pub depvar_col: usize,
    pub caseid_name: String,
    pub caseid_col: usize,
    pub altvar_name: Option<String>,
    pub altvar_col: Option<usize>,
    pub panelvar_name: Option<String>,
    pub timevar_name: Option<String>,
    pub alts: Vec<AltLevel>,
    pub base_idx: usize,
    pub noconstant: bool,
    pub offset_col: Option<usize>,
    pub reverse: bool,
    pub incomplete_code: Option<f64>,
    pub ties_method: String,
    /// Alternative-specific fixed variables (`indepvars`).
    pub ind_tokens: Vec<String>,
    pub ind_term_names: Vec<String>,
    pub ind_terms: Vec<DesignTerm>,
    /// Case-specific variables (`casevars`).
    pub case_tokens: Vec<String>,
    pub case_term_names: Vec<String>,
    pub case_terms: Vec<DesignTerm>,
    /// Full parameter vector `theta` (optimization parameterization) and display stripe.
    pub param_eqs: Vec<String>,
    pub param_names: Vec<String>,
    pub full_names: Vec<String>, // "eq:name"
    pub theta: Vec<f64>,
    pub vcov: Vec<Vec<f64>>,
    /// Display-scale parameter vector (e.g., positive sd / corr in mixed logit).
    pub display_b: Vec<f64>,
    pub display_vcov: Vec<Vec<f64>>,
    pub sample_mask: Vec<bool>,
    pub n_obs: usize,
    pub n_cases: usize,
    pub n_panels: Option<usize>,
    pub ll: f64,
    pub ll_0: Option<f64>,
    pub chi2: f64,
    pub df_m: usize,
    pub p_val: f64,
    pub chi2_c: Option<f64>,
    pub df_c: Option<usize>,
    pub p_c: Option<f64>,
    pub vce: VceMode,
    pub n_clust: Option<usize>,
    pub rank: usize,
    pub wtype: Option<String>,
    pub wexp: Option<String>,
    pub ic: usize,
    pub converged: bool,
    pub alt_min: usize,
    pub alt_avg: f64,
    pub alt_max: usize,
    pub mix: Option<MixLogitState>,
    pub probit: Option<ProbitState>,
    pub nlogit: Option<NlogitState>,
}

// ---------------------------------------------------------------------------
// Quasi-Monte Carlo Sequences & Default Integration Points
// ---------------------------------------------------------------------------

pub fn first_primes(count: usize) -> Vec<usize> {
    let mut primes = Vec::with_capacity(count);
    let mut cand = 2usize;
    while primes.len() < count {
        let is_p = primes
            .iter()
            .take_while(|&&p| p * p <= cand)
            .all(|&p| !cand.is_multiple_of(p));
        if is_p {
            primes.push(cand);
        }
        cand += 1;
    }
    primes
}

pub fn radical_inverse(mut index: usize, base: usize) -> f64 {
    let mut f = 1.0 / (base as f64);
    let mut r = 0.0;
    while index > 0 {
        r += f * ((index % base) as f64);
        index /= base;
        f /= base as f64;
    }
    r
}

pub fn generate_draws(
    dim: usize,
    n_pts: usize,
    method: IntMethod,
    burn: usize,
    seed: u64,
    anti: AntitheticMode,
) -> Vec<Vec<f64>> {
    if dim == 0 || n_pts == 0 {
        return vec![Vec::new(); n_pts.max(1)];
    }
    let mut base: Vec<Vec<f64>> = Vec::with_capacity(n_pts);
    match method {
        IntMethod::Hammersley => {
            let primes = first_primes(dim.saturating_sub(1));
            for l in 0..n_pts {
                let mut row = Vec::with_capacity(dim);
                let h0 = ((2 * l + 1) as f64) / ((2 * n_pts) as f64);
                row.push(h0.clamp(1e-12, 1.0 - 1e-12));
                for &p in &primes {
                    let u = radical_inverse(burn + l + 1, p);
                    row.push(u.clamp(1e-12, 1.0 - 1e-12));
                }
                base.push(row);
            }
        }
        IntMethod::Halton => {
            let primes = first_primes(dim);
            for l in 0..n_pts {
                let mut row = Vec::with_capacity(dim);
                for &p in &primes {
                    let u = radical_inverse(burn + l + 1, p);
                    row.push(u.clamp(1e-12, 1.0 - 1e-12));
                }
                base.push(row);
            }
        }
        IntMethod::Random => {
            let mut rng = Mt64::new(seed);
            for _ in 0..n_pts {
                let mut row = Vec::with_capacity(dim);
                for _ in 0..dim {
                    let raw = ((rng.next_u64() >> 11) as f64) / 9007199254740992.0;
                    let u = raw.clamp(1e-12, 1.0 - 1e-12);
                    row.push(u);
                }
                base.push(row);
            }
        }
    }
    match anti {
        AntitheticMode::None => base,
        AntitheticMode::Uni => {
            let mut out = Vec::with_capacity(base.len() * 2);
            for r in base {
                let anti_r: Vec<f64> = r.iter().map(|&u| (1.0 - u).clamp(1e-12, 1.0 - 1e-12)).collect();
                out.push(r);
                out.push(anti_r);
            }
            out
        }
        AntitheticMode::Multi => {
            let d = dim.min(8);
            let n_signs = 1usize << d;
            let mut out = Vec::with_capacity(base.len() * n_signs);
            for r in base {
                for mask in 0..n_signs {
                    let mut flipped = r.clone();
                    for (j, val) in flipped.iter_mut().enumerate().take(d) {
                        if (mask >> j) & 1 == 1 {
                            *val = (1.0 - *val).clamp(1e-12, 1.0 - 1e-12);
                        }
                    }
                    out.push(flipped);
                }
            }
            out
        }
    }
}

/// Generate per-case flat GHK draw buffers matching Stata 19 `ghkfast` block ordering:
/// - `Hammersley`: dim 0 is `(2*l + 1) / (2*n_pts)` per case; dims `1..dim` use continuous
///   across-case Halton index `burn + ci * n_pts + l + 1` with prime bases `2, 3, 5, ...`.
/// - `Halton`: all dims `0..dim` use `burn + ci * n_pts + l + 1`.
/// - `Random`: sequential `Mt64::new(seed)` draws per case.
///
/// Each returned `Vec<f64>` has length `n_pts * dim` laid out as `buf[l * dim + k]`.
pub fn generate_probit_case_draws(
    n_cases: usize,
    dim: usize,
    n_pts: usize,
    method: IntMethod,
    burn: usize,
    seed: u64,
) -> Vec<Vec<f64>> {
    if dim == 0 || n_pts == 0 {
        return vec![Vec::new(); n_cases];
    }
    let mut out = Vec::with_capacity(n_cases);
    match method {
        IntMethod::Hammersley => {
            let primes = first_primes(dim.saturating_sub(1));
            for ci in 0..n_cases {
                let mut buf = vec![0.0_f64; n_pts * dim];
                let base_idx = burn + ci * n_pts;
                for l in 0..n_pts {
                    let row_off = l * dim;
                    buf[row_off] = (((2 * l + 1) as f64) / ((2 * n_pts) as f64)).clamp(1e-12, 1.0 - 1e-12);
                    for (j, &p) in primes.iter().enumerate() {
                        buf[row_off + 1 + j] = radical_inverse(base_idx + l + 1, p).clamp(1e-12, 1.0 - 1e-12);
                    }
                }
                out.push(buf);
            }
        }
        IntMethod::Halton => {
            let primes = first_primes(dim);
            for ci in 0..n_cases {
                let mut buf = vec![0.0_f64; n_pts * dim];
                let base_idx = burn + ci * n_pts;
                for l in 0..n_pts {
                    let row_off = l * dim;
                    for (k, &p) in primes.iter().enumerate() {
                        buf[row_off + k] = radical_inverse(base_idx + l + 1, p).clamp(1e-12, 1.0 - 1e-12);
                    }
                }
                out.push(buf);
            }
        }
        IntMethod::Random => {
            let mut rng = Mt64::new(seed);
            for _ in 0..n_cases {
                let mut buf = vec![0.0_f64; n_pts * dim];
                for v in &mut buf {
                    let raw = ((rng.next_u64() >> 11) as f64) / 9007199254740992.0;
                    *v = raw.clamp(1e-12, 1.0 - 1e-12);
                }
                out.push(buf);
            }
        }
    }
    out
}

/// Exact Stata 19 default `intpoints()` for `cmmixlogit` / `cmxtmixlogit`.
pub fn default_mixlogit_intpoints(
    n_units: usize,
    r_rand: usize,
    v_cov: usize,
    method: IntMethod,
    anti: AntitheticMode,
) -> usize {
    let n = n_units as f64;
    let complexity = ((r_rand + 5) as f64).ln() + (v_cov as f64);
    let base = match anti {
        AntitheticMode::Multi => 250 + (0.5 * (n * complexity).sqrt()).ceil() as usize,
        _ => 500 + (2.5 * (n * complexity).sqrt()).ceil() as usize,
    };
    if method == IntMethod::Random {
        base * 2
    } else {
        base
    }
}

/// Exact Stata 19 default `intpoints()` for `cmmprobit` / `cmroprobit`.
pub fn default_probit_intpoints(
    n_cases: usize,
    k_reg: usize,
    n_alts: usize,
    method: IntMethod,
) -> usize {
    let v_full = if n_alts >= 2 {
        n_alts * (n_alts - 1) / 2 - 1
    } else {
        0
    };
    let n = n_cases as f64;
    let complexity = ((k_reg + 5) as f64).ln() + (v_full as f64);
    let base = 500 + (2.5 * (n * complexity).sqrt()).ceil() as usize;
    if method == IntMethod::Random {
        base * 2
    } else {
        base
    }
}

pub fn default_mixlogit_burn(dim: usize, method: IntMethod) -> usize {
    match method {
        IntMethod::Random => 0,
        IntMethod::Halton => first_primes(dim.max(1)).last().copied().unwrap_or(0),
        IntMethod::Hammersley => {
            if dim <= 1 {
                0
            } else {
                first_primes(dim - 1).last().copied().unwrap_or(0)
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Matrix & Optimization Helpers
// ---------------------------------------------------------------------------

pub fn cholesky_lower(a: &[Vec<f64>]) -> Option<Vec<Vec<f64>>> {
    let n = a.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i][j];
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if sum <= 1e-14 || !sum.is_finite() {
                    return None;
                }
                l[i][j] = sum.sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    Some(l)
}

pub fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = if m > 0 { a[0].len() } else { 0 };
    let n = if !b.is_empty() { b[0].len() } else { 0 };
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for t in 0..k {
            let ait = a[i][t];
            if ait == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += ait * b[t][j];
            }
        }
    }
    out
}

pub fn mat_transpose(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    if m == 0 {
        return Vec::new();
    }
    let n = a[0].len();
    let mut out = vec![vec![0.0; m]; n];
    for (i, row) in a.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            out[j][i] = val;
        }
    }
    out
}

/// Invert a symmetric matrix using regularized pseudoinverse fallback if singular.
pub fn invert_sym_safe(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let p = a.len();
    if p == 0 {
        return Vec::new();
    }
    if let Ok(inv) = invert_matrix(a) {
        if inv.iter().flatten().all(|v| v.is_finite()) {
            return sym_avg(&inv);
        }
    }
    // Spectral pseudoinverse
    let (evals, evecs) = jacobi_eigen_symmetric(a);
    let max_ev = evals.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    let tol = max_ev * 1e-12;
    let mut inv = vec![vec![0.0; p]; p];
    for k in 0..p {
        if evals[k].abs() > tol {
            let w = 1.0 / evals[k];
            for i in 0..p {
                for j in 0..p {
                    inv[i][j] += w * evecs[i][k] * evecs[j][k];
                }
            }
        }
    }
    inv
}

pub fn sym_avg(a: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let p = a.len();
    let mut out = a.to_vec();
    for i in 0..p {
        for j in (i + 1)..p {
            let m = 0.5 * (out[i][j] + out[j][i]);
            out[i][j] = m;
            out[j][i] = m;
        }
    }
    out
}

/// Parameterization `theta = c0 + T * z` for linear equality constraints `C * theta = r`.
#[derive(Debug, Clone)]
pub struct ConstraintBasis {
    pub c0: Vec<f64>,
    pub t_mat: Vec<Vec<f64>>, // p x d
    pub p: usize,
    pub d: usize,
}

impl ConstraintBasis {
    pub fn unconstrained(p: usize) -> Self {
        let mut t = vec![vec![0.0; p]; p];
        for (i, row) in t.iter_mut().enumerate() {
            row[i] = 1.0;
        }
        Self {
            c0: vec![0.0; p],
            t_mat: t,
            p,
            d: p,
        }
    }

    pub fn from_constraints(p: usize, c_rows: &[Vec<f64>], r_vals: &[f64]) -> Result<Self, String> {
        if c_rows.is_empty() {
            return Ok(Self::unconstrained(p));
        }
        // Form G = C' C (p x p) and eigen-decompose to find range and null space.
        let mut g = vec![vec![0.0; p]; p];
        for row in c_rows {
            for i in 0..p {
                for j in 0..p {
                    g[i][j] += row[i] * row[j];
                }
            }
        }
        let (evals, evecs) = jacobi_eigen_symmetric(&g);
        let max_ev = evals.iter().copied().fold(0.0_f64, f64::max);
        let tol = (max_ev * 1e-11).max(1e-12);
        // Particular solution c0 = C^+ r via (C'C)^+ C' r
        let mut ctr = vec![0.0; p];
        for (row, &rv) in c_rows.iter().zip(r_vals.iter()) {
            for i in 0..p {
                ctr[i] += row[i] * rv;
            }
        }
        let mut c0 = vec![0.0; p];
        for (k, &ev) in evals.iter().enumerate() {
            if ev > tol {
                let mut dot = 0.0;
                for i in 0..p {
                    dot += evecs[i][k] * ctr[i];
                }
                let coeff = dot / ev;
                for i in 0..p {
                    c0[i] += coeff * evecs[i][k];
                }
            }
        }
        for (row, &rv) in c_rows.iter().zip(r_vals.iter()) {
            let lhs: f64 = row.iter().zip(c0.iter()).map(|(&a, &b)| a * b).sum();
            if (lhs - rv).abs() > 1e-6 * (1.0 + rv.abs()) {
                return Err(crate::errors::rc_err(412, "inconsistent constraints"));
            }
        }
        let null_cols: Vec<usize> = evals
            .iter()
            .enumerate()
            .filter(|(_, &ev)| ev <= tol)
            .map(|(k, _)| k)
            .collect();
        let d = null_cols.len();
        let mut t_mat = vec![vec![0.0; d]; p];
        for (j, &k) in null_cols.iter().enumerate() {
            for i in 0..p {
                t_mat[i][j] = evecs[i][k];
            }
        }
        Ok(Self { c0, t_mat, p, d })
    }

    pub fn to_theta(&self, z: &[f64]) -> Vec<f64> {
        let mut theta = self.c0.clone();
        for i in 0..self.p {
            let mut s = 0.0;
            for (j, &zj) in z.iter().enumerate() {
                s += self.t_mat[i][j] * zj;
            }
            theta[i] += s;
        }
        theta
    }

    pub fn project_z(&self, theta: &[f64]) -> Vec<f64> {
        let mut z = vec![0.0; self.d];
        for j in 0..self.d {
            let mut s = 0.0;
            for i in 0..self.p {
                s += self.t_mat[i][j] * (theta[i] - self.c0[i]);
            }
            z[j] = s;
        }
        z
    }

    pub fn grad_to_z(&self, grad_theta: &[f64]) -> Vec<f64> {
        let mut gz = vec![0.0; self.d];
        for j in 0..self.d {
            let mut s = 0.0;
            for (i, &gi) in grad_theta.iter().enumerate() {
                s += self.t_mat[i][j] * gi;
            }
            gz[j] = s;
        }
        gz
    }

    pub fn vcov_to_theta(&self, v_z: &[Vec<f64>]) -> Vec<Vec<f64>> {
        let tv = mat_mul(&self.t_mat, v_z);
        let tt = mat_transpose(&self.t_mat);
        sym_avg(&mat_mul(&tv, &tt))
    }
}

/// BFGS maximizer with Armijo backtracking line search.
/// Returns `(x_opt, f_opt, grad_opt, n_iters, converged)`.
pub fn maximize_bfgs<F>(
    x0: &[f64],
    mut eval_fg: F,
    max_iter: usize,
    grad_tol: f64,
    ll_tol: f64,
) -> (Vec<f64>, f64, Vec<f64>, usize, bool)
where
    F: FnMut(&[f64]) -> Option<(f64, Vec<f64>)>,
{
    let p = x0.len();
    let mut x = x0.to_vec();
    let (mut f, mut g) = match eval_fg(&x) {
        Some(v) if v.0.is_finite() => v,
        _ => return (x, f64::NEG_INFINITY, vec![0.0; p], 0, false),
    };
    if p == 0 {
        return (x, f, g, 0, true);
    }
    // `h_inv` approximates `(-Hessian)^{-1}` (positive definite for maximization).
    let mut h_inv = vec![vec![0.0; p]; p];
    for (i, row) in h_inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let mut converged = false;
    let mut iters = 0usize;
    for iter in 0..max_iter {
        iters = iter;
        let g_norm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if g_norm < grad_tol {
            converged = true;
            break;
        }
        // Compute ascent direction d = h_inv * g
        let mut d = vec![0.0; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += h_inv[i][j] * g[j];
            }
            d[i] = s;
        }
        let mut gtd: f64 = g.iter().zip(&d).map(|(&gi, &di)| gi * di).sum();
        if !gtd.is_finite() || gtd <= 0.0 {
            // Reset to steepest ascent
            for (i, row) in h_inv.iter_mut().enumerate() {
                row.fill(0.0);
                row[i] = 1.0;
            }
            d = g.clone();
            gtd = g.iter().map(|&gi| gi * gi).sum();
            if gtd <= 0.0 {
                converged = true;
                break;
            }
        }
        // Cap absurd initial steps
        let d_max = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = if d_max > 10.0 { 10.0 / d_max } else { 1.0 };
        let c1 = 1e-4;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = f;
        let mut g_new = g.clone();
        for _ in 0..40 {
            for i in 0..p {
                x_new[i] = x[i] + alpha * d[i];
            }
            if let Some((fnv, gnv)) = eval_fg(&x_new) {
                if fnv.is_finite()
                    && gnv.iter().all(|v| v.is_finite())
                    && fnv >= f + c1 * alpha * gtd
                {
                    f_new = fnv;
                    g_new = gnv;
                    accepted = true;
                    break;
                }
                // Accept tiny improvement near optimum if Armijo floor hit numerical noise
                if fnv.is_finite()
                    && gnv.iter().all(|v| v.is_finite())
                    && fnv > f
                    && alpha < 1e-3
                {
                    f_new = fnv;
                    g_new = gnv;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            // Try steepest ascent once before giving up
            let d_sa: Vec<f64> = g.clone();
            let g_sa_norm = d_sa.iter().map(|v| v * v).sum::<f64>().sqrt();
            if g_sa_norm > 0.0 {
                let mut a2 = (1.0 / g_sa_norm).min(1.0);
                for _ in 0..30 {
                    for i in 0..p {
                        x_new[i] = x[i] + a2 * d_sa[i];
                    }
                    if let Some((fnv, gnv)) = eval_fg(&x_new) {
                        if fnv.is_finite() && gnv.iter().all(|v| v.is_finite()) && fnv > f {
                            f_new = fnv;
                            g_new = gnv;
                            accepted = true;
                            for (i, row) in h_inv.iter_mut().enumerate() {
                                row.fill(0.0);
                                row[i] = 1.0;
                            }
                            break;
                        }
                    }
                    a2 *= 0.5;
                }
            }
            if !accepted {
                converged = g_norm < 1e-3;
                break;
            }
        }
        let s: Vec<f64> = (0..p).map(|i| x_new[i] - x[i]).collect();
        // Minimize -f => y = -(g_new - g) = g - g_new
        let y: Vec<f64> = (0..p).map(|i| g[i] - g_new[i]).collect();
        let sy: f64 = s.iter().zip(&y).map(|(&si, &yi)| si * yi).sum();
        let s_norm = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let df = (f_new - f).abs();
        let g_new_norm = g_new.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        x = x_new;
        f = f_new;
        g = g_new;
        if iter >= 2 && (df <= ll_tol * (1.0 + f.abs()) && s_norm <= 1e-7 * (1.0 + x.iter().map(|v| v.abs()).fold(0.0_f64, f64::max))) {
            converged = true;
            break;
        }
        if g_new_norm < grad_tol {
            converged = true;
            break;
        }
        // Standard BFGS update on H_inv
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0; p];
            for i in 0..p {
                let mut sum = 0.0;
                for j in 0..p {
                    sum += h_inv[i][j] * y[j];
                }
                hy[i] = sum;
            }
            let yhy: f64 = y.iter().zip(&hy).map(|(&yi, &hyi)| yi * hyi).sum();
            let c_ss = rho * (1.0 + rho * yhy);
            for i in 0..p {
                for j in 0..p {
                    h_inv[i][j] = h_inv[i][j] + c_ss * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
    }
    (x, f, g, iters, converged)
}

/// BFGS maximizer with scalar-only Armijo backtracking line search.
/// Evaluates `eval_g` only once per accepted iterate (not on rejected line-search steps).
/// Returns `(x_opt, f_opt, grad_opt, n_iters, converged)`.
pub fn maximize_bfgs_sep<F, G, L>(
    x0: &[f64],
    mut eval_f: F,
    mut eval_g: G,
    max_iter: usize,
    grad_tol: f64,
    ll_tol: f64,
    mut log_cb: L,
) -> (Vec<f64>, f64, Vec<f64>, usize, bool)
where
    F: FnMut(&[f64]) -> Option<f64>,
    G: FnMut(&[f64]) -> Option<Vec<f64>>,
    L: FnMut(usize, f64),
{
    let p = x0.len();
    let mut x = x0.to_vec();
    let mut f = match eval_f(&x) {
        Some(v) if v.is_finite() => v,
        _ => return (x, f64::NEG_INFINITY, vec![0.0; p], 0, false),
    };
    let mut g = match eval_g(&x) {
        Some(gv) if gv.iter().all(|v| v.is_finite()) => gv,
        _ => return (x, f, vec![0.0; p], 0, false),
    };
    log_cb(0, f);
    if p == 0 {
        return (x, f, g, 0, true);
    }
    let mut h_inv = vec![vec![0.0; p]; p];
    for (i, row) in h_inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let mut converged = false;
    let mut iters = 0usize;
    for iter in 0..max_iter {
        iters = iter;
        let g_norm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if g_norm < grad_tol {
            converged = true;
            break;
        }
        let mut d = vec![0.0; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += h_inv[i][j] * g[j];
            }
            d[i] = s;
        }
        let mut gtd: f64 = g.iter().zip(&d).map(|(&gi, &di)| gi * di).sum();
        if !gtd.is_finite() || gtd <= 0.0 {
            for (i, row) in h_inv.iter_mut().enumerate() {
                row.fill(0.0);
                row[i] = 1.0;
            }
            d = g.clone();
            gtd = g.iter().map(|&gi| gi * gi).sum();
            if gtd <= 0.0 {
                converged = true;
                break;
            }
        }
        let d_max = d.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let mut alpha = if d_max > 10.0 { 10.0 / d_max } else { 1.0 };
        let c1 = 1e-4;
        let mut accepted = false;
        let mut x_new = x.clone();
        let mut f_new = f;
        for _ in 0..40 {
            for i in 0..p {
                x_new[i] = x[i] + alpha * d[i];
            }
            if let Some(fnv) = eval_f(&x_new) {
                if fnv.is_finite() && fnv >= f + c1 * alpha * gtd {
                    f_new = fnv;
                    accepted = true;
                    break;
                }
                if fnv.is_finite() && fnv > f && alpha < 1e-3 {
                    f_new = fnv;
                    accepted = true;
                    break;
                }
            }
            alpha *= 0.5;
        }
        if !accepted {
            let g_sa_norm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
            if g_sa_norm > 0.0 {
                let mut a2 = (1.0 / g_sa_norm).min(1.0);
                for _ in 0..30 {
                    for i in 0..p {
                        x_new[i] = x[i] + a2 * g[i];
                    }
                    if let Some(fnv) = eval_f(&x_new) {
                        if fnv.is_finite() && fnv > f {
                            f_new = fnv;
                            accepted = true;
                            for (i, row) in h_inv.iter_mut().enumerate() {
                                row.fill(0.0);
                                row[i] = 1.0;
                            }
                            break;
                        }
                    }
                    a2 *= 0.5;
                }
            }
            if !accepted {
                converged = g_norm < 1e-3;
                break;
            }
        }
        let g_new = match eval_g(&x_new) {
            Some(gv) if gv.iter().all(|v| v.is_finite()) => gv,
            _ => {
                converged = g_norm < 1e-3;
                break;
            }
        };
        let s: Vec<f64> = (0..p).map(|i| x_new[i] - x[i]).collect();
        let y: Vec<f64> = (0..p).map(|i| g[i] - g_new[i]).collect();
        let sy: f64 = s.iter().zip(&y).map(|(&si, &yi)| si * yi).sum();
        let s_norm = s.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let df = (f_new - f).abs();
        let g_new_norm = g_new.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        x = x_new;
        f = f_new;
        g = g_new;
        log_cb(iter + 1, f);
        if iter >= 2
            && df <= ll_tol * (1.0 + f.abs())
            && s_norm <= 1e-7 * (1.0 + x.iter().map(|v| v.abs()).fold(0.0_f64, f64::max))
        {
            converged = true;
            break;
        }
        if g_new_norm < grad_tol {
            converged = true;
            break;
        }
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            let mut hy = vec![0.0; p];
            for i in 0..p {
                let mut sum = 0.0;
                for j in 0..p {
                    sum += h_inv[i][j] * y[j];
                }
                hy[i] = sum;
            }
            let yhy: f64 = y.iter().zip(&hy).map(|(&yi, &hyi)| yi * hyi).sum();
            let c_ss = rho * (1.0 + rho * yhy);
            for i in 0..p {
                for j in 0..p {
                    h_inv[i][j] =
                        h_inv[i][j] + c_ss * s[i] * s[j] - rho * (hy[i] * s[j] + s[i] * hy[j]);
                }
            }
        }
    }
    (x, f, g, iters, converged)
}

/// Diagonal of the negative Hessian (`-d^2 f / d x_j^2`) via central 2nd-order differences (`1 + 2d` evals).
pub fn diag_neg_hessian_from_obj<F>(x: &[f64], mut eval_f: F, rel_step: f64) -> Vec<f64>
where
    F: FnMut(&[f64]) -> Option<f64>,
{
    let p = x.len();
    let mut diag = vec![0.0; p];
    let Some(f0) = eval_f(x) else {
        return diag;
    };
    let mut xp = x.to_vec();
    for j in 0..p {
        let h = rel_step * (1.0 + x[j].abs());
        xp[j] = x[j] + h;
        let fp = eval_f(&xp);
        xp[j] = x[j] - h;
        let fm = eval_f(&xp);
        xp[j] = x[j];
        if let (Some(fpv), Some(fmv)) = (fp, fm) {
            if fpv.is_finite() && fmv.is_finite() {
                diag[j] = -(fpv - 2.0 * f0 + fmv) / (h * h);
            }
        }
    }
    diag
}

/// Symmetric negative Hessian (`-d^2 f / d x_i d x_j`) via direct 2nd-order finite differences
/// (`1 + 2d + 2d(d-1)` evals instead of `4d^2` nested gradient calls).
pub fn neg_hessian_from_obj<F>(x: &[f64], mut eval_f: F, rel_step: f64) -> Vec<Vec<f64>>
where
    F: FnMut(&[f64]) -> Option<f64>,
{
    let p = x.len();
    let mut info = vec![vec![0.0; p]; p];
    let Some(f0) = eval_f(x) else {
        return info;
    };
    let hs: Vec<f64> = x.iter().map(|&xj| rel_step * (1.0 + xj.abs())).collect();
    let mut xp = x.to_vec();
    for j in 0..p {
        let h = hs[j];
        xp[j] = x[j] + h;
        let fp = eval_f(&xp);
        xp[j] = x[j] - h;
        let fm = eval_f(&xp);
        xp[j] = x[j];
        if let (Some(fpv), Some(fmv)) = (fp, fm) {
            if fpv.is_finite() && fmv.is_finite() {
                info[j][j] = -(fpv - 2.0 * f0 + fmv) / (h * h);
            }
        }
    }
    for i in 0..p {
        let hi = hs[i];
        for j in (i + 1)..p {
            let hj = hs[j];
            xp[i] = x[i] + hi;
            xp[j] = x[j] + hj;
            let fpp = eval_f(&xp);
            xp[j] = x[j] - hj;
            let fpm = eval_f(&xp);
            xp[i] = x[i] - hi;
            xp[j] = x[j] + hj;
            let fmp = eval_f(&xp);
            xp[j] = x[j] - hj;
            let fmm = eval_f(&xp);
            xp[i] = x[i];
            xp[j] = x[j];
            if let (Some(vpp), Some(vpm), Some(vmp), Some(vmm)) = (fpp, fpm, fmp, fmm) {
                if vpp.is_finite() && vpm.is_finite() && vmp.is_finite() && vmm.is_finite() {
                    let val = -(vpp - vpm - vmp + vmm) / (4.0 * hi * hj);
                    info[i][j] = val;
                    info[j][i] = val;
                }
            }
        }
    }
    info
}

/// Fast Acklam rational approximation for standard normal quantile (`|err| <= 1.15e-9`)
/// without Halley/`normal_cdf` refinement, for use inside GHK simulation loops.
#[inline]
fn ghk_normal_inv_cdf(p: f64) -> f64 {
    let p = p.clamp(1e-15, 1.0 - 1e-15);
    #[allow(clippy::excessive_precision)]
    const A: [f64; 6] = [
        -3.969683028665376e1,
        2.209460984245205e2,
        -2.759285104469687e2,
        1.383577518672690e2,
        -3.066479806614716e1,
        2.506628277459239e0,
    ];
    const B: [f64; 5] = [
        -5.447609879822406e1,
        1.615858368580409e2,
        -1.556989798598866e2,
        6.680131188771972e1,
        -1.328068155288572e1,
    ];
    const C: [f64; 6] = [
        -7.784894002430293e-3,
        -3.223964580411365e-1,
        -2.400758277161838e0,
        -2.549732539343734e0,
        4.374664141464968e0,
        2.938163982698783e0,
    ];
    const D: [f64; 4] = [
        7.784695709041462e-3,
        3.224671290700398e-1,
        2.445134137142996e0,
        3.754408661907416e0,
    ];
    const P_LOW: f64 = 0.02425;
    const P_HIGH: f64 = 1.0 - P_LOW;
    if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= P_HIGH {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

/// Central finite-difference negative Hessian (`-d^2 ll / d theta^2`) from gradient.
/// Falls back to one-sided forward/backward differences if one side hits an invalid region.
pub fn neg_hessian_from_grad<G>(x: &[f64], mut eval_g: G, rel_step: f64) -> Vec<Vec<f64>>
where
    G: FnMut(&[f64]) -> Option<Vec<f64>>,
{
    let p = x.len();
    let mut info = vec![vec![0.0; p]; p];
    let g0 = eval_g(x);
    let mut xp = x.to_vec();
    for j in 0..p {
        let h = rel_step * (1.0 + x[j].abs());
        xp[j] = x[j] + h;
        let gp = eval_g(&xp);
        xp[j] = x[j] - h;
        let gm = eval_g(&xp);
        xp[j] = x[j];
        match (gp, gm) {
            (Some(gpv), Some(gmv)) => {
                for i in 0..p {
                    info[i][j] = -(gpv[i] - gmv[i]) / (2.0 * h);
                }
            }
            (Some(gpv), None) => {
                if let Some(ref g0v) = g0 {
                    for i in 0..p {
                        info[i][j] = -(gpv[i] - g0v[i]) / h;
                    }
                }
            }
            (None, Some(gmv)) => {
                if let Some(ref g0v) = g0 {
                    for i in 0..p {
                        info[i][j] = -(g0v[i] - gmv[i]) / h;
                    }
                }
            }
            (None, None) => {}
        }
    }
    sym_avg(&info)
}

/// Central finite-difference gradient from scalar objective.
pub fn grad_from_obj<F>(x: &[f64], mut eval_f: F, rel_step: f64) -> Option<Vec<f64>>
where
    F: FnMut(&[f64]) -> Option<f64>,
{
    let p = x.len();
    let mut g = vec![0.0; p];
    let mut xp = x.to_vec();
    for j in 0..p {
        let h = rel_step * (1.0 + x[j].abs());
        xp[j] = x[j] + h;
        let fp = eval_f(&xp)?;
        xp[j] = x[j] - h;
        let fm = eval_f(&xp)?;
        xp[j] = x[j];
        if !fp.is_finite() || !fm.is_finite() {
            return None;
        }
        g[j] = (fp - fm) / (2.0 * h);
    }
    Some(g)
}

/// Parallel central finite-difference gradient using up to `min(8, 2*p)` threads.
fn grad_from_obj_par<F>(x: &[f64], eval_f: &F, rel_step: f64) -> Option<Vec<f64>>
where
    F: Fn(&[f64]) -> Option<f64> + Sync,
{
    let p = x.len();
    if p == 0 {
        return Some(Vec::new());
    }
    let n_evals = 2 * p;
    let n_threads = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .min(8)
        .min(n_evals);
    if n_threads <= 1 {
        return grad_from_obj(x, |v| eval_f(v), rel_step);
    }
    let chunk = n_evals.div_ceil(n_threads);
    let vals: Vec<Option<f64>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for t in 0..n_threads {
            let st = t * chunk;
            if st >= n_evals {
                break;
            }
            let en = (st + chunk).min(n_evals);
            handles.push(s.spawn(move || {
                let mut xp = x.to_vec();
                let mut out = Vec::with_capacity(en - st);
                for idx in st..en {
                    let j = idx / 2;
                    let h = rel_step * (1.0 + x[j].abs());
                    xp[j] = if idx % 2 == 0 { x[j] + h } else { x[j] - h };
                    let fv = eval_f(&xp);
                    xp[j] = x[j];
                    out.push(fv);
                }
                out
            }));
        }
        let mut all = Vec::with_capacity(n_evals);
        for h in handles {
            all.extend(h.join().unwrap_or_default());
        }
        all
    });
    if vals.len() != n_evals {
        return None;
    }
    let mut g = vec![0.0; p];
    for j in 0..p {
        let fp = vals[2 * j]?;
        let fm = vals[2 * j + 1]?;
        if !fp.is_finite() || !fm.is_finite() {
            return None;
        }
        let h = rel_step * (1.0 + x[j].abs());
        g[j] = (fp - fm) / (2.0 * h);
    }
    Some(g)
}

/// Shared Huber/White sandwich variance estimator supporting `fweight` replication scaling.
/// `unit_scores` must already include each unit's weight (`w_i * g_i`).
fn compute_robust_vcov(
    bread: &[Vec<f64>],
    unit_scores: &[Vec<f64>],
    unit_keys: &[String],
    unit_weights: &[f64],
    vce: &VceMode,
    is_fweight: bool,
) -> (Vec<Vec<f64>>, Option<usize>) {
    let d = bread.len();
    match vce {
        VceMode::Robust => {
            let mut meat = vec![vec![0.0; d]; d];
            let g_cnt: usize = if is_fweight {
                let mut tot = 0usize;
                for (sc, &w) in unit_scores.iter().zip(unit_weights.iter()) {
                    if w > 0.0 {
                        let inv_w = 1.0 / w;
                        for i in 0..d {
                            for j in 0..d {
                                meat[i][j] += inv_w * sc[i] * sc[j];
                            }
                        }
                        tot += w.round() as usize;
                    }
                }
                tot
            } else {
                for sc in unit_scores {
                    for i in 0..d {
                        for j in 0..d {
                            meat[i][j] += sc[i] * sc[j];
                        }
                    }
                }
                unit_scores.len()
            };
            let scale = if g_cnt > 1 {
                (g_cnt as f64) / ((g_cnt - 1) as f64)
            } else {
                1.0
            };
            (sandwich_matrix(bread, &meat, scale), None)
        }
        VceMode::Cluster(_) => {
            let mut by_clust: HashMap<String, Vec<f64>> = HashMap::new();
            for (key, sc) in unit_keys.iter().zip(unit_scores.iter()) {
                let entry = by_clust.entry(key.clone()).or_insert_with(|| vec![0.0; d]);
                for i in 0..d {
                    entry[i] += sc[i];
                }
            }
            let g_cnt = by_clust.len();
            let scale = if g_cnt > 1 {
                (g_cnt as f64) / ((g_cnt - 1) as f64)
            } else {
                1.0
            };
            let mut meat = vec![vec![0.0; d]; d];
            for sc in by_clust.values() {
                for i in 0..d {
                    for j in 0..d {
                        meat[i][j] += sc[i] * sc[j];
                    }
                }
            }
            (sandwich_matrix(bread, &meat, scale), Some(g_cnt))
        }
        _ => (bread.to_vec(), None),
    }
}

/// Compute Wald chi2 test of all non-constant, non-covariance parameters.
pub fn compute_model_wald(
    theta: &[f64],
    vcov: &[Vec<f64>],
    test_indices: &[usize],
) -> (f64, usize, f64) {
    let k = test_indices.len();
    if k == 0 {
        return (0.0, 0, f64::NAN);
    }
    let mut b_sub = vec![0.0; k];
    let mut v_sub = vec![vec![0.0; k]; k];
    for (i, &ri) in test_indices.iter().enumerate() {
        b_sub[i] = theta[ri];
        for (j, &cj) in test_indices.iter().enumerate() {
            v_sub[i][j] = vcov[ri][cj];
        }
    }
    let (evals, evecs) = jacobi_eigen_symmetric(&v_sub);
    let max_ev = evals.iter().copied().fold(0.0_f64, f64::max);
    let tol = (max_ev * 1e-11).max(1e-15);
    let mut chi2 = 0.0;
    let mut df = 0usize;
    for (m, &ev) in evals.iter().enumerate() {
        if ev > tol {
            let mut dot = 0.0;
            for i in 0..k {
                dot += evecs[i][m] * b_sub[i];
            }
            chi2 += dot * dot / ev;
            df += 1;
        }
    }
    let p = if df > 0 { chi2_sf(chi2, df as f64) } else { f64::NAN };
    (chi2, df, p)
}

/// Log-sum-exp utility for numerical stability.
pub fn log_sum_exp(vals: &[f64]) -> f64 {
    let max_v = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !max_v.is_finite() {
        return max_v;
    }
    let sum: f64 = vals.iter().map(|&v| (v - max_v).exp()).sum();
    max_v + sum.ln()
}

// ---------------------------------------------------------------------------
// Data Case Grouping for Choice Models
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct ChoiceCase {
    pub case_key: String,
    pub rows: Vec<usize>,
    pub alt_indices: Vec<usize>, // mapped into `alts`
    pub chosen_pos: Option<usize>,
    pub x_ind: Vec<Vec<f64>>,    // [n_alts_i][k_ind]
    pub x_rand: Vec<Vec<f64>>,   // [n_alts_i][k_rand]
    pub z_case: Vec<f64>,        // [k_case]
    pub offsets: Vec<f64>,       // [n_alts_i]
    pub weight: f64,
    pub cluster_key: Option<String>,
    pub panel_key: Option<String>,
}

/// Build the parameter vector layout for alternative-specific + case-specific (+ const).
pub fn build_logit_param_layout(
    altvar_name: &str,
    ind_names: &[String],
    alts: &[AltLevel],
    base_idx: usize,
    case_names: &[String],
    noconstant: bool,
) -> (Vec<String>, Vec<String>, Vec<String>) {
    let mut eqs = Vec::new();
    let mut names = Vec::new();
    let mut fulls = Vec::new();
    for nm in ind_names {
        eqs.push(altvar_name.to_string());
        names.push(nm.clone());
        fulls.push(format!("{altvar_name}:{nm}"));
    }
    for (j, alt) in alts.iter().enumerate() {
        if j == base_idx {
            continue;
        }
        for nm in case_names {
            eqs.push(alt.eq_name.clone());
            names.push(nm.clone());
            fulls.push(format!("{}:{nm}", alt.eq_name));
        }
        if !noconstant {
            eqs.push(alt.eq_name.clone());
            names.push("_cons".to_string());
            fulls.push(format!("{}:_cons", alt.eq_name));
        }
    }
    (eqs, names, fulls)
}

/// Evaluate the linear utility for one row of a case given parameter slices.
#[inline]
pub fn case_alt_eta(
    x_ind_row: &[f64],
    z_case: &[f64],
    alt_idx: usize,
    base_idx: usize,
    offset: f64,
    theta: &[f64],
    k_ind: usize,
    k_case: usize,
    noconstant: bool,
) -> f64 {
    let mut eta = offset;
    for j in 0..k_ind {
        eta += x_ind_row[j] * theta[j];
    }
    if alt_idx != base_idx {
        let eq_pos = if alt_idx < base_idx {
            alt_idx
        } else {
            alt_idx - 1
        };
        let stride = k_case + if noconstant { 0 } else { 1 };
        let start = k_ind + eq_pos * stride;
        for j in 0..k_case {
            eta += z_case[j] * theta[start + j];
        }
        if !noconstant {
            eta += theta[start + k_case];
        }
    }
    eta
}

// ---------------------------------------------------------------------------
// 1. cmclogit — Conditional logit (McFadden's) choice model
// ---------------------------------------------------------------------------

/// Evaluate log-likelihood, gradient, and optionally Hessian & per-case scores for `cmclogit`.
pub fn eval_cmclogit(
    cases: &[ChoiceCase],
    theta: &[f64],
    k_ind: usize,
    k_case: usize,
    base_idx: usize,
    noconstant: bool,
    need_hess: bool,
    scores_out: Option<&mut Vec<Vec<f64>>>,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let p = theta.len();
    let stride = k_case + if noconstant { 0 } else { 1 };
    let mut ll = 0.0;
    let mut grad = vec![0.0; p];
    let mut neg_hess = if need_hess {
        vec![vec![0.0; p]; p]
    } else {
        Vec::new()
    };
    let mut scores_buf = scores_out;
    if let Some(ref mut sb) = scores_buf {
        sb.clear();
        sb.reserve(cases.len());
    }

    let mut etas = Vec::new();
    let mut probs = Vec::new();
    let mut x_bar_ind = vec![0.0; k_ind];
    let mut p_by_eq: Vec<(usize, f64)> = Vec::new();

    for c in cases {
        let Some(chosen) = c.chosen_pos else {
            continue;
        };
        let m = c.alt_indices.len();
        let w = c.weight;
        etas.clear();
        etas.reserve(m);
        for a in 0..m {
            etas.push(case_alt_eta(
                &c.x_ind[a],
                &c.z_case,
                c.alt_indices[a],
                base_idx,
                c.offsets[a],
                theta,
                k_ind,
                k_case,
                noconstant,
            ));
        }
        let lse = log_sum_exp(&etas);
        ll += w * (etas[chosen] - lse);
        probs.clear();
        probs.extend(etas.iter().map(|&e| (e - lse).exp()));

        let mut g_i = if scores_buf.is_some() {
            vec![0.0; p]
        } else {
            Vec::new()
        };

        // Alternative-specific variables gradient
        for j in 0..k_ind {
            let mut xb = 0.0;
            for a in 0..m {
                xb += probs[a] * c.x_ind[a][j];
            }
            x_bar_ind[j] = xb;
            let dj = c.x_ind[chosen][j] - xb;
            grad[j] += w * dj;
            if let Some(ref _sb) = scores_buf {
                g_i[j] = w * dj;
            }
        }

        // Case-specific & constant gradient
        if stride > 0 {
            p_by_eq.clear();
            for a in 0..m {
                let aidx = c.alt_indices[a];
                if aidx == base_idx {
                    continue;
                }
                let eq_pos = if aidx < base_idx { aidx } else { aidx - 1 };
                let y_a = if a == chosen { 1.0 } else { 0.0 };
                let diff = y_a - probs[a];
                let start = k_ind + eq_pos * stride;
                for j in 0..k_case {
                    let v = w * diff * c.z_case[j];
                    grad[start + j] += v;
                    if scores_buf.is_some() {
                        g_i[start + j] += v;
                    }
                }
                if !noconstant {
                    let v = w * diff;
                    grad[start + k_case] += v;
                    if scores_buf.is_some() {
                        g_i[start + k_case] += v;
                    }
                }
                p_by_eq.push((eq_pos, probs[a]));
            }
        }

        if let Some(ref mut sb) = scores_buf {
            sb.push(g_i);
        }

        if need_hess {
            // ind-ind block: sum_a p_a (x_a - xbar)(x_a - xbar)'
            for a in 0..m {
                let wp = w * probs[a];
                for j1 in 0..k_ind {
                    let d1 = c.x_ind[a][j1] - x_bar_ind[j1];
                    for j2 in j1..k_ind {
                        let d2 = c.x_ind[a][j2] - x_bar_ind[j2];
                        neg_hess[j1][j2] += wp * d1 * d2;
                    }
                }
            }
            // ind-case block: for each non-base alt a in case, wp_a (x_a - xbar) z'
            if stride > 0 {
                for a in 0..m {
                    let aidx = c.alt_indices[a];
                    if aidx == base_idx {
                        continue;
                    }
                    let eq_pos = if aidx < base_idx { aidx } else { aidx - 1 };
                    let start = k_ind + eq_pos * stride;
                    let wp = w * probs[a];
                    for j1 in 0..k_ind {
                        let d1 = wp * (c.x_ind[a][j1] - x_bar_ind[j1]);
                        for j2 in 0..k_case {
                            neg_hess[j1][start + j2] += d1 * c.z_case[j2];
                        }
                        if !noconstant {
                            neg_hess[j1][start + k_case] += d1;
                        }
                    }
                }
                // case-case block: (delta_{ab} p_a - p_a p_b) z z'
                for i1 in 0..p_by_eq.len() {
                    let (eq1, p1) = p_by_eq[i1];
                    let s1 = k_ind + eq1 * stride;
                    for i2 in i1..p_by_eq.len() {
                        let (eq2, p2) = p_by_eq[i2];
                        let s2 = k_ind + eq2 * stride;
                        let coeff = w * if i1 == i2 { p1 * (1.0 - p1) } else { -p1 * p2 };
                        for j1 in 0..k_case {
                            let cz1 = coeff * c.z_case[j1];
                            let j2_start = if i1 == i2 { j1 } else { 0 };
                            for j2 in j2_start..k_case {
                                neg_hess[s1 + j1][s2 + j2] += cz1 * c.z_case[j2];
                            }
                            if !noconstant {
                                neg_hess[s1 + j1][s2 + k_case] += cz1;
                            }
                        }
                        if !noconstant {
                            for j2 in 0..k_case {
                                if i1 != i2 {
                                    neg_hess[s1 + k_case][s2 + j2] += coeff * c.z_case[j2];
                                }
                            }
                            neg_hess[s1 + k_case][s2 + k_case] += coeff;
                        }
                    }
                }
            }
        }
    }

    if need_hess {
        for i in 0..p {
            for j in (i + 1)..p {
                neg_hess[j][i] = neg_hess[i][j];
            }
        }
    }
    (ll, grad, neg_hess)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_cmclogit(
    cases: &[ChoiceCase],
    k_ind: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    noconstant: bool,
    vce: &VceMode,
    is_fweight: bool,
    constraints_c: &[Vec<f64>],
    constraints_r: &[f64],
    log_cb: &mut dyn FnMut(usize, f64),
) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, usize, bool, Option<usize>), String> {
    let n_eq = n_alts.saturating_sub(1);
    let stride = k_case + if noconstant { 0 } else { 1 };
    let p = k_ind + n_eq * stride;
    let basis = ConstraintBasis::from_constraints(p, constraints_c, constraints_r)?;
    let d = basis.d;

    let mut z = vec![0.0; d];
    let mut converged = false;
    let mut iter_count = 0usize;
    let mut ll: f64;

    // Exact Newton-Raphson with backtracking step-halving (quadratic convergence)
    for iter in 0..100 {
        iter_count = iter;
        let theta = basis.to_theta(&z);
        let (cur_ll, g_t, nh_t) =
            eval_cmclogit(cases, &theta, k_ind, k_case, base_idx, noconstant, true, None);
        ll = cur_ll;
        log_cb(iter, ll);
        if d == 0 {
            converged = true;
            break;
        }
        let g_z = basis.grad_to_z(&g_t);
        let g_norm = g_z.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        let nh_z = {
            let th = mat_mul(&nh_t, &basis.t_mat);
            sym_avg(&mat_mul(&mat_transpose(&basis.t_mat), &th))
        };
        if g_norm < 1e-9 {
            converged = true;
            break;
        }
        let inv_h = invert_sym_safe(&nh_z);
        let mut step_z = vec![0.0; d];
        for i in 0..d {
            let mut s = 0.0;
            for j in 0..d {
                s += inv_h[i][j] * g_z[j];
            }
            step_z[i] = s;
        }
        let gtd: f64 = g_z.iter().zip(&step_z).map(|(&a, &b)| a * b).sum();
        if !gtd.is_finite() || gtd <= 0.0 {
            // Regularized diagonal step
            for i in 0..d {
                step_z[i] = g_z[i] / (nh_z[i][i].abs() + 1e-4);
            }
        }
        let mut alpha = 1.0;
        let mut moved = false;
        let mut z_try = z.clone();
        for _ in 0..35 {
            for i in 0..d {
                z_try[i] = z[i] + alpha * step_z[i];
            }
            let th_try = basis.to_theta(&z_try);
            let (ll_try, _, _) =
                eval_cmclogit(cases, &th_try, k_ind, k_case, base_idx, noconstant, false, None);
            if ll_try.is_finite() && ll_try >= cur_ll - 1e-12 {
                let s_max = step_z.iter().map(|v| (alpha * v).abs()).fold(0.0_f64, f64::max);
                z = z_try;
                ll = ll_try;
                moved = true;
                if (ll_try - cur_ll).abs() < 1e-12 && s_max < 1e-7 {
                    converged = true;
                    iter_count = iter + 1;
                    log_cb(iter_count, ll);
                }
                break;
            }
            alpha *= 0.5;
        }
        if converged {
            break;
        }
        if !moved {
            converged = g_norm < 1e-4;
            break;
        }
    }

    let theta = basis.to_theta(&z);
    let mut scores = Vec::new();
    let (final_ll, _, nh_t) = eval_cmclogit(
        cases,
        &theta,
        k_ind,
        k_case,
        base_idx,
        noconstant,
        true,
        if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
            Some(&mut scores)
        } else {
            None
        },
    );
    let nh_z = {
        let th = mat_mul(&nh_t, &basis.t_mat);
        sym_avg(&mat_mul(&mat_transpose(&basis.t_mat), &th))
    };
    let bread_z = invert_sym_safe(&nh_z);

    let (vcov_z, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
        let unit_scores: Vec<Vec<f64>> = scores.iter().map(|sc| basis.grad_to_z(sc)).collect();
        let active_cases: Vec<&ChoiceCase> = cases.iter().filter(|c| c.chosen_pos.is_some()).collect();
        let unit_keys: Vec<String> = active_cases
            .iter()
            .map(|c| c.cluster_key.clone().unwrap_or_else(|| c.case_key.clone()))
            .collect();
        let unit_weights: Vec<f64> = active_cases.iter().map(|c| c.weight).collect();
        compute_robust_vcov(&bread_z, &unit_scores, &unit_keys, &unit_weights, vce, is_fweight)
    } else {
        (bread_z, None)
    };

    let vcov = basis.vcov_to_theta(&vcov_z);
    Ok((theta, vcov, final_ll, iter_count, converged, n_clust))
}

// ---------------------------------------------------------------------------
// 2. cmrologit — Rank-ordered logit (Beggs-Cardell-Hausman / Allison-Christakis)
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct RoCase {
    pub case_key: String,
    /// Rows sorted best-to-worst (ties grouped into contiguous blocks).
    pub blocks: Vec<Vec<usize>>, // indices into `x`
    pub unranked: Vec<usize>,    // indices into `x` (incomplete preferences at bottom)
    pub x: Vec<Vec<f64>>,        // [n_alts_i][k]
    pub offsets: Vec<f64>,       // [n_alts_i]
    pub weight: f64,
    pub cluster_key: Option<String>,
}

/// Exact marginal log-likelihood of one tied block `D` (of size `m`) with remaining
/// risk set hazard sum `s0 = sum_{j in R \ D} exp(eta_j)`:
///   L_D = sum_{pi in S_m} prod_{r=1..m} exp(eta_{pi(r)}) / (s0 + sum_{u >= r} exp(eta_{pi(u)}))
/// Computed by exact subset DP in O(m * 2^m) (exact to machine precision for m <= 14).
/// Note that the numerator `prod_{d in D} exp(eta_d)` factors out cleanly:
///   ln L_D = sum_{d in D} eta_d + ln( dp[(1 << m) - 1] )
/// where `dp[mask] = (1 / (s0 + sum_{j in mask} e_j)) * sum_{j in mask} dp[mask ^ (1 << j)]`,
/// with `dp[0] = 1`.
fn exact_marginal_block_ll(eta_d: &[f64], s0: f64) -> f64 {
    let m = eta_d.len();
    if m == 1 {
        let e = eta_d[0].exp();
        return eta_d[0] - (s0 + e).ln();
    }
    let max_e = eta_d.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let scale = max_e.max(if s0 > 0.0 { s0.ln() } else { f64::NEG_INFINITY });
    let s0_s = if s0 > 0.0 { s0 * (-scale).exp() } else { 0.0 };
    let e_s: Vec<f64> = eta_d.iter().map(|&v| (v - scale).exp()).collect();
    if m <= 14 {
        let size = 1usize << m;
        let mut dp = vec![0.0_f64; size];
        let mut wsum = vec![0.0_f64; size];
        dp[0] = 1.0;
        wsum[0] = s0_s;
        #[allow(clippy::manual_isolate_lowest_one)]
        for mask in 1..size {
            let lsb = mask & mask.wrapping_neg();
            let bit = lsb.trailing_zeros() as usize;
            let prev_w = wsum[mask ^ lsb] + e_s[bit];
            wsum[mask] = prev_w;
            let mut acc = 0.0;
            let mut rem = mask;
            while rem != 0 {
                let b = rem & rem.wrapping_neg();
                acc += dp[mask ^ b];
                rem ^= b;
            }
            dp[mask] = acc / prev_w;
        }
        let sum_eta: f64 = eta_d.iter().sum();
        sum_eta - (m as f64) * scale + dp[size - 1].ln()
    } else {
        // Fallback: Gauss-Laguerre integral representation for very large tie blocks
        // L_D = int_0^inf exp(-s0 * t) prod_{j in D} (1 - exp(-e_j * t)) dt
        // Use Efron approximation as safe fallback for m > 14
        let sum_eta: f64 = eta_d.iter().sum();
        let sd: f64 = e_s.iter().sum();
        let tot = s0_s + sd;
        let mut ll = sum_eta - (m as f64) * scale;
        for r in 0..m {
            let frac = (r as f64) / (m as f64);
            ll -= (tot - frac * sd).ln();
        }
        ll
    }
}

pub fn eval_cmrologit(
    cases: &[RoCase],
    beta: &[f64],
    ties: &str,
    need_hess: bool,
    scores_out: Option<&mut Vec<Vec<f64>>>,
) -> (f64, Vec<f64>, Vec<Vec<f64>>) {
    let p = beta.len();
    let has_big_exactm = ties == "exactm" && cases.iter().any(|c| c.blocks.iter().any(|b| b.len() > 1));
    if has_big_exactm {
        // Exact DP likelihood + central-difference gradient & Hessian
        let ll_fn = |b: &[f64]| -> f64 {
            let mut ll = 0.0;
            for c in cases {
                let m = c.x.len();
                let mut eta = vec![0.0; m];
                for i in 0..m {
                    let mut s = c.offsets.get(i).copied().unwrap_or(0.0);
                    for j in 0..p {
                        s += c.x[i][j] * b[j];
                    }
                    eta[i] = s;
                }
                // Accumulate hazard sum starting from unranked items
                let mut s_rem: f64 = c.unranked.iter().map(|&idx| eta[idx].exp()).sum();
                for block in c.blocks.iter().rev() {
                    let eta_d: Vec<f64> = block.iter().map(|&idx| eta[idx]).collect();
                    ll += c.weight * exact_marginal_block_ll(&eta_d, s_rem);
                    for &ed in &eta_d {
                        s_rem += ed.exp();
                    }
                }
            }
            ll
        };
        let ll = ll_fn(beta);
        let grad = grad_from_obj(beta, |b| Some(ll_fn(b)), 1e-6).unwrap_or_else(|| vec![0.0; p]);
        let nh = if need_hess {
            neg_hessian_from_grad(beta, |b| grad_from_obj(b, |bb| Some(ll_fn(bb)), 1e-6), 1e-5)
        } else {
            Vec::new()
        };
        if let Some(sb) = scores_out {
            sb.clear();
            for c in cases {
                let ci_ll = |b: &[f64]| -> f64 {
                    let m = c.x.len();
                    let mut eta = vec![0.0; m];
                    for i in 0..m {
                        let mut s = c.offsets.get(i).copied().unwrap_or(0.0);
                        for j in 0..p {
                            s += c.x[i][j] * b[j];
                        }
                        eta[i] = s;
                    }
                    let mut s_rem: f64 = c.unranked.iter().map(|&idx| eta[idx].exp()).sum();
                    let mut cl = 0.0;
                    for block in c.blocks.iter().rev() {
                        let eta_d: Vec<f64> = block.iter().map(|&idx| eta[idx]).collect();
                        cl += c.weight * exact_marginal_block_ll(&eta_d, s_rem);
                        for &ed in &eta_d {
                            s_rem += ed.exp();
                        }
                    }
                    cl
                };
                let sc = grad_from_obj(beta, |b| Some(ci_ll(b)), 1e-6).unwrap_or_else(|| vec![0.0; p]);
                sb.push(sc);
            }
        }
        return (ll, grad, nh);
    }

    // Exact analytical likelihood, gradient, and negative Hessian for Breslow / Efron / untied exactm
    let mut ll = 0.0;
    let mut grad = vec![0.0; p];
    let mut nh = if need_hess {
        vec![vec![0.0; p]; p]
    } else {
        Vec::new()
    };
    let mut scores_buf = scores_out;
    if let Some(ref mut sb) = scores_buf {
        sb.clear();
        sb.reserve(cases.len());
    }

    let mut s1_rem = vec![0.0; p];
    let mut s2_rem = vec![vec![0.0; p]; p];
    let mut d1 = vec![0.0; p];
    let mut d2 = vec![vec![0.0; p]; p];

    for c in cases {
        let m = c.x.len();
        let w = c.weight;
        let mut eta = vec![0.0; m];
        let mut exp_eta = vec![0.0; m];
        for i in 0..m {
            let mut s = c.offsets.get(i).copied().unwrap_or(0.0);
            for j in 0..p {
                s += c.x[i][j] * beta[j];
            }
            eta[i] = s;
        }
        let max_e = eta.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        for i in 0..m {
            exp_eta[i] = (eta[i] - max_e).exp();
        }
        let mut g_i = if scores_buf.is_some() {
            vec![0.0; p]
        } else {
            Vec::new()
        };

        let mut s0_rem = 0.0;
        s1_rem.fill(0.0);
        if need_hess {
            for r in &mut s2_rem {
                r.fill(0.0);
            }
        }
        for &idx in &c.unranked {
            let e = exp_eta[idx];
            s0_rem += e;
            for j in 0..p {
                s1_rem[j] += e * c.x[idx][j];
            }
            if need_hess {
                for j1 in 0..p {
                    let ex1 = e * c.x[idx][j1];
                    for j2 in j1..p {
                        s2_rem[j1][j2] += ex1 * c.x[idx][j2];
                    }
                }
            }
        }

        for block in c.blocks.iter().rev() {
            let k_tie = block.len();
            let mut d0 = 0.0;
            d1.fill(0.0);
            if need_hess {
                for r in &mut d2 {
                    r.fill(0.0);
                }
            }
            for &idx in block {
                let e = exp_eta[idx];
                ll += w * (eta[idx] - max_e);
                d0 += e;
                for j in 0..p {
                    let xv = c.x[idx][j];
                    grad[j] += w * xv;
                    if scores_buf.is_some() {
                        g_i[j] += w * xv;
                    }
                    d1[j] += e * xv;
                }
                if need_hess {
                    for j1 in 0..p {
                        let ex1 = e * c.x[idx][j1];
                        for j2 in j1..p {
                            d2[j1][j2] += ex1 * c.x[idx][j2];
                        }
                    }
                }
            }
            let s0_full = s0_rem + d0;
            if ties == "breslow" || k_tie == 1 {
                ll -= w * (k_tie as f64) * s0_full.ln();
                let inv_s = 1.0 / s0_full;
                for j in 0..p {
                    let mean_j = (s1_rem[j] + d1[j]) * inv_s;
                    grad[j] -= w * (k_tie as f64) * mean_j;
                    if scores_buf.is_some() {
                        g_i[j] -= w * (k_tie as f64) * mean_j;
                    }
                }
                if need_hess {
                    for j1 in 0..p {
                        let m1 = (s1_rem[j1] + d1[j1]) * inv_s;
                        for j2 in j1..p {
                            let m2 = (s1_rem[j2] + d1[j2]) * inv_s;
                            let s2f = (s2_rem[j1][j2] + d2[j1][j2]) * inv_s;
                            nh[j1][j2] += w * (k_tie as f64) * (s2f - m1 * m2);
                        }
                    }
                }
            } else {
                // Efron approximation
                for r in 0..k_tie {
                    let frac = (r as f64) / (k_tie as f64);
                    let denom = s0_full - frac * d0;
                    let inv_d = 1.0 / denom;
                    ll -= w * denom.ln();
                    for j in 0..p {
                        let num = s1_rem[j] + (1.0 - frac) * d1[j];
                        let mean_j = num * inv_d;
                        grad[j] -= w * mean_j;
                        if scores_buf.is_some() {
                            g_i[j] -= w * mean_j;
                        }
                    }
                    if need_hess {
                        for j1 in 0..p {
                            let m1 = (s1_rem[j1] + (1.0 - frac) * d1[j1]) * inv_d;
                            for j2 in j1..p {
                                let m2 = (s1_rem[j2] + (1.0 - frac) * d1[j2]) * inv_d;
                                let s2f = (s2_rem[j1][j2] + (1.0 - frac) * d2[j1][j2]) * inv_d;
                                nh[j1][j2] += w * (s2f - m1 * m2);
                            }
                        }
                    }
                }
            }
            // Add current block to risk set for next better-ranked block
            s0_rem += d0;
            for j in 0..p {
                s1_rem[j] += d1[j];
            }
            if need_hess {
                for j1 in 0..p {
                    for j2 in j1..p {
                        s2_rem[j1][j2] += d2[j1][j2];
                    }
                }
            }
        }

        if let Some(ref mut sb) = scores_buf {
            sb.push(g_i);
        }
    }

    if need_hess {
        for i in 0..p {
            for j in (i + 1)..p {
                nh[j][i] = nh[i][j];
            }
        }
    }
    (ll, grad, nh)
}

pub fn fit_cmrologit(
    cases: &[RoCase],
    p: usize,
    ties: &str,
    vce: &VceMode,
    is_fweight: bool,
    log_cb: &mut dyn FnMut(usize, f64),
) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, f64, usize, bool, Option<usize>), String> {
    let zeros = vec![0.0; p];
    let (ll_0, _, _) = eval_cmrologit(cases, &zeros, ties, false, None);
    let mut beta = zeros;
    let mut ll: f64;
    let mut converged = false;
    let mut iter_count = 0usize;

    for iter in 0..100 {
        iter_count = iter;
        let (cur_ll, g, nh) = eval_cmrologit(cases, &beta, ties, true, None);
        ll = cur_ll;
        log_cb(iter, ll);
        if p == 0 {
            converged = true;
            break;
        }
        let g_norm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
        if g_norm < 1e-9 {
            converged = true;
            break;
        }
        let inv_h = invert_sym_safe(&nh);
        let mut step = vec![0.0; p];
        for i in 0..p {
            let mut s = 0.0;
            for j in 0..p {
                s += inv_h[i][j] * g[j];
            }
            step[i] = s;
        }
        let mut alpha = 1.0;
        let mut moved = false;
        let mut b_try = beta.clone();
        for _ in 0..35 {
            for i in 0..p {
                b_try[i] = beta[i] + alpha * step[i];
            }
            let (ll_try, _, _) = eval_cmrologit(cases, &b_try, ties, false, None);
            if ll_try.is_finite() && ll_try >= cur_ll - 1e-12 {
                let s_max = step.iter().map(|v| (alpha * v).abs()).fold(0.0_f64, f64::max);
                beta = b_try;
                ll = ll_try;
                moved = true;
                if (ll_try - cur_ll).abs() < 1e-12 && s_max < 1e-7 {
                    converged = true;
                    iter_count = iter + 1;
                    log_cb(iter_count, ll);
                }
                break;
            }
            alpha *= 0.5;
        }
        if converged {
            break;
        }
        if !moved {
            converged = g_norm < 1e-4;
            break;
        }
    }

    let mut scores = Vec::new();
    let (final_ll, _, nh) = eval_cmrologit(
        cases,
        &beta,
        ties,
        true,
        if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
            Some(&mut scores)
        } else {
            None
        },
    );
    let bread = invert_sym_safe(&nh);
    let (vcov, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
        let unit_keys: Vec<String> = cases
            .iter()
            .map(|c| c.cluster_key.clone().unwrap_or_else(|| c.case_key.clone()))
            .collect();
        let unit_weights: Vec<f64> = cases.iter().map(|c| c.weight).collect();
        compute_robust_vcov(&bread, &scores, &unit_keys, &unit_weights, vce, is_fweight)
    } else {
        (bread, None)
    };
    Ok((beta, vcov, final_ll, ll_0, iter_count, converged, n_clust))
}

// ---------------------------------------------------------------------------
// 3. nlogit — Two-level RUM-consistent & nonnormalized nested logit
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct NlogitCase {
    pub case_key: String,
    pub rows: Vec<usize>,
    pub alt_indices: Vec<usize>,
    pub branch_indices: Vec<usize>,
    pub chosen_pos: usize,
    pub x_ind: Vec<Vec<f64>>,     // [n_alts_i][k_ind]
    pub z_branch: Vec<Vec<f64>>,  // [n_branches_tot][k_branch] (row for each branch present)
    pub w_alt: Vec<Vec<f64>>,     // [n_alts_i][k_alt]
    pub weight: f64,
    pub cluster_key: Option<String>,
}

/// Evaluate exact 2-level nested logit log-likelihood for one case.
/// Returns `(ll_i, iv_by_branch, p1_by_branch, p2_by_row, condp_by_row, xb1_by_branch, xb2_by_row)`.
#[allow(clippy::too_many_arguments)]
pub fn eval_nlogit_case(
    c: &NlogitCase,
    theta: &[f64],
    k_ind: usize,
    n_branches: usize,
    k_branch: usize,
    branch_base: usize,
    branch_noconst: bool,
    n_alts: usize,
    k_alt: usize,
    alt_base: usize,
    alt_noconst: bool,
    nonnormalized: bool,
) -> (f64, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let b_stride = k_branch + if branch_noconst { 0 } else { 1 };
    let a_stride = k_alt + if alt_noconst { 0 } else { 1 };
    let branch_start = k_ind;
    let alt_start = branch_start + n_branches.saturating_sub(1) * b_stride;
    let tau_start = alt_start + if a_stride > 0 { n_alts.saturating_sub(1) * a_stride } else { 0 };

    let m = c.rows.len();
    let mut xb2 = vec![0.0; m];
    for a in 0..m {
        let mut s = 0.0;
        for j in 0..k_ind {
            s += c.x_ind[a][j] * theta[j];
        }
        let aidx = c.alt_indices[a];
        if a_stride > 0 && aidx != alt_base {
            let eq_pos = if aidx < alt_base { aidx } else { aidx - 1 };
            let st = alt_start + eq_pos * a_stride;
            for j in 0..k_alt {
                s += c.w_alt[a][j] * theta[st + j];
            }
            if !alt_noconst {
                s += theta[st + k_alt];
            }
        }
        xb2[a] = s;
    }

    let mut xb1 = vec![0.0; n_branches];
    let mut present_branches = Vec::new();
    for t in 0..n_branches {
        if !c.branch_indices.contains(&t) {
            continue;
        }
        present_branches.push(t);
        let mut s = 0.0;
        if b_stride > 0 && t != branch_base {
            let eq_pos = if t < branch_base { t } else { t - 1 };
            let st = branch_start + eq_pos * b_stride;
            for j in 0..k_branch {
                s += c.z_branch[t][j] * theta[st + j];
            }
            if !branch_noconst {
                s += theta[st + k_branch];
            }
        }
        xb1[t] = s;
    }

    let mut iv = vec![f64::NAN; n_branches];
    let mut condp = vec![0.0; m];
    let mut branch_util = Vec::with_capacity(present_branches.len());

    for &t in &present_branches {
        let tau = theta[tau_start + t];
        let denom_tau = if nonnormalized { 1.0 } else { tau };
        if !denom_tau.is_finite() || denom_tau.abs() < 1e-6 {
            return (f64::NEG_INFINITY, iv, vec![0.0; n_branches], vec![0.0; m], condp, xb1, xb2);
        }
        let mut scaled = Vec::new();
        let mut pos_list = Vec::new();
        for a in 0..m {
            if c.branch_indices[a] == t {
                scaled.push(xb2[a] / denom_tau);
                pos_list.push(a);
            }
        }
        let lse = log_sum_exp(&scaled);
        iv[t] = lse;
        for (idx, &a) in pos_list.iter().enumerate() {
            condp[a] = (scaled[idx] - lse).exp();
        }
        branch_util.push(xb1[t] + tau * lse);
    }

    let lse_top = log_sum_exp(&branch_util);
    let mut p1 = vec![0.0; n_branches];
    for (idx, &t) in present_branches.iter().enumerate() {
        p1[t] = (branch_util[idx] - lse_top).exp();
    }
    let mut p2 = vec![0.0; m];
    for a in 0..m {
        p2[a] = p1[c.branch_indices[a]] * condp[a];
    }
    let ll_i = c.weight * p2[c.chosen_pos].max(1e-300).ln();
    (ll_i, iv, p1, p2, condp, xb1, xb2)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_nlogit(
    cases: &[NlogitCase],
    k_ind: usize,
    n_branches: usize,
    k_branch: usize,
    branch_base: usize,
    branch_noconst: bool,
    n_alts: usize,
    k_alt: usize,
    alt_base: usize,
    alt_noconst: bool,
    nonnormalized: bool,
    constraints_c: &[Vec<f64>],
    constraints_r: &[f64],
    vce: &VceMode,
    is_fweight: bool,
    log_cb: &mut dyn FnMut(usize, f64),
) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, f64, usize, bool, Option<usize>), String> {
    let b_stride = k_branch + if branch_noconst { 0 } else { 1 };
    let a_stride = k_alt + if alt_noconst { 0 } else { 1 };
    let p_notau = k_ind
        + n_branches.saturating_sub(1) * b_stride
        + if a_stride > 0 { n_alts.saturating_sub(1) * a_stride } else { 0 };
    let p = p_notau + n_branches;

    let ll_eval = |th: &[f64]| -> Option<f64> {
        let mut tot = 0.0;
        for c in cases {
            let (li, _, _, _, _, _, _) = eval_nlogit_case(
                c,
                th,
                k_ind,
                n_branches,
                k_branch,
                branch_base,
                branch_noconst,
                n_alts,
                k_alt,
                alt_base,
                alt_noconst,
                nonnormalized,
            );
            if !li.is_finite() {
                return None;
            }
            tot += li;
        }
        Some(tot)
    };

    // Comparison model: IIA conditional logit (all tau_t = 1)
    let mut c_iia = constraints_c.to_vec();
    let mut r_iia = constraints_r.to_vec();
    for t in 0..n_branches {
        let mut row = vec![0.0; p];
        row[p_notau + t] = 1.0;
        c_iia.push(row);
        r_iia.push(1.0);
    }
    let basis_iia = ConstraintBasis::from_constraints(p, &c_iia, &r_iia)?;
    let mut theta_iia0 = vec![0.0; p];
    for t in 0..n_branches {
        theta_iia0[p_notau + t] = 1.0;
    }
    let z_iia0 = basis_iia.project_z(&theta_iia0);
    let (z_iia, ll_c, _, _, _) = maximize_bfgs(
        &z_iia0,
        |z| {
            let th = basis_iia.to_theta(z);
            let f = ll_eval(&th)?;
            let gt = grad_from_obj(&th, ll_eval, 1e-6)?;
            Some((f, basis_iia.grad_to_z(&gt)))
        },
        150,
        1e-7,
        1e-11,
    );
    let theta_start = basis_iia.to_theta(&z_iia);

    // Full nested logit optimization starting from IIA solution with diagonal-Hessian scaling
    let basis = ConstraintBasis::from_constraints(p, constraints_c, constraints_r)?;
    let d = basis.d;
    let z0 = basis.project_z(&theta_start);
    let mut z_scale = vec![1.0; d];
    let diag0 = diag_neg_hessian_from_obj(
        &z0,
        |z| ll_eval(&basis.to_theta(z)),
        1e-4,
    );
    for j in 0..d {
        if diag0[j].is_finite() && diag0[j] > 1e-4 {
            z_scale[j] = 1.0 / diag0[j].sqrt();
        }
    }
    let u0: Vec<f64> = (0..d).map(|j| z0[j] / z_scale[j]).collect();
    let u_to_theta = |u: &[f64]| -> Vec<f64> {
        let z: Vec<f64> = (0..d).map(|j| u[j] * z_scale[j]).collect();
        basis.to_theta(&z)
    };
    let gt_to_gu = |gt: &[f64]| -> Vec<f64> {
        let gz = basis.grad_to_z(gt);
        (0..d).map(|j| gz[j] * z_scale[j]).collect()
    };
    let mut iter_log = 0usize;
    let (u_opt, final_ll, _g_opt, _iters, converged) = maximize_bfgs_sep(
        &u0,
        |u| ll_eval(&u_to_theta(u)),
        |u| {
            let th = u_to_theta(u);
            let gt = grad_from_obj(&th, ll_eval, 1e-6)?;
            Some(gt_to_gu(&gt))
        },
        300,
        1e-8,
        1e-13,
        |it, f| {
            iter_log = it + 1;
            log_cb(it, f);
        },
    );
    let z_opt: Vec<f64> = (0..d).map(|j| u_opt[j] * z_scale[j]).collect();
    let theta = basis.to_theta(&z_opt);

    let nh_u = neg_hessian_from_obj(&u_opt, |u| ll_eval(&u_to_theta(u)), 1e-4);
    let bread_u = invert_sym_safe(&nh_u);
    let mut bread_z = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..d {
            bread_z[i][j] = bread_u[i][j] * z_scale[i] * z_scale[j];
        }
    }
    let (vcov_z, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
        let mut unit_scores = Vec::with_capacity(cases.len());
        let mut unit_keys = Vec::with_capacity(cases.len());
        let mut unit_weights = Vec::with_capacity(cases.len());
        for c in cases {
            let ci_ll = |th: &[f64]| -> Option<f64> {
                let (li, _, _, _, _, _, _) = eval_nlogit_case(
                    c,
                    th,
                    k_ind,
                    n_branches,
                    k_branch,
                    branch_base,
                    branch_noconst,
                    n_alts,
                    k_alt,
                    alt_base,
                    alt_noconst,
                    nonnormalized,
                );
                if li.is_finite() { Some(li) } else { None }
            };
            let sc_t = grad_from_obj(&theta, ci_ll, 1e-6).unwrap_or_else(|| vec![0.0; p]);
            unit_scores.push(basis.grad_to_z(&sc_t));
            unit_keys.push(c.cluster_key.clone().unwrap_or_else(|| c.case_key.clone()));
            unit_weights.push(c.weight);
        }
        compute_robust_vcov(&bread_z, &unit_scores, &unit_keys, &unit_weights, vce, is_fweight)
    } else {
        (bread_z, None)
    };
    let vcov = basis.vcov_to_theta(&vcov_z);
    Ok((theta, vcov, final_ll, ll_c, iter_log, converged, n_clust))
}

// ---------------------------------------------------------------------------
// 4. cmmixlogit & cmxtmixlogit — Mixed logit MSL with exact analytical gradients
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
pub struct MixPanel {
    pub panel_key: String,
    pub cases: Vec<ChoiceCase>,
    pub cluster_key: Option<String>,
}

/// Transform a uniform draw vector `u` (length `k_rand`) and covariance parameters into
/// random coefficients `beta_rand` and local derivatives w.r.t. `(mu, cov_params)`.
pub fn count_mix_cov_params(groups: &[MixGroupSpec]) -> usize {
    let mut n = 0usize;
    for g in groups {
        match g.dist {
            MixDist::Correlated => {
                let d = g.term_indices.len();
                n += d * (d + 1) / 2;
            }
            _ => n += g.term_indices.len(),
        }
    }
    n
}

// Matches Stata 19 `[CM] cmmixlogit` (Methods and Formulas):
// - tnormal: truncated standard normal on [-1.96, 1.96]
// - uniform: U(-1, 1)
// - triangle: symmetric triangular on (-1, 1)
fn transform_single_eta(u: f64, dist: MixDist) -> f64 {
    match dist {
        MixDist::Normal | MixDist::Lognormal | MixDist::Correlated => normal_inv_cdf(u),
        MixDist::Tnormal => {
            let lo = normal_cdf(-1.96);
            let hi = normal_cdf(1.96);
            normal_inv_cdf((lo + u * (hi - lo)).clamp(1e-12, 1.0 - 1e-12))
        }
        MixDist::Uniform => 2.0 * u - 1.0,
        MixDist::Triangular => {
            if u < 0.5 {
                (2.0 * u).sqrt() - 1.0
            } else {
                1.0 - (2.0 * (1.0 - u)).sqrt()
            }
        }
    }
}

/// Precompute transformed base variates `eta_draws[m][j]` for all draws `m` and random terms `j`.
pub fn precompute_mix_eta_draws(draws: &[Vec<f64>], groups: &[MixGroupSpec], k_rand: usize) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0; k_rand]; draws.len()];
    for (m, u_row) in draws.iter().enumerate() {
        for g in groups {
            for &j in &g.term_indices {
                out[m][j] = transform_single_eta(u_row[j], g.dist);
            }
        }
    }
    out
}

/// Compute `beta_m` (length `k_rand`) from `mu` (at `mu_start..`), `cov` (at `cov_start..`),
/// and base variates `eta_m`.
/// For `Correlated`, `cov` stores the lower-triangular Cholesky factor `L` row-by-row:
/// `L[0,0], L[1,0], L[1,1], L[2,0], L[2,1], L[2,2], ...`.
/// For uncorrelated distributions, `cov` stores `sigma` (may be positive or negative; we use
/// `sigma` directly so the likelihood is smooth around 0 and report `|sigma|`!).
#[inline]
pub fn compute_rand_betas_for_draw(
    theta: &[f64],
    mu_start: usize,
    cov_start: usize,
    groups: &[MixGroupSpec],
    eta_m: &[f64],
    beta_out: &mut [f64],
) {
    let mut c_off = cov_start;
    for g in groups {
        match g.dist {
            MixDist::Correlated => {
                let d = g.term_indices.len();
                for r in 0..d {
                    let j = g.term_indices[r];
                    let mut val = theta[mu_start + j];
                    for c in 0..=r {
                        let jc = g.term_indices[c];
                        val += theta[c_off] * eta_m[jc];
                        c_off += 1;
                    }
                    beta_out[j] = val;
                }
            }
            MixDist::Lognormal => {
                for &j in &g.term_indices {
                    let lin = theta[mu_start + j] + theta[c_off] * eta_m[j];
                    beta_out[j] = lin.clamp(-40.0, 40.0).exp();
                    c_off += 1;
                }
            }
            _ => {
                for &j in &g.term_indices {
                    beta_out[j] = theta[mu_start + j] + theta[c_off] * eta_m[j];
                    c_off += 1;
                }
            }
        }
    }
}

/// Evaluate mixed-logit (cross-sectional when each panel has 1 case, or panel when >1)
/// log simulated-likelihood and exact analytical gradient!
#[allow(clippy::too_many_arguments)]
pub fn eval_mixlogit_fg(
    panels: &[MixPanel],
    theta: &[f64],
    k_ind: usize,
    k_rand: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    noconstant: bool,
    groups: &[MixGroupSpec],
    eta_draws: &[Vec<f64>],
    scores_out: Option<&mut Vec<Vec<f64>>>,
) -> Option<(f64, Vec<f64>)> {
    let p = theta.len();
    let n_eq = n_alts.saturating_sub(1);
    let stride = k_case + if noconstant { 0 } else { 1 };
    let mu_start = k_ind;
    let case_start = k_ind + k_rand;
    let cov_start = case_start + n_eq * stride;
    let n_draws = eta_draws.len();
    if n_draws == 0 {
        return None;
    }

    let mut ll = 0.0;
    let mut grad = vec![0.0; p];
    let mut scores_buf = scores_out;
    if let Some(ref mut sb) = scores_buf {
        sb.clear();
        sb.reserve(panels.len());
    }

    // Precompute beta_m for all draws
    let mut betas_all = vec![vec![0.0; k_rand]; n_draws];
    for m in 0..n_draws {
        compute_rand_betas_for_draw(theta, mu_start, cov_start, groups, &eta_draws[m], &mut betas_all[m]);
    }

    let mut log_lm = vec![0.0; n_draws];
    let mut g_m = vec![vec![0.0; p]; n_draws];
    let mut etas = Vec::new();
    let mut probs = Vec::new();
    let mut g_panel = vec![0.0; p];
    let mut xbar_ind = vec![0.0; k_ind];
    let mut xbar_rand = vec![0.0; k_rand];

    for panel in panels {
        // Weight of panel (from first case)
        let w = panel.cases.first().map(|c| c.weight).unwrap_or(1.0);
        for m in 0..n_draws {
            let bm = &betas_all[m];
            let gm = &mut g_m[m];
            gm.fill(0.0);
            let mut sum_logp = 0.0;

            for c in &panel.cases {
                let Some(chosen) = c.chosen_pos else {
                    continue;
                };
                let na = c.alt_indices.len();
                etas.clear();
                etas.reserve(na);
                for a in 0..na {
                    let mut e = c.offsets[a];
                    for j in 0..k_ind {
                        e += c.x_ind[a][j] * theta[j];
                    }
                    for j in 0..k_rand {
                        e += c.x_rand[a][j] * bm[j];
                    }
                    let aidx = c.alt_indices[a];
                    if aidx != base_idx && stride > 0 {
                        let eq_pos = if aidx < base_idx { aidx } else { aidx - 1 };
                        let st = case_start + eq_pos * stride;
                        for j in 0..k_case {
                            e += c.z_case[j] * theta[st + j];
                        }
                        if !noconstant {
                            e += theta[st + k_case];
                        }
                    }
                    etas.push(e);
                }
                let lse = log_sum_exp(&etas);
                sum_logp += etas[chosen] - lse;
                probs.clear();
                probs.extend(etas.iter().map(|&e| (e - lse).exp()));

                // Fixed alt-specific gradient
                for j in 0..k_ind {
                    let mut xb = 0.0;
                    for a in 0..na {
                        xb += probs[a] * c.x_ind[a][j];
                    }
                    xbar_ind[j] = xb;
                    gm[j] += c.x_ind[chosen][j] - xb;
                }
                // Random coef gradient w.r.t. beta_m
                for j in 0..k_rand {
                    let mut xb = 0.0;
                    for a in 0..na {
                        xb += probs[a] * c.x_rand[a][j];
                    }
                    xbar_rand[j] = xb;
                }
                let mut c_off = cov_start;
                for g in groups {
                    match g.dist {
                        MixDist::Correlated => {
                            let d = g.term_indices.len();
                            for r in 0..d {
                                let j = g.term_indices[r];
                                let db = c.x_rand[chosen][j] - xbar_rand[j];
                                gm[mu_start + j] += db;
                                for col in 0..=r {
                                    let jc = g.term_indices[col];
                                    gm[c_off] += db * eta_draws[m][jc];
                                    c_off += 1;
                                }
                            }
                        }
                        MixDist::Lognormal => {
                            for &j in &g.term_indices {
                                let db = (c.x_rand[chosen][j] - xbar_rand[j]) * bm[j];
                                gm[mu_start + j] += db;
                                gm[c_off] += db * eta_draws[m][j];
                                c_off += 1;
                            }
                        }
                        _ => {
                            for &j in &g.term_indices {
                                let db = c.x_rand[chosen][j] - xbar_rand[j];
                                gm[mu_start + j] += db;
                                gm[c_off] += db * eta_draws[m][j];
                                c_off += 1;
                            }
                        }
                    }
                }
                // Case-specific & constant gradient
                if stride > 0 {
                    for a in 0..na {
                        let aidx = c.alt_indices[a];
                        if aidx == base_idx {
                            continue;
                        }
                        let eq_pos = if aidx < base_idx { aidx } else { aidx - 1 };
                        let st = case_start + eq_pos * stride;
                        let diff = (if a == chosen { 1.0 } else { 0.0 }) - probs[a];
                        for j in 0..k_case {
                            gm[st + j] += diff * c.z_case[j];
                        }
                        if !noconstant {
                            gm[st + k_case] += diff;
                        }
                    }
                }
            }
            log_lm[m] = sum_logp;
        }
        let lse_m = log_sum_exp(&log_lm);
        if !lse_m.is_finite() {
            return None;
        }
        let panel_ll = lse_m - (n_draws as f64).ln();
        ll += w * panel_ll;
        g_panel.fill(0.0);
        for m in 0..n_draws {
            let wm = (log_lm[m] - lse_m).exp();
            if wm > 0.0 {
                for j in 0..p {
                    g_panel[j] += wm * g_m[m][j];
                }
            }
        }
        for j in 0..p {
            let v = w * g_panel[j];
            grad[j] += v;
            g_panel[j] = v;
        }
        if let Some(ref mut sb) = scores_buf {
            sb.push(g_panel.clone());
        }
    }
    if !ll.is_finite() || grad.iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some((ll, grad))
}

/// Compute display-scale parameter vector and exact analytical Jacobian `d phi / d theta`
/// for mixed logit.
///
/// For `Correlated` groups (`d` terms, `d*(d+1)/2` params starting at `c_off`):
/// - `Cholesky`: identity (lower-triangular row-by-row `L`).
/// - `Covariance`: `var(i), cov(i,j)` with `V = L L'`.
/// - `Correlation`: `sd(i), corr(i,j)` with `V = L L'`.
///
/// For uncorrelated distributions: `sd = |sigma|`, exact derivative `±1` (no FD bias near 0).
pub fn mixlogit_transform_and_jacobian(
    theta: &[f64],
    cov_start: usize,
    groups: &[MixGroupSpec],
    metric: MixCorrMetric,
) -> (Vec<f64>, Vec<Vec<f64>>) {
    let p = theta.len();
    let mut disp_b = theta.to_vec();
    let mut jac = vec![vec![0.0; p]; p];
    for j in 0..cov_start {
        jac[j][j] = 1.0;
    }
    let mut c_off = cov_start;
    for g in groups {
        match g.dist {
            MixDist::Correlated => {
                let d = g.term_indices.len();
                let start = c_off;
                let n_c = d * (d + 1) / 2;
                c_off += n_c;
                if metric == MixCorrMetric::Cholesky {
                    for k in 0..n_c {
                        jac[start + k][start + k] = 1.0;
                    }
                    continue;
                }
                let mut l = vec![vec![0.0; d]; d];
                let mut idx = start;
                for r in 0..d {
                    for c in 0..=r {
                        l[r][c] = theta[idx];
                        idx += 1;
                    }
                }
                let mut v = vec![vec![0.0; d]; d];
                for i in 0..d {
                    for j in 0..d {
                        let mut s = 0.0;
                        for k in 0..d {
                            s += l[i][k] * l[j][k];
                        }
                        v[i][j] = s;
                    }
                }
                let sds: Vec<f64> = (0..d).map(|i| v[i][i].max(0.0).sqrt()).collect();
                let mut pos = start;
                for i in 0..d {
                    match metric {
                        MixCorrMetric::Covariance => {
                            disp_b[pos] = v[i][i];
                            let mut l_pos = start;
                            for r in 0..d {
                                for c in 0..=r {
                                    if r == i {
                                        jac[pos][l_pos] = 2.0 * l[i][c];
                                    }
                                    l_pos += 1;
                                }
                            }
                            pos += 1;
                            for j in (i + 1)..d {
                                disp_b[pos] = v[i][j];
                                let mut l_pos2 = start;
                                for r in 0..d {
                                    for c in 0..=r {
                                        let mut dv = 0.0;
                                        if i == r {
                                            dv += l[j][c];
                                        }
                                        if j == r {
                                            dv += l[i][c];
                                        }
                                        jac[pos][l_pos2] = dv;
                                        l_pos2 += 1;
                                    }
                                }
                                pos += 1;
                            }
                        }
                        MixCorrMetric::Correlation => {
                            let si = sds[i];
                            disp_b[pos] = si;
                            let mut l_pos = start;
                            for r in 0..d {
                                for c in 0..=r {
                                    let ds = if i == r {
                                        if si > 1e-15 {
                                            l[i][c] / si
                                        } else if c == r {
                                            1.0
                                        } else {
                                            0.0
                                        }
                                    } else {
                                        0.0
                                    };
                                    jac[pos][l_pos] = ds;
                                    l_pos += 1;
                                }
                            }
                            pos += 1;
                            for j in (i + 1)..d {
                                let sj = sds[j];
                                let denom = si * sj;
                                let rho_raw = if denom > 1e-15 { v[i][j] / denom } else { 0.0 };
                                disp_b[pos] = if denom > 1e-15 {
                                    rho_raw.clamp(-1.0, 1.0)
                                } else {
                                    0.0
                                };
                                let mut l_pos2 = start;
                                for r in 0..d {
                                    for c in 0..=r {
                                        let dr = if si > 1e-15 && sj > 1e-15 {
                                            let mut dv = 0.0;
                                            let mut dsi = 0.0;
                                            let mut dsj = 0.0;
                                            if i == r {
                                                dv += l[j][c];
                                                dsi = l[i][c] / si;
                                            }
                                            if j == r {
                                                dv += l[i][c];
                                                dsj = l[j][c] / sj;
                                            }
                                            dv / denom - rho_raw * (dsi / si + dsj / sj)
                                        } else {
                                            0.0
                                        };
                                        jac[pos][l_pos2] = dr;
                                        l_pos2 += 1;
                                    }
                                }
                                pos += 1;
                            }
                        }
                        MixCorrMetric::Cholesky => unreachable!(),
                    }
                }
            }
            _ => {
                for _ in &g.term_indices {
                    disp_b[c_off] = theta[c_off].abs();
                    jac[c_off][c_off] = if theta[c_off] < 0.0 { -1.0 } else { 1.0 };
                    c_off += 1;
                }
            }
        }
    }
    (disp_b, jac)
}

/// Transform optimization `(mu, L)` / `(mu, sigma)` vector of mixed logit to Stata's
/// requested display parameterization using the exact analytical delta-method Jacobian.
pub fn mixlogit_transform_params(
    theta: &[f64],
    vcov: &[Vec<f64>],
    cov_start: usize,
    groups: &[MixGroupSpec],
    metric: MixCorrMetric,
) -> (Vec<f64>, Vec<Vec<f64>>) {
    let (disp_b, jac) = mixlogit_transform_and_jacobian(theta, cov_start, groups, metric);
    let jv = mat_mul(&jac, vcov);
    let disp_v = sym_avg(&mat_mul(&jv, &mat_transpose(&jac)));
    (disp_b, disp_v)
}

/// Transform per-panel scores w.r.t. `theta` (Cholesky/signed `sigma`) into scores w.r.t.
/// the displayed parameter vector `phi` (`g_phi = (J^T)^{-1} g_theta`).
pub fn mixlogit_transform_scores(
    theta: &[f64],
    scores_theta: &[Vec<f64>],
    cov_start: usize,
    groups: &[MixGroupSpec],
    metric: MixCorrMetric,
) -> Vec<Vec<f64>> {
    let p = theta.len();
    let (_, jac) = mixlogit_transform_and_jacobian(theta, cov_start, groups, metric);
    let jt = mat_transpose(&jac);
    let jt_inv = match invert_matrix(&jt) {
        Ok(m) if m.iter().flatten().all(|v| v.is_finite()) => m,
        _ => return scores_theta.to_vec(),
    };
    scores_theta
        .iter()
        .map(|gt| {
            let mut gp = vec![0.0; p];
            for i in 0..p {
                let mut s = 0.0;
                for j in 0..p {
                    s += jt_inv[i][j] * gt[j];
                }
                gp[i] = s;
            }
            gp
        })
        .collect()
}

/// Map a display-metric parameter vector `phi` back to Cholesky `theta` and return
/// `(theta_chol, J_chol_wrt_phi)`. Returns `None` if a correlated block is not positive definite.
pub fn mixlogit_metric_to_chol(
    phi: &[f64],
    cov_start: usize,
    groups: &[MixGroupSpec],
    metric: MixCorrMetric,
) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let mut theta = phi.to_vec();
    let mut c_off = cov_start;
    for g in groups {
        match g.dist {
            MixDist::Correlated => {
                let d = g.term_indices.len();
                let start = c_off;
                let n_c = d * (d + 1) / 2;
                c_off += n_c;
                if metric == MixCorrMetric::Cholesky {
                    continue;
                }
                let mut v = vec![vec![0.0; d]; d];
                let mut pos = start;
                match metric {
                    MixCorrMetric::Covariance => {
                        for i in 0..d {
                            let vi = phi[pos];
                            if !vi.is_finite() || vi <= 1e-12 {
                                return None;
                            }
                            v[i][i] = vi;
                            pos += 1;
                            for j in (i + 1)..d {
                                let cv = phi[pos];
                                if !cv.is_finite() {
                                    return None;
                                }
                                v[i][j] = cv;
                                v[j][i] = cv;
                                pos += 1;
                            }
                        }
                    }
                    MixCorrMetric::Correlation => {
                        let mut sds = vec![0.0; d];
                        let mut pos_sd = start;
                        for i in 0..d {
                            let s = phi[pos_sd];
                            if !s.is_finite() || s <= 1e-12 {
                                return None;
                            }
                            sds[i] = s;
                            v[i][i] = s * s;
                            pos_sd += d - i;
                        }
                        for i in 0..d {
                            pos += 1; // skip sd(i)
                            for j in (i + 1)..d {
                                let rho = phi[pos];
                                if !rho.is_finite() || rho.abs() >= 1.0 - 1e-10 {
                                    return None;
                                }
                                let cv = rho * sds[i] * sds[j];
                                v[i][j] = cv;
                                v[j][i] = cv;
                                pos += 1;
                            }
                        }
                    }
                    MixCorrMetric::Cholesky => unreachable!(),
                }
                let l = cholesky_lower(&v)?;
                let mut idx = start;
                for r in 0..d {
                    for c in 0..=r {
                        theta[idx] = l[r][c];
                        idx += 1;
                    }
                }
            }
            _ => {
                for k in 0..g.term_indices.len() {
                    let sd = phi[c_off + k];
                    if !sd.is_finite() || sd < 0.0 {
                        return None;
                    }
                }
                c_off += g.term_indices.len();
            }
        }
    }
    let (_, j_phi_wrt_chol) = mixlogit_transform_and_jacobian(&theta, cov_start, groups, metric);
    let j_chol_wrt_phi = invert_matrix(&j_phi_wrt_chol).ok()?;
    if !j_chol_wrt_phi.iter().flatten().all(|v| v.is_finite()) {
        return None;
    }
    Some((theta, j_chol_wrt_phi))
}

pub fn eval_mixlogit_case_probs(
    c: &ChoiceCase,
    theta: &[f64],
    k_ind: usize,
    k_rand: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    noconstant: bool,
    groups: &[MixGroupSpec],
    eta_draws: &[Vec<f64>],
) -> (Vec<f64>, Vec<f64>) {
    let n_eq = n_alts.saturating_sub(1);
    let stride = k_case + if noconstant { 0 } else { 1 };
    let mu_start = k_ind;
    let case_start = k_ind + k_rand;
    let cov_start = case_start + n_eq * stride;
    let na = c.alt_indices.len();
    let n_draws = eta_draws.len();
    let mut pr_avg = vec![0.0; na];
    let mut xb_avg = vec![0.0; na];
    let mut bm = vec![0.0; k_rand];
    let mut etas = vec![0.0; na];
    for m in 0..n_draws {
        compute_rand_betas_for_draw(theta, mu_start, cov_start, groups, &eta_draws[m], &mut bm);
        for a in 0..na {
            let mut e = c.offsets[a];
            for j in 0..k_ind {
                e += c.x_ind[a][j] * theta[j];
            }
            for j in 0..k_rand {
                e += c.x_rand[a][j] * bm[j];
            }
            let aidx = c.alt_indices[a];
            if aidx != base_idx && stride > 0 {
                let eq_pos = if aidx < base_idx { aidx } else { aidx - 1 };
                let st = case_start + eq_pos * stride;
                for j in 0..k_case {
                    e += c.z_case[j] * theta[st + j];
                }
                if !noconstant {
                    e += theta[st + k_case];
                }
            }
            etas[a] = e;
            xb_avg[a] += e;
        }
        let lse = log_sum_exp(&etas);
        for a in 0..na {
            pr_avg[a] += (etas[a] - lse).exp();
        }
    }
    let inv_m = 1.0 / (n_draws as f64);
    for a in 0..na {
        pr_avg[a] *= inv_m;
        xb_avg[a] *= inv_m;
    }
    (pr_avg, xb_avg)
}

#[allow(clippy::too_many_arguments)]
pub fn fit_mixlogit(
    panels: &[MixPanel],
    theta_init: &[f64],
    k_ind: usize,
    k_rand: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    noconstant: bool,
    groups: &[MixGroupSpec],
    metric: MixCorrMetric,
    draws: &[Vec<f64>],
    vce: &VceMode,
    is_fweight: bool,
    constraints_c: &[Vec<f64>],
    constraints_r: &[f64],
    log_cb: &mut dyn FnMut(usize, f64),
) -> Result<(Vec<f64>, Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>, f64, usize, bool, Option<usize>), String> {
    let p = theta_init.len();
    let cov_start = k_ind + k_rand + n_alts.saturating_sub(1) * (k_case + if noconstant { 0 } else { 1 });
    let eta_draws = precompute_mix_eta_draws(draws, groups, k_rand);

    // Check whether any constraint references a Correlated covariance parameter under a non-Cholesky metric
    let mut corr_constrained = false;
    if metric != MixCorrMetric::Cholesky && !constraints_c.is_empty() {
        let mut c_off = cov_start;
        for g in groups {
            match g.dist {
                MixDist::Correlated => {
                    let d = g.term_indices.len();
                    let n_c = d * (d + 1) / 2;
                    for row in constraints_c {
                        if row[c_off..c_off + n_c].iter().any(|&v| v.abs() > 1e-12) {
                            corr_constrained = true;
                        }
                    }
                    c_off += n_c;
                }
                _ => c_off += g.term_indices.len(),
            }
        }
    }

    let unit_keys: Vec<String> = panels
        .iter()
        .map(|pn| pn.cluster_key.clone().unwrap_or_else(|| pn.panel_key.clone()))
        .collect();
    let unit_weights: Vec<f64> = panels
        .iter()
        .map(|pn| pn.cases.first().map(|c| c.weight).unwrap_or(1.0))
        .collect();

    if corr_constrained {
        // Optimize directly in displayed metric `phi` so linear constraints match `e(b)` stripes!
        let (phi_init, _) = mixlogit_transform_and_jacobian(theta_init, cov_start, groups, metric);
        let basis = ConstraintBasis::from_constraints(p, constraints_c, constraints_r)?;
        let z0 = basis.project_z(&phi_init);
        let mut iter_log = 0usize;
        let eval_z_fg = |z: &[f64]| -> Option<(f64, Vec<f64>)> {
            let phi = basis.to_theta(z);
            let (th_chol, j_chol_phi) = mixlogit_metric_to_chol(&phi, cov_start, groups, metric)?;
            let (f, gt) = eval_mixlogit_fg(
                panels, &th_chol, k_ind, k_rand, k_case, n_alts, base_idx, noconstant,
                groups, &eta_draws, None,
            )?;
            let mut g_phi = vec![0.0; p];
            for j in 0..p {
                let mut s = 0.0;
                for i in 0..p {
                    s += j_chol_phi[i][j] * gt[i];
                }
                g_phi[j] = s;
            }
            Some((f, basis.grad_to_z(&g_phi)))
        };
        let (z_opt, final_ll, _g, _iters, converged) = maximize_bfgs(
            &z0,
            |z| {
                let res = eval_z_fg(z)?;
                log_cb(iter_log, res.0);
                iter_log += 1;
                Some(res)
            },
            250,
            1e-6,
            1e-11,
        );
        let disp_b = basis.to_theta(&z_opt);
        let (theta, j_chol_phi) = mixlogit_metric_to_chol(&disp_b, cov_start, groups, metric)
            .ok_or_else(|| crate::errors::rc_err(430, "constrained covariance matrix is not positive definite"))?;
        let nh_z = neg_hessian_from_grad(&z_opt, |z| eval_z_fg(z).map(|(_, g)| g), 1e-5);
        let bread_z = invert_sym_safe(&nh_z);
        let (vcov_z, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
            let mut scores_chol = Vec::new();
            let _ = eval_mixlogit_fg(
                panels, &theta, k_ind, k_rand, k_case, n_alts, base_idx, noconstant,
                groups, &eta_draws, Some(&mut scores_chol),
            );
            let unit_scores: Vec<Vec<f64>> = scores_chol
                .iter()
                .map(|gt| {
                    let mut gp = vec![0.0; p];
                    for j in 0..p {
                        let mut s = 0.0;
                        for i in 0..p {
                            s += j_chol_phi[i][j] * gt[i];
                        }
                        gp[j] = s;
                    }
                    basis.grad_to_z(&gp)
                })
                .collect();
            compute_robust_vcov(&bread_z, &unit_scores, &unit_keys, &unit_weights, vce, is_fweight)
        } else {
            (bread_z, None)
        };
        let disp_vcov = basis.vcov_to_theta(&vcov_z);
        let jv = mat_mul(&j_chol_phi, &disp_vcov);
        let vcov_chol = sym_avg(&mat_mul(&jv, &mat_transpose(&j_chol_phi)));
        return Ok((theta, vcov_chol, disp_b, disp_vcov, final_ll, iter_log, converged, n_clust));
    }

    let basis = ConstraintBasis::from_constraints(p, constraints_c, constraints_r)?;
    let z0 = basis.project_z(theta_init);
    let mut iter_log = 0usize;
    let (z_opt, final_ll, _g, _iters, converged) = maximize_bfgs(
        &z0,
        |z| {
            let th = basis.to_theta(z);
            let (f, gt) = eval_mixlogit_fg(
                panels,
                &th,
                k_ind,
                k_rand,
                k_case,
                n_alts,
                base_idx,
                noconstant,
                groups,
                &eta_draws,
                None,
            )?;
            log_cb(iter_log, f);
            iter_log += 1;
            Some((f, basis.grad_to_z(&gt)))
        },
        250,
        1e-6,
        1e-11,
    );
    let theta = basis.to_theta(&z_opt);

    let nh_z = neg_hessian_from_grad(
        &z_opt,
        |z| {
            let th = basis.to_theta(z);
            let (_, gt) = eval_mixlogit_fg(
                panels,
                &th,
                k_ind,
                k_rand,
                k_case,
                n_alts,
                base_idx,
                noconstant,
                groups,
                &eta_draws,
                None,
            )?;
            Some(basis.grad_to_z(&gt))
        },
        1e-5,
    );
    let bread_z = invert_sym_safe(&nh_z);

    let (vcov_z, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
        let mut scores = Vec::new();
        let _ = eval_mixlogit_fg(
            panels,
            &theta,
            k_ind,
            k_rand,
            k_case,
            n_alts,
            base_idx,
            noconstant,
            groups,
            &eta_draws,
            Some(&mut scores),
        );
        let unit_scores: Vec<Vec<f64>> = scores.iter().map(|sc| basis.grad_to_z(sc)).collect();
        compute_robust_vcov(&bread_z, &unit_scores, &unit_keys, &unit_weights, vce, is_fweight)
    } else {
        (bread_z, None)
    };
    let vcov = basis.vcov_to_theta(&vcov_z);
    let (disp_b, disp_vcov) = mixlogit_transform_params(&theta, &vcov, cov_start, groups, metric);
    Ok((theta, vcov, disp_b, disp_vcov, final_ll, iter_log, converged, n_clust))
}

// ---------------------------------------------------------------------------
// 5. GHK Simulator & Covariance Structures for cmmprobit / cmroprobit
// ---------------------------------------------------------------------------

/// Evaluate `Pr(Z <= upper)` for `Z ~ MVN(0, sigma)` using the GHK simulator.
/// Uses `draws[m]` of length >= `d - 1` (last coordinate is evaluated analytically).
/// If `pivot_order` is `Some(perm)`, coordinates are permuted by `perm` (keeps finite-diff smooth!).
pub fn ghk_orthant_prob(
    upper: &[f64],
    sigma: &[Vec<f64>],
    draws: &[f64],
    draw_dim: usize,
    n_pts: usize,
    antithetics: bool,
    pivot_order: Option<&[usize]>,
) -> f64 {
    let d = upper.len();
    if d == 0 {
        return 1.0;
    }
    if d == 1 {
        let sd = sigma[0][0].max(1e-14).sqrt();
        return normal_cdf(upper[0] / sd);
    }
    let perm_buf: Vec<usize>;
    let perm = if let Some(po) = pivot_order {
        po
    } else {
        perm_buf = compute_ghk_pivot(upper, sigma);
        &perm_buf
    };
    let mut u_p = vec![0.0; d];
    let mut s_p = vec![vec![0.0; d]; d];
    for i in 0..d {
        u_p[i] = upper[perm[i]];
        for j in 0..d {
            s_p[i][j] = sigma[perm[i]][perm[j]];
        }
    }
    let Some(l) = cholesky_lower(&s_p) else {
        // Add tiny jitter if nearly singular
        for (i, row) in s_p.iter_mut().enumerate() {
            row[i] += 1e-8;
        }
        let Some(l2) = cholesky_lower(&s_p) else {
            return f64::NAN;
        };
        return ghk_from_cholesky(&u_p, &l2, draws, draw_dim, n_pts, antithetics);
    };
    ghk_from_cholesky(&u_p, &l, draws, draw_dim, n_pts, antithetics)
}

pub fn compute_ghk_pivot(upper: &[f64], sigma: &[Vec<f64>]) -> Vec<usize> {
    let d = upper.len();
    let mut perm: Vec<usize> = (0..d).collect();
    perm.sort_by(|&a, &b| {
        let za = upper[a] / sigma[a][a].max(1e-14).sqrt();
        let zb = upper[b] / sigma[b][b].max(1e-14).sqrt();
        za.total_cmp(&zb)
    });
    perm
}

fn ghk_from_cholesky(
    upper: &[f64],
    l: &[Vec<f64>],
    draws: &[f64],
    draw_dim: usize,
    n_pts: usize,
    antithetics: bool,
) -> f64 {
    let d = upper.len();
    if n_pts == 0 {
        return f64::NAN;
    }
    let mut z_stack = [0.0_f64; 16];
    let mut z_heap = Vec::new();
    let z: &mut [f64] = if d <= 16 {
        &mut z_stack[..d]
    } else {
        z_heap.resize(d, 0.0);
        &mut z_heap
    };
    let mut total = 0.0;
    let passes = if antithetics { 2 } else { 1 };
    for l_idx in 0..n_pts {
        let row_off = l_idx * draw_dim;
        for pass in 0..passes {
            let mut p_m = 1.0;
            for k in 0..d {
                let mut adj = upper[k];
                let lk = &l[k];
                for r in 0..k {
                    adj -= lk[r] * z[r];
                }
                let bk = adj / lk[k];
                let phi = normal_cdf(bk);
                p_m *= phi;
                if phi < 1e-30 {
                    p_m = 0.0;
                    break;
                }
                if k + 1 < d {
                    let raw_u = if k < draw_dim {
                        draws[row_off + k]
                    } else {
                        0.5
                    };
                    let u = if pass == 1 { 1.0 - raw_u } else { raw_u };
                    let q = (u * phi).clamp(1e-15, 1.0 - 1e-15);
                    z[k] = ghk_normal_inv_cdf(q);
                }
            }
            total += p_m;
        }
    }
    total / ((n_pts * passes) as f64)
}

/// Build either the differenced `(J-1) x (J-1)` matrix `Sigma` (when `cov_spec` is
/// `DiffCholesky` or non-structural `Factor`) or the structural `J x J` matrix `Omega`.
pub fn build_probit_cov_matrix(
    cov_spec: &ProbitCovSpec,
    n_alts: usize,
    _base_idx: usize,
    scale_idx: usize,
    cov_params: &[f64],
) -> Vec<Vec<f64>> {
    match cov_spec {
        ProbitCovSpec::DiffCholesky => {
            let dm = n_alts - 1;
            let mut l = vec![vec![0.0; dm]; dm];
            // Scale alternative position inside the (J-1) differenced list (usually 0)
            let scale_d = if scale_idx < _base_idx {
                scale_idx
            } else {
                scale_idx.saturating_sub(1)
            };
            // Fix l[scale_d][scale_d] = sqrt(2) so Sigma[scale_d][scale_d] = 2 (Stata convention!)
            let mut off_diags = Vec::new();
            let mut diag_pos = 0usize;
            for i in 0..dm {
                if i == scale_d {
                    l[i][i] = 2.0_f64.sqrt();
                } else {
                    l[i][i] = cov_params[diag_pos].clamp(-6.0, 6.0).exp();
                    diag_pos += 1;
                }
                for j in 0..i {
                    off_diags.push((i, j));
                }
            }
            for (k, (i, j)) in off_diags.into_iter().enumerate() {
                l[i][j] = cov_params[diag_pos + k];
            }
            mat_mul(&l, &mat_transpose(&l))
        }
        ProbitCovSpec::StructuralUnstructured => {
            let mut sds = vec![1.0; n_alts];
            let mut idx = 0usize;
            for (j, sd) in sds.iter_mut().enumerate().take(n_alts) {
                if j != _base_idx && j != scale_idx {
                    *sd = cov_params[idx].clamp(-6.0, 6.0).exp();
                    idx += 1;
                }
            }
            let mut omega = vec![vec![0.0; n_alts]; n_alts];
            for i in 0..n_alts {
                omega[i][i] = sds[i] * sds[i];
            }
            for i in 0..n_alts {
                if i == _base_idx {
                    continue;
                }
                for j in 0..i {
                    if j == _base_idx {
                        continue;
                    }
                    let rho = cov_params[idx].clamp(-8.0, 8.0).tanh();
                    idx += 1;
                    let cov = rho * sds[i] * sds[j];
                    omega[i][j] = cov;
                    omega[j][i] = cov;
                }
            }
            omega
        }
        ProbitCovSpec::Factor { dim, structural } => {
            let c_mat = build_probit_factor_matrix(
                *dim, *structural, n_alts, _base_idx, scale_idx, cov_params,
            );
            let mut sig = mat_mul(&c_mat, &mat_transpose(&c_mat));
            for (i, row) in sig.iter_mut().enumerate() {
                row[i] += 1.0;
            }
            sig
        }
        ProbitCovSpec::Pattern {
            std_map,
            std_fixed,
            n_std_params,
            cor_map,
            cor_fixed,
            ..
        } => {
            let mut sds = vec![1.0; n_alts];
            for j in 0..n_alts {
                sds[j] = match std_map[j] {
                    Some(pi) => cov_params[pi].clamp(-6.0, 6.0).exp(),
                    None => std_fixed[j],
                };
            }
            let mut omega = vec![vec![0.0; n_alts]; n_alts];
            for i in 0..n_alts {
                omega[i][i] = sds[i] * sds[i];
            }
            for i in 0..n_alts {
                for j in 0..i {
                    let rho = match cor_map[i][j] {
                        Some(pi) => cov_params[n_std_params + pi].clamp(-8.0, 8.0).tanh(),
                        None => cor_fixed[i][j],
                    };
                    let cov = rho * sds[i] * sds[j];
                    omega[i][j] = cov;
                    omega[j][i] = cov;
                }
            }
            omega
        }
    }
}

/// Build the `m x dim` factor loading matrix `C` for `cmmprobit` / `cmroprobit` (`I + C C'`).
/// - Under `structural`, row `base_idx` is all zeros and row `scale_idx` is `(1, 0, ..., 0)`.
/// - Under differenced, row `scale_d` is `(1, 0, ..., 0)`.
pub fn build_probit_factor_matrix(
    dim: usize,
    structural: bool,
    n_alts: usize,
    base_idx: usize,
    scale_idx: usize,
    cov_params: &[f64],
) -> Vec<Vec<f64>> {
    let m = if structural { n_alts } else { n_alts - 1 };
    let scale_d = if structural || scale_idx < base_idx {
        scale_idx
    } else {
        scale_idx.saturating_sub(1)
    };
    let mut c_mat = vec![vec![0.0; dim]; m];
    let mut idx = 0usize;
    for col in 0..dim {
        for row in col..m {
            if structural && row == base_idx {
                continue;
            }
            if row == scale_d {
                if col == 0 {
                    c_mat[row][0] = 1.0;
                }
                continue;
            }
            c_mat[row][col] = cov_params[idx];
            idx += 1;
        }
    }
    c_mat
}

/// Build the parameter names for `cmmprobit` / `cmroprobit` covariance parameters.
pub fn probit_cov_param_names(
    cov_spec: &ProbitCovSpec,
    n_alts: usize,
    base_idx: usize,
    scale_idx: usize,
) -> Vec<String> {
    match cov_spec {
        ProbitCovSpec::DiffCholesky => {
            let dm = n_alts - 1;
            let scale_d = if scale_idx < base_idx {
                scale_idx
            } else {
                scale_idx.saturating_sub(1)
            };
            let mut names = Vec::new();
            for i in 0..dm {
                if i != scale_d {
                    names.push(format!("/lnl{}_{}:_cons", i + 1, i + 1));
                }
            }
            for i in 0..dm {
                for j in 0..i {
                    names.push(format!("/l{}_{}:_cons", i + 1, j + 1));
                }
            }
            names
        }
        ProbitCovSpec::StructuralUnstructured => {
            let mut names = Vec::new();
            for j in 0..n_alts {
                if j != base_idx && j != scale_idx {
                    names.push(format!("/lnsigma{}:_cons", j + 1));
                }
            }
            for i in 0..n_alts {
                if i == base_idx {
                    continue;
                }
                for j in 0..i {
                    if j == base_idx {
                        continue;
                    }
                    names.push(format!("/atanhr{}_{}:_cons", i + 1, j + 1));
                }
            }
            names
        }
        ProbitCovSpec::Factor { dim, structural } => {
            let m = if *structural { n_alts } else { n_alts - 1 };
            let scale_d = if *structural || scale_idx < base_idx {
                scale_idx
            } else {
                scale_idx.saturating_sub(1)
            };
            let mut names = Vec::new();
            for col in 0..*dim {
                for row in col..m {
                    if (*structural && row == base_idx) || row == scale_d {
                        continue;
                    }
                    names.push(format!("/c{}_{}:_cons", col + 1, row + 1));
                }
            }
            names
        }
        ProbitCovSpec::Pattern {
            n_std_params,
            n_cor_params,
            ..
        } => {
            let mut names = Vec::new();
            for k in 1..=*n_std_params {
                names.push(format!("/lnsigmaP{k}:_cons"));
            }
            for k in 1..=*n_cor_params {
                names.push(format!("/atanhrP{k}:_cons"));
            }
            names
        }
    }
}

/// Difference a covariance matrix `cov` for alternative `chosen_alt_idx` among `alt_indices`:
/// - If `!structural`, `cov` is `(J-1) x (J-1)` differenced against `base_idx`.
///   We first map it into a `J x J` matrix with `base_idx` row/col = 0, then apply `M_k * Omega0 * M_k'`!
/// - If `structural`, `cov` is already `J x J` `Omega`, so apply `M_k * Omega * M_k'` directly.
pub fn probit_diff_cov_for_choice(
    cov: &[Vec<f64>],
    structural: bool,
    n_alts: usize,
    base_idx: usize,
    alt_indices: &[usize],
    chosen_pos: usize,
) -> Vec<Vec<f64>> {
    let k_alt = alt_indices[chosen_pos];
    let m = alt_indices.len();
    let dm = m - 1;
    let omega_at = |a: usize, b: usize| -> f64 {
        if structural {
            cov[a][b]
        } else if a == base_idx || b == base_idx {
            0.0
        } else {
            let ia = if a < base_idx { a } else { a - 1 };
            let ib = if b < base_idx { b } else { b - 1 };
            cov[ia][ib]
        }
    };
    let mut others = Vec::with_capacity(dm);
    for (pos, &aidx) in alt_indices.iter().enumerate() {
        if pos != chosen_pos {
            others.push(aidx);
        }
    }
    let _ = n_alts;
    let mut sig = vec![vec![0.0; dm]; dm];
    for i in 0..dm {
        let ai = others[i];
        for j in i..dm {
            let aj = others[j];
            let v = omega_at(ai, aj) - omega_at(ai, k_alt) - omega_at(k_alt, aj) + omega_at(k_alt, k_alt);
            sig[i][j] = v;
            sig[j][i] = v;
        }
    }
    sig
}

/// Evaluate choice probability for alternative `target_pos` of case `c` in `cmmprobit` / `cmroprobit`.
#[allow(clippy::too_many_arguments)]
pub fn eval_mprobit_choice_prob(
    c: &ChoiceCase,
    target_pos: usize,
    theta: &[f64],
    k_ind: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    noconstant: bool,
    cov_mat: &[Vec<f64>],
    structural: bool,
    draws: &[f64],
    draw_dim: usize,
    n_pts: usize,
    antithetics: bool,
    pivot_order: Option<&[usize]>,
) -> f64 {
    let m = c.alt_indices.len();
    if m <= 1 {
        return 1.0;
    }
    let mut etas = Vec::with_capacity(m);
    for a in 0..m {
        etas.push(case_alt_eta(
            &c.x_ind[a],
            &c.z_case,
            c.alt_indices[a],
            base_idx,
            c.offsets[a],
            theta,
            k_ind,
            k_case,
            noconstant,
        ));
    }
    let eta_k = etas[target_pos];
    let mut upper = Vec::with_capacity(m - 1);
    for (a, &ea) in etas.iter().enumerate() {
        if a != target_pos {
            // Pr(eta_a - eta_k <= 0) => Pr(eps_a - eps_k <= eta_k - eta_a)
            upper.push(eta_k - ea);
        }
    }
    let sig = probit_diff_cov_for_choice(cov_mat, structural, n_alts, base_idx, &c.alt_indices, target_pos);
    ghk_orthant_prob(&upper, &sig, draws, draw_dim, n_pts, antithetics, pivot_order)
}

/// Ensure a matrix is positive definite (add small jitter if needed for optimization steps).
pub fn is_valid_pd(sigma: &[Vec<f64>]) -> bool {
    cholesky_lower(sigma).is_some()
}

/// Fit `cmmprobit` via GHK simulated maximum likelihood with fixed pivot order per BFGS gradient step.
#[allow(clippy::too_many_arguments)]
pub fn fit_cmmprobit(
    cases: &[ChoiceCase],
    k_ind: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    scale_idx: usize,
    noconstant: bool,
    cov_spec: &ProbitCovSpec,
    structural: bool,
    case_draws: &[Vec<f64>],
    draw_dim: usize,
    n_pts: usize,
    antithetics: bool,
    use_pivot: bool,
    vce: &VceMode,
    is_fweight: bool,
    constraints_c: &[Vec<f64>],
    constraints_r: &[f64],
    log_cb: &mut dyn FnMut(usize, f64),
) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, usize, bool, Option<usize>), String> {
    let n_eq = n_alts.saturating_sub(1);
    let stride = k_case + if noconstant { 0 } else { 1 };
    let cov_start = k_ind + n_eq * stride;
    let cov_names = probit_cov_param_names(cov_spec, n_alts, base_idx, scale_idx);
    let n_cov = cov_names.len();
    let p = cov_start + n_cov;

    // Initialize regression parameters from cmclogit (scaled by ~sqrt(2)*sqrt(6)/pi? ~0.78 works nicely!)
    let mut noop = |_i: usize, _l: f64| {};
    let mut th_init = vec![0.0; p];
    if let Ok((clog_b, _, _, _, _, _)) = fit_cmclogit(
        cases,
        k_ind,
        k_case,
        n_alts,
        base_idx,
        noconstant,
        &VceMode::Oim,
        false,
        &[],
        &[],
        &mut noop,
    ) {
        let scale = 0.78;
        for j in 0..cov_start {
            th_init[j] = clog_b[j] * scale;
        }
    }
    // Initialize covariance parameters:
    // DiffCholesky: diag = ln(sqrt(2)) (~0.3466) and off-diag = sqrt(2)/2 (~0.7071) gives equicorrelated iid errors!
    match cov_spec {
        ProbitCovSpec::DiffCholesky => {
            let dm = n_alts - 1;
            let scale_d = if scale_idx < base_idx {
                scale_idx
            } else {
                scale_idx.saturating_sub(1)
            };
            let n_diag = dm - 1;
            for k in 0..n_diag {
                th_init[cov_start + k] = 0.0; // l_ii = 1
            }
            let _ = scale_d;
            // Exact Cholesky of equicorrelated iid diff matrix (2 on diag, 1 off-diag):
            // l_{00}=sqrt(2), l_{10}=1/sqrt(2), l_{11}=sqrt(3/2), l_{20}=1/sqrt(2), l_{21}=1/sqrt(6), l_{22}=sqrt(4/3)
            let mut iid_sig = vec![vec![1.0; dm]; dm];
            for (i, row) in iid_sig.iter_mut().enumerate() {
                row[i] = 2.0;
            }
            if let Some(l0) = cholesky_lower(&iid_sig) {
                let mut di = 0usize;
                let mut oi = 0usize;
                for i in 0..dm {
                    if i != scale_d {
                        th_init[cov_start + di] = l0[i][i].ln();
                        di += 1;
                    }
                    for j in 0..i {
                        th_init[cov_start + n_diag + oi] = l0[i][j];
                        oi += 1;
                    }
                }
            }
        }
        _ => {
            // 0 => sigma = 1, rho = 0, factor loading = 0
        }
    }

    let basis = ConstraintBasis::from_constraints(p, constraints_c, constraints_r)?;
    let d = basis.d;
    let z0 = basis.project_z(&th_init);

    let compute_pivots = |th: &[f64]| -> Vec<Option<Vec<usize>>> {
        let cov_mat = build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &th[cov_start..]);
        cases
            .iter()
            .map(|c| {
                if !use_pivot {
                    return None;
                }
                let chosen = c.chosen_pos?;
                let m = c.alt_indices.len();
                if m <= 2 {
                    return None;
                }
                let eta_k = case_alt_eta(&c.x_ind[chosen], &c.z_case, c.alt_indices[chosen], base_idx, c.offsets[chosen], th, k_ind, k_case, noconstant);
                let mut upper = Vec::with_capacity(m - 1);
                for a in 0..m {
                    if a != chosen {
                        let ea = case_alt_eta(&c.x_ind[a], &c.z_case, c.alt_indices[a], base_idx, c.offsets[a], th, k_ind, k_case, noconstant);
                        upper.push(eta_k - ea);
                    }
                }
                let sig = probit_diff_cov_for_choice(&cov_mat, structural, n_alts, base_idx, &c.alt_indices, chosen);
                Some(compute_ghk_pivot(&upper, &sig))
            })
            .collect()
    };

    let eval_ll_mode = |th: &[f64], pivots: &[Option<Vec<usize>>], allow_par: bool| -> Option<f64> {
        let cov_mat = build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &th[cov_start..]);
        if !cov_mat.iter().flatten().all(|v| v.is_finite()) {
            return None;
        }
        if structural && !is_valid_pd(&cov_mat) {
            return None;
        }
        let n_cases = cases.len();
        let n_threads = if allow_par && n_cases >= 32 && n_cases * n_pts >= 8_000 {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
                .min(8)
                .min(n_cases)
        } else {
            1
        };
        let eval_range = |start: usize, end: usize| -> Option<f64> {
            let mut sum = 0.0;
            for idx in start..end {
                let c = &cases[idx];
                let Some(chosen) = c.chosen_pos else {
                    continue;
                };
                let pr = eval_mprobit_choice_prob(
                    c,
                    chosen,
                    th,
                    k_ind,
                    k_case,
                    n_alts,
                    base_idx,
                    noconstant,
                    &cov_mat,
                    structural,
                    &case_draws[idx],
                    draw_dim,
                    n_pts,
                    antithetics,
                    pivots[idx].as_deref(),
                );
                if !pr.is_finite() || pr <= 0.0 {
                    return None;
                }
                sum += c.weight * pr.max(1e-300).ln();
            }
            Some(sum)
        };
        let tot = if n_threads <= 1 {
            eval_range(0, n_cases)?
        } else {
            let chunk = n_cases.div_ceil(n_threads);
            let parts: Vec<Option<f64>> = std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(n_threads);
                for t in 0..n_threads {
                    let st = t * chunk;
                    if st >= n_cases {
                        break;
                    }
                    let en = (st + chunk).min(n_cases);
                    handles.push(s.spawn(move || eval_range(st, en)));
                }
                handles.into_iter().map(|h| h.join().unwrap_or(None)).collect()
            });
            let mut acc = 0.0;
            for p_opt in parts {
                acc += p_opt?;
            }
            acc
        };
        if tot.is_finite() { Some(tot) } else { None }
    };
    let eval_ll_with_pivots = |th: &[f64], pivots: &[Option<Vec<usize>>]| eval_ll_mode(th, pivots, true);
    let eval_ll_seq = |th: &[f64], pivots: &[Option<Vec<usize>>]| eval_ll_mode(th, pivots, false);

    // Fast diagonal-Hessian scaling so BFGS handles mixed covariate & Cholesky scales cleanly
    let mut z_scale = vec![1.0; d];
    let mut piv_cur = {
        let th0 = basis.to_theta(&z0);
        compute_pivots(&th0)
    };
    {
        let diag0 = diag_neg_hessian_from_obj(
            &z0,
            |z| eval_ll_with_pivots(&basis.to_theta(z), &piv_cur),
            1e-4,
        );
        for j in 0..d {
            if diag0[j].is_finite() && diag0[j] > 1e-4 {
                z_scale[j] = 1.0 / diag0[j].sqrt();
            }
        }
    }
    let u0: Vec<f64> = (0..d).map(|j| z0[j] / z_scale[j]).collect();
    let u_to_theta = |u: &[f64]| -> Vec<f64> {
        let z: Vec<f64> = (0..d).map(|j| u[j] * z_scale[j]).collect();
        basis.to_theta(&z)
    };
    let gt_to_gu = |gt: &[f64]| -> Vec<f64> {
        let gz = basis.grad_to_z(gt);
        (0..d).map(|j| gz[j] * z_scale[j]).collect()
    };

    let mut iter_log = 0usize;
    let (mut u_opt, _f_opt, _g_opt, _iters, mut converged) = maximize_bfgs_sep(
        &u0,
        |u| eval_ll_with_pivots(&u_to_theta(u), &piv_cur),
        |u| {
            let th = u_to_theta(u);
            let gt = grad_from_obj_par(&th, &|t| eval_ll_seq(t, &piv_cur), 1e-5)?;
            Some(gt_to_gu(&gt))
        },
        150,
        1e-4,
        1e-9,
        |it, f| {
            iter_log = it + 1;
            log_cb(it, f);
        },
    );
    let piv_next = compute_pivots(&u_to_theta(&u_opt));
    if piv_next != piv_cur {
        piv_cur = piv_next;
        let offset = iter_log;
        let (u2, _f2, _g2, _it2, conv2) = maximize_bfgs_sep(
            &u_opt,
            |u| eval_ll_with_pivots(&u_to_theta(u), &piv_cur),
            |u| {
                let th = u_to_theta(u);
                let gt = grad_from_obj_par(&th, &|t| eval_ll_seq(t, &piv_cur), 1e-5)?;
                Some(gt_to_gu(&gt))
            },
            30,
            1e-4,
            1e-9,
            |it, f| {
                iter_log = offset + it + 1;
                log_cb(offset + it, f);
            },
        );
        u_opt = u2;
        converged = conv2;
    }
    let z_opt: Vec<f64> = (0..d).map(|j| u_opt[j] * z_scale[j]).collect();
    let theta = basis.to_theta(&z_opt);
    let piv_final = piv_cur;
    let final_ll = eval_ll_with_pivots(&theta, &piv_final).unwrap_or(f64::NAN);

    // Direct symmetric 2nd-order finite-difference Hessian in scaled coords u
    let nh_u = neg_hessian_from_obj(
        &u_opt,
        |u| eval_ll_with_pivots(&u_to_theta(u), &piv_final),
        1e-4,
    );
    let bread_u = invert_sym_safe(&nh_u);
    let (vcov_u, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
        let cov_mat = build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &theta[cov_start..]);
        let mut unit_scores = Vec::with_capacity(cases.len());
        let mut unit_keys = Vec::with_capacity(cases.len());
        let mut unit_weights = Vec::with_capacity(cases.len());
        for (idx, c) in cases.iter().enumerate() {
            let Some(chosen) = c.chosen_pos else { continue };
            let p_opt = piv_final[idx].as_deref();
            let ci_ll = |th: &[f64]| -> Option<f64> {
                let cm = if th[cov_start..] == theta[cov_start..] {
                    std::borrow::Cow::Borrowed(&cov_mat)
                } else {
                    std::borrow::Cow::Owned(build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &th[cov_start..]))
                };
                let pr = eval_mprobit_choice_prob(c, chosen, th, k_ind, k_case, n_alts, base_idx, noconstant, &cm, structural, &case_draws[idx], draw_dim, n_pts, antithetics, p_opt);
                if pr.is_finite() && pr > 0.0 { Some(c.weight * pr.max(1e-300).ln()) } else { None }
            };
            let sc_t = grad_from_obj(&theta, ci_ll, 1e-5).unwrap_or_else(|| vec![0.0; p]);
            unit_scores.push(gt_to_gu(&sc_t));
            unit_keys.push(c.cluster_key.clone().unwrap_or_else(|| c.case_key.clone()));
            unit_weights.push(c.weight);
        }
        compute_robust_vcov(&bread_u, &unit_scores, &unit_keys, &unit_weights, vce, is_fweight)
    } else {
        (bread_u, None)
    };
    let mut vcov_z = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..d {
            vcov_z[i][j] = vcov_u[i][j] * z_scale[i] * z_scale[j];
        }
    }
    let vcov = basis.vcov_to_theta(&vcov_z);
    Ok((theta, vcov, final_ll, iter_log, converged, n_clust))
}

/// Per-case expanded strict rank orderings plus any `incomplete()` unranked alternatives.
/// Every unranked alternative `u` satisfies `U_{order[r-1]} >= U_u` without ordering among `unranked`.
#[derive(Debug, Clone)]
pub struct RoProbitCaseOrders {
    pub orders: Vec<Vec<usize>>,
    pub unranked: Vec<usize>,
}

/// Build the linear-difference MVN orthant system `(upper, sigma)` for a strict ordering
/// `order` (best-to-worst) plus optional `unranked` alternatives bounded below `order[r - 1]`.
/// Returns `None` when there are no inequalities (`r == 0` or `r == 1 && unranked.is_empty()`).
fn roprobit_diff_system(
    c: &ChoiceCase,
    order: &[usize],
    unranked: &[usize],
    theta: &[f64],
    k_ind: usize,
    k_case: usize,
    base_idx: usize,
    noconstant: bool,
    cov_mat: &[Vec<f64>],
    structural: bool,
) -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
    let r = order.len();
    let u = unranked.len();
    if r == 0 || (r == 1 && u == 0) {
        return None;
    }
    let dm = (r - 1) + u;
    let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(dm);
    for k in 0..(r - 1) {
        pairs.push((order[k], order[k + 1]));
    }
    let last_ranked = order[r - 1];
    for &up in unranked {
        pairs.push((last_ranked, up));
    }
    let eta_at = |pos: usize| {
        case_alt_eta(
            &c.x_ind[pos],
            &c.z_case,
            c.alt_indices[pos],
            base_idx,
            c.offsets[pos],
            theta,
            k_ind,
            k_case,
            noconstant,
        )
    };
    let upper: Vec<f64> = pairs.iter().map(|&(hi, lo)| eta_at(hi) - eta_at(lo)).collect();
    let omega_at = |a: usize, b: usize| -> f64 {
        if structural {
            cov_mat[a][b]
        } else if a == base_idx || b == base_idx {
            0.0
        } else {
            let ia = if a < base_idx { a } else { a - 1 };
            let ib = if b < base_idx { b } else { b - 1 };
            cov_mat[ia][ib]
        }
    };
    let mut sig = vec![vec![0.0; dm]; dm];
    for i in 0..dm {
        let ai_hi = c.alt_indices[pairs[i].0];
        let ai_lo = c.alt_indices[pairs[i].1];
        for j in i..dm {
            let aj_hi = c.alt_indices[pairs[j].0];
            let aj_lo = c.alt_indices[pairs[j].1];
            let v = omega_at(ai_lo, aj_lo) - omega_at(ai_lo, aj_hi)
                - omega_at(ai_hi, aj_lo) + omega_at(ai_hi, aj_hi);
            sig[i][j] = v;
            sig[j][i] = v;
        }
    }
    Some((upper, sig))
}

/// Evaluate rank-ordered probit probability of a strict ordering `order` (best-to-worst positions
/// in `c.alt_indices`) plus any `unranked` alternatives bounded below `order[r - 1]`.
#[allow(clippy::too_many_arguments)]
pub fn eval_roprobit_strict_prob(
    c: &ChoiceCase,
    order: &[usize],
    unranked: &[usize],
    theta: &[f64],
    k_ind: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    noconstant: bool,
    cov_mat: &[Vec<f64>],
    structural: bool,
    draws: &[f64],
    draw_dim: usize,
    n_pts: usize,
    antithetics: bool,
    pivot_order: Option<&[usize]>,
) -> f64 {
    let _ = n_alts;
    let Some((upper, sig)) = roprobit_diff_system(
        c, order, unranked, theta, k_ind, k_case, base_idx, noconstant, cov_mat, structural,
    ) else {
        return 1.0;
    };
    ghk_orthant_prob(&upper, &sig, draws, draw_dim, n_pts, antithetics, pivot_order)
}

/// Generate all strict orderings consistent with tied rank blocks (each block is a slice of positions).
/// Guards against factorial explosion (`blk.len() > 8` or total permutations `> 40,320`).
pub fn expand_rank_orders(blocks: &[Vec<usize>]) -> Result<Vec<Vec<usize>>, String> {
    let mut total: usize = 1;
    for blk in blocks {
        let k = blk.len();
        if k > 8 {
            return Err(crate::errors::rc_err(
                459,
                format!("too many tied ranks ({k}) in a single case for cmroprobit (max 8)"),
            ));
        }
        let mut fact: usize = 1;
        for f in 2..=k {
            fact = fact.checked_mul(f).ok_or_else(|| {
                crate::errors::rc_err(459, "too many tied ranks in a single case for cmroprobit")
            })?;
        }
        total = total.checked_mul(fact).ok_or_else(|| {
            crate::errors::rc_err(459, "too many tied ranks in a single case for cmroprobit")
        })?;
        if total > 40_320 {
            return Err(crate::errors::rc_err(
                459,
                format!("too many tied rank permutations ({total}) in a single case for cmroprobit"),
            ));
        }
    }
    let mut results = vec![Vec::new()];
    for blk in blocks {
        let mut perms = Vec::new();
        let mut cur = blk.clone();
        permute_indices(&mut cur, 0, &mut perms);
        let mut next = Vec::with_capacity(results.len() * perms.len());
        for prefix in &results {
            for perm in &perms {
                let mut combined = prefix.clone();
                combined.extend_from_slice(perm);
                next.push(combined);
            }
        }
        results = next;
    }
    Ok(results)
}

fn permute_indices(arr: &mut [usize], start: usize, out: &mut Vec<Vec<usize>>) {
    if start == arr.len() {
        out.push(arr.to_vec());
        return;
    }
    for i in start..arr.len() {
        arr.swap(start, i);
        permute_indices(arr, start + 1, out);
        arr.swap(start, i);
    }
}

/// Fit `cmroprobit` via GHK simulated maximum likelihood.
#[allow(clippy::too_many_arguments)]
pub fn fit_cmroprobit(
    cases: &[ChoiceCase],
    rank_orders_by_case: &[RoProbitCaseOrders],
    k_ind: usize,
    k_case: usize,
    n_alts: usize,
    base_idx: usize,
    scale_idx: usize,
    noconstant: bool,
    cov_spec: &ProbitCovSpec,
    structural: bool,
    case_draws: &[Vec<f64>],
    draw_dim: usize,
    n_pts: usize,
    antithetics: bool,
    use_pivot: bool,
    vce: &VceMode,
    is_fweight: bool,
    constraints_c: &[Vec<f64>],
    constraints_r: &[f64],
    log_cb: &mut dyn FnMut(usize, f64),
) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, usize, bool, Option<usize>), String> {
    let n_eq = n_alts.saturating_sub(1);
    let stride = k_case + if noconstant { 0 } else { 1 };
    let cov_start = k_ind + n_eq * stride;
    let cov_names = probit_cov_param_names(cov_spec, n_alts, base_idx, scale_idx);
    let n_cov = cov_names.len();
    let p = cov_start + n_cov;

    let mut th_init = vec![0.0; p];
    if let ProbitCovSpec::DiffCholesky = cov_spec {
        let dm = n_alts - 1;
        let scale_d = if scale_idx < base_idx {
            scale_idx
        } else {
            scale_idx.saturating_sub(1)
        };
        let n_diag = dm - 1;
        let mut iid_sig = vec![vec![1.0; dm]; dm];
        for (i, row) in iid_sig.iter_mut().enumerate() {
            row[i] = 2.0;
        }
        if let Some(l0) = cholesky_lower(&iid_sig) {
            let mut di = 0usize;
            let mut oi = 0usize;
            for i in 0..dm {
                if i != scale_d {
                    th_init[cov_start + di] = l0[i][i].ln();
                    di += 1;
                }
                for j in 0..i {
                    th_init[cov_start + n_diag + oi] = l0[i][j];
                    oi += 1;
                }
            }
        }
    }

    let basis = ConstraintBasis::from_constraints(p, constraints_c, constraints_r)?;
    let d = basis.d;
    let z0 = basis.project_z(&th_init);

    let compute_pivots = |th: &[f64]| -> Vec<Vec<Option<Vec<usize>>>> {
        let cov_mat = build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &th[cov_start..]);
        cases
            .iter()
            .zip(rank_orders_by_case.iter())
            .map(|(c, ro)| {
                ro.orders
                    .iter()
                    .map(|ord| {
                        if !use_pivot {
                            return None;
                        }
                        let (upper, sig) = roprobit_diff_system(
                            c, ord, &ro.unranked, th, k_ind, k_case, base_idx, noconstant, &cov_mat, structural,
                        )?;
                        if upper.len() <= 1 {
                            return None;
                        }
                        Some(compute_ghk_pivot(&upper, &sig))
                    })
                    .collect()
            })
            .collect()
    };

    let eval_ll_mode = |th: &[f64], pivots: &[Vec<Option<Vec<usize>>>], allow_par: bool| -> Option<f64> {
        let cov_mat = build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &th[cov_start..]);
        if !cov_mat.iter().flatten().all(|v| v.is_finite()) {
            return None;
        }
        if structural && !is_valid_pd(&cov_mat) {
            return None;
        }
        let n_cases = cases.len();
        let n_threads = if allow_par && n_cases >= 32 && n_cases * n_pts >= 8_000 {
            std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1)
                .min(8)
                .min(n_cases)
        } else {
            1
        };
        let eval_range = |start: usize, end: usize| -> Option<f64> {
            let mut sum = 0.0;
            for idx in start..end {
                let c = &cases[idx];
                let ro = &rank_orders_by_case[idx];
                if ro.orders.is_empty() {
                    continue;
                }
                let mut pr = 0.0;
                for (oidx, ord) in ro.orders.iter().enumerate() {
                    let p_o = eval_roprobit_strict_prob(
                        c,
                        ord,
                        &ro.unranked,
                        th,
                        k_ind,
                        k_case,
                        n_alts,
                        base_idx,
                        noconstant,
                        &cov_mat,
                        structural,
                        &case_draws[idx],
                        draw_dim,
                        n_pts,
                        antithetics,
                        pivots[idx][oidx].as_deref(),
                    );
                    if !p_o.is_finite() {
                        return None;
                    }
                    pr += p_o;
                }
                if pr <= 0.0 {
                    return None;
                }
                sum += c.weight * pr.max(1e-300).ln();
            }
            Some(sum)
        };
        let tot = if n_threads <= 1 {
            eval_range(0, n_cases)?
        } else {
            let chunk = n_cases.div_ceil(n_threads);
            let parts: Vec<Option<f64>> = std::thread::scope(|s| {
                let mut handles = Vec::with_capacity(n_threads);
                for t in 0..n_threads {
                    let st = t * chunk;
                    if st >= n_cases {
                        break;
                    }
                    let en = (st + chunk).min(n_cases);
                    handles.push(s.spawn(move || eval_range(st, en)));
                }
                handles.into_iter().map(|h| h.join().unwrap_or(None)).collect()
            });
            let mut acc = 0.0;
            for p_opt in parts {
                acc += p_opt?;
            }
            acc
        };
        if tot.is_finite() { Some(tot) } else { None }
    };
    let eval_ll = |th: &[f64], pivots: &[Vec<Option<Vec<usize>>>]| eval_ll_mode(th, pivots, true);
    let eval_ll_seq = |th: &[f64], pivots: &[Vec<Option<Vec<usize>>>]| eval_ll_mode(th, pivots, false);

    // Fast diagonal-Hessian preconditioning so BFGS handles mixed covariate & Cholesky scales cleanly
    let mut z_scale = vec![1.0; d];
    let mut piv_cur = {
        let th0 = basis.to_theta(&z0);
        compute_pivots(&th0)
    };
    {
        let diag0 = diag_neg_hessian_from_obj(
            &z0,
            |z| eval_ll(&basis.to_theta(z), &piv_cur),
            1e-4,
        );
        for j in 0..d {
            if diag0[j].is_finite() && diag0[j] > 1e-4 {
                z_scale[j] = 1.0 / diag0[j].sqrt();
            }
        }
    }
    let u0: Vec<f64> = (0..d).map(|j| z0[j] / z_scale[j]).collect();
    let u_to_theta = |u: &[f64]| -> Vec<f64> {
        let z: Vec<f64> = (0..d).map(|j| u[j] * z_scale[j]).collect();
        basis.to_theta(&z)
    };
    let gt_to_gu = |gt: &[f64]| -> Vec<f64> {
        let gz = basis.grad_to_z(gt);
        (0..d).map(|j| gz[j] * z_scale[j]).collect()
    };

    let mut iter_log = 0usize;
    let (mut u_opt, _f_opt, _g_opt, _iters, mut converged) = maximize_bfgs_sep(
        &u0,
        |u| eval_ll(&u_to_theta(u), &piv_cur),
        |u| {
            let th = u_to_theta(u);
            let gt = grad_from_obj_par(&th, &|t| eval_ll_seq(t, &piv_cur), 1e-5)?;
            Some(gt_to_gu(&gt))
        },
        150,
        1e-4,
        1e-9,
        |it, f| {
            iter_log = it + 1;
            log_cb(it, f);
        },
    );
    let piv_next = compute_pivots(&u_to_theta(&u_opt));
    if piv_next != piv_cur {
        piv_cur = piv_next;
        let offset = iter_log;
        let (u2, _f2, _g2, _it2, conv2) = maximize_bfgs_sep(
            &u_opt,
            |u| eval_ll(&u_to_theta(u), &piv_cur),
            |u| {
                let th = u_to_theta(u);
                let gt = grad_from_obj_par(&th, &|t| eval_ll_seq(t, &piv_cur), 1e-5)?;
                Some(gt_to_gu(&gt))
            },
            30,
            1e-4,
            1e-9,
            |it, f| {
                iter_log = offset + it + 1;
                log_cb(offset + it, f);
            },
        );
        u_opt = u2;
        converged = conv2;
    }
    let z_opt: Vec<f64> = (0..d).map(|j| u_opt[j] * z_scale[j]).collect();
    let theta = basis.to_theta(&z_opt);
    let piv_final = piv_cur;
    let final_ll = eval_ll(&theta, &piv_final).unwrap_or(f64::NAN);

    let nh_u = neg_hessian_from_obj(
        &u_opt,
        |u| eval_ll(&u_to_theta(u), &piv_final),
        1e-4,
    );
    let bread_u = invert_sym_safe(&nh_u);
    let (vcov_u, n_clust) = if matches!(vce, VceMode::Robust | VceMode::Cluster(_)) {
        let mut unit_scores = Vec::with_capacity(cases.len());
        let mut unit_keys = Vec::with_capacity(cases.len());
        let mut unit_weights = Vec::with_capacity(cases.len());
        for (idx, c) in cases.iter().enumerate() {
            let ro = &rank_orders_by_case[idx];
            if ro.orders.is_empty() { continue; }
            let ci_ll = |th: &[f64]| -> Option<f64> {
                let cm = build_probit_cov_matrix(cov_spec, n_alts, base_idx, scale_idx, &th[cov_start..]);
                let mut pr = 0.0;
                for (oidx, ord) in ro.orders.iter().enumerate() {
                    pr += eval_roprobit_strict_prob(c, ord, &ro.unranked, th, k_ind, k_case, n_alts, base_idx, noconstant, &cm, structural, &case_draws[idx], draw_dim, n_pts, antithetics, piv_final[idx][oidx].as_deref());
                }
                if pr.is_finite() && pr > 0.0 { Some(c.weight * pr.max(1e-300).ln()) } else { None }
            };
            let sc_t = grad_from_obj(&theta, ci_ll, 1e-5).unwrap_or_else(|| vec![0.0; p]);
            unit_scores.push(gt_to_gu(&sc_t));
            unit_keys.push(c.cluster_key.clone().unwrap_or_else(|| c.case_key.clone()));
            unit_weights.push(c.weight);
        }
        compute_robust_vcov(&bread_u, &unit_scores, &unit_keys, &unit_weights, vce, is_fweight)
    } else {
        (bread_u, None)
    };
    let mut vcov_z = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..d {
            vcov_z[i][j] = vcov_u[i][j] * z_scale[i] * z_scale[j];
        }
    }
    let vcov = basis.vcov_to_theta(&vcov_z);
    Ok((theta, vcov, final_ll, iter_log, converged, n_clust))
}

/// Format a Stata-style `sigma#` and `rho#_#` structural display summary map.
pub fn structural_cov_and_cor(
    cov_mat: &[Vec<f64>],
) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = cov_mat.len();
    let sds: Vec<f64> = (0..n).map(|i| cov_mat[i][i].max(0.0).sqrt()).collect();
    let mut cor = vec![vec![0.0; n]; n];
    for i in 0..n {
        cor[i][i] = 1.0;
        for j in 0..i {
            let denom = sds[i] * sds[j];
            let r = if denom > 1e-15 {
                (cov_mat[i][j] / denom).clamp(-1.0, 1.0)
            } else {
                0.0
            };
            cor[i][j] = r;
            cor[j][i] = r;
        }
    }
    (sds, cor)
}

/// Helper to build case groups ordered numerically when both keys parse as finite `f64`
/// (falling back to lexicographical string order), preserving original row order within each case.
/// Ensures `case_draws[ci]` aligns 1-to-1 with Stata 19 `ghkfast` numeric case ordering.
pub fn group_rows_by_case(ds: &Dataset, case_col: usize, mask: &[bool]) -> Vec<(String, Vec<usize>)> {
    let mut map: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (r, &sel) in mask.iter().enumerate() {
        if !sel {
            continue;
        }
        let cell = &ds.rows[r][case_col];
        if cell.is_missing() {
            continue;
        }
        map.entry(cell_to_key(cell)).or_default().push(r);
    }
    let mut out: Vec<(String, Vec<usize>)> = map.into_iter().collect();
    out.sort_by(|(ka, _), (kb, _)| match (ka.parse::<f64>(), kb.parse::<f64>()) {
        (Ok(na), Ok(nb)) if na.is_finite() && nb.is_finite() => na.total_cmp(&nb).then_with(|| ka.cmp(kb)),
        _ => ka.cmp(kb),
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ref_normal_cdf(x: f64) -> f64 {
        if x == 0.0 {
            return 0.5;
        }
        let ax = x.abs();
        if ax > 38.0 {
            return if x > 0.0 { 1.0 } else { 0.0 };
        }
        let inv_sqrt_2pi = 0.3989422804014327_f64;
        let phi = inv_sqrt_2pi * (-0.5 * ax * ax).exp();
        if ax <= 3.0 {
            let x2 = ax * ax;
            let mut term = ax;
            let mut sum = ax;
            let mut k = 1.0;
            for _ in 0..200 {
                k += 2.0;
                term *= x2 / k;
                sum += term;
                if term <= 1e-17 * sum {
                    break;
                }
            }
            let u = 0.5 + phi * sum;
            if x >= 0.0 { u } else { 1.0 - u }
        } else {
            let mut f = 0.0;
            for n in (1..=300).rev() {
                f = (n as f64) / (ax + f);
            }
            let q = phi / (ax + f);
            if x > 0.0 { 1.0 - q } else { q }
        }
    }

    #[test]
    fn normal_cdf_cody_matches_reference() {
        let pts = [
            -38.0, -30.0, -10.0, -5.0, -4.0, -3.5, -3.0, -1.96, -0.5, -0.1,
            0.0, 0.1, 0.5, 1.96, 3.0, 3.5, 4.0, 5.0, 10.0, 30.0, 38.0,
        ];
        for x in pts {
            let got = normal_cdf(x);
            let exp = ref_normal_cdf(x);
            let err = (got - exp).abs();
            assert!(err < 1e-14, "x={x}: got={got}, exp={exp}, err={err}");
        }
    }

    #[test]
    fn draws_and_probit_case_draws_properties() {
        let d_ham = generate_draws(3, 25, IntMethod::Hammersley, 0, 0, AntitheticMode::None);
        assert_eq!(d_ham.len(), 25);
        assert!(d_ham.iter().all(|r| r.len() == 3 && r.iter().all(|&u| u > 0.0 && u < 1.0)));

        let d_hal = generate_draws(2, 10, IntMethod::Halton, 5, 0, AntitheticMode::Uni);
        assert_eq!(d_hal.len(), 20);
        assert!((d_hal[0][0] + d_hal[1][0] - 1.0).abs() < 1e-12);

        let d_rnd = generate_draws(2, 15, IntMethod::Random, 0, 12345, AntitheticMode::None);
        assert_eq!(d_rnd.len(), 15);
        assert!(d_rnd.iter().all(|r| r.iter().all(|&u| u > 0.0 && u < 1.0)));

        let pcd = generate_probit_case_draws(3, 2, 10, IntMethod::Hammersley, 0, 0);
        assert_eq!(pcd.len(), 3);
        assert_eq!(pcd[0].len(), 20);
        // Dim 0 matches per-case Hammersley midpoint; dim 1 continues Halton(2) across cases.
        assert!((pcd[0][0] - pcd[1][0]).abs() < 1e-15);
        assert!((pcd[0][1] - 0.5).abs() < 1e-15); // radical_inverse(1, 2) = 1/2
        assert!((pcd[1][1] - radical_inverse(11, 2)).abs() < 1e-15);
    }

    #[test]
    fn ghk_bivariate_orthant_matches_closed_form() {
        let draws = generate_probit_case_draws(1, 1, 2000, IntMethod::Hammersley, 0, 0);
        for rho in [-0.7, -0.3, 0.0, 0.4, 0.8] {
            let sigma = vec![vec![1.0, rho], vec![rho, 1.0]];
            let got = ghk_orthant_prob(&[0.0, 0.0], &sigma, &draws[0], 1, 2000, true, None);
            let expected = 0.25 + rho.asin() / (2.0 * std::f64::consts::PI);
            assert!((got - expected).abs() < 5e-4, "rho={rho}: got={got}, exp={expected}");
        }
    }

    #[test]
    fn fit_cmclogit_recovers_exact_binary_logit() {
        let xs = [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5];
        let ys = [0usize, 0, 0, 1, 0, 1, 1, 1, 1, 1];
        let cases: Vec<ChoiceCase> = xs
            .iter()
            .zip(ys.iter())
            .enumerate()
            .map(|(i, (&x, &y))| ChoiceCase {
                case_key: format!("{}", i + 1),
                rows: vec![2 * i, 2 * i + 1],
                alt_indices: vec![0, 1],
                chosen_pos: Some(y),
                x_ind: vec![vec![0.0], vec![x]],
                x_rand: vec![Vec::new(), Vec::new()],
                z_case: Vec::new(),
                offsets: vec![0.0, 0.0],
                weight: 1.0,
                cluster_key: None,
                panel_key: None,
            })
            .collect();
        let (theta, _vcov, ll, _iters, conv, _) =
            fit_cmclogit(&cases, 1, 0, 2, 0, true, &VceMode::Oim, false, &[], &[], &mut |_, _| {}).unwrap();
        assert!(conv);
        assert!(theta[0] > 0.5 && theta[0] < 3.0);
        // Verify zero gradient at optimum
        let mut scores = Vec::new();
        let (ll_check, _, _) = eval_cmclogit(&cases, &theta, 1, 0, 0, true, false, Some(&mut scores));
        assert!((ll - ll_check).abs() < 1e-10);
        let grad: f64 = scores.iter().map(|s| s[0]).sum();
        assert!(grad.abs() < 1e-7, "grad={grad}");
    }

    #[test]
    fn fit_cmrologit_ties_agree_on_untied_and_run_cleanly_on_ties() {
        let make_case = |id: &str, x0: f64, x1: f64, x2: f64, blocks: Vec<Vec<usize>>| RoCase {
            case_key: id.to_string(),
            blocks,
            unranked: Vec::new(),
            x: vec![vec![x0], vec![x1], vec![x2]],
            offsets: vec![0.0, 0.0, 0.0],
            weight: 1.0,
            cluster_key: None,
        };
        let untied = vec![
            make_case("1", 2.0, 1.0, 0.0, vec![vec![0], vec![1], vec![2]]),
            make_case("2", 0.5, 1.5, -0.5, vec![vec![1], vec![0], vec![2]]),
            make_case("3", -1.0, 0.0, 1.2, vec![vec![2], vec![0], vec![1]]),
            make_case("4", 1.2, 0.2, -0.4, vec![vec![0], vec![2], vec![1]]),
        ];
        let (b_ex, _, ll_ex, _, _, _, _) = fit_cmrologit(&untied, 1, "exactm", &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        let (b_ef, _, ll_ef, _, _, _, _) = fit_cmrologit(&untied, 1, "efron", &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        let (b_br, _, ll_br, _, _, _, _) = fit_cmrologit(&untied, 1, "breslow", &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        assert!((b_ex[0] - b_ef[0]).abs() < 1e-7);
        assert!((b_ex[0] - b_br[0]).abs() < 1e-7);
        assert!((ll_ex - ll_ef).abs() < 1e-7);
        assert!((ll_ex - ll_br).abs() < 1e-7);

        let tied = vec![
            make_case("1", 2.0, 1.8, 0.0, vec![vec![0, 1], vec![2]]),
            make_case("2", 0.5, 1.5, -0.5, vec![vec![1], vec![0, 2]]),
            make_case("3", -1.0, 0.2, 1.2, vec![vec![2], vec![1], vec![0]]),
            make_case("4", 1.2, 0.2, 0.8, vec![vec![0, 2], vec![1]]),
        ];
        let (_, _, ll_tex, _, _, conv_ex, _) = fit_cmrologit(&tied, 1, "exactm", &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        let (_, _, ll_tef, _, _, conv_ef, _) = fit_cmrologit(&tied, 1, "efron", &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        let (_, _, ll_tbr, _, _, conv_br, _) = fit_cmrologit(&tied, 1, "breslow", &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        assert!(conv_ex && conv_ef && conv_br);
        assert!(ll_tex.is_finite() && ll_tef.is_finite() && ll_tbr.is_finite());
        assert!(ll_tex > ll_tbr, "exactm ({ll_tex}) should exceed breslow ({ll_tbr}) on tied ranks");
    }

    #[test]
    fn fit_nlogit_reduces_to_clogit_when_tau_fixed_one() {
        let cases = vec![
            NlogitCase {
                case_key: "1".to_string(),
                rows: vec![0, 1, 2],
                alt_indices: vec![0, 1, 2],
                branch_indices: vec![0, 0, 1],
                chosen_pos: 0,
                x_ind: vec![vec![2.0], vec![1.0], vec![0.0]],
                z_branch: vec![vec![], vec![]],
                w_alt: vec![vec![], vec![], vec![]],
                weight: 1.0,
                cluster_key: None,
            },
            NlogitCase {
                case_key: "2".to_string(),
                rows: vec![3, 4, 5],
                alt_indices: vec![0, 1, 2],
                branch_indices: vec![0, 0, 1],
                chosen_pos: 1,
                x_ind: vec![vec![0.0], vec![1.5], vec![-0.5]],
                z_branch: vec![vec![], vec![]],
                w_alt: vec![vec![], vec![], vec![]],
                weight: 1.0,
                cluster_key: None,
            },
            NlogitCase {
                case_key: "3".to_string(),
                rows: vec![6, 7, 8],
                alt_indices: vec![0, 1, 2],
                branch_indices: vec![0, 0, 1],
                chosen_pos: 2,
                x_ind: vec![vec![-1.0], vec![-0.5], vec![1.5]],
                z_branch: vec![vec![], vec![]],
                w_alt: vec![vec![], vec![], vec![]],
                weight: 1.0,
                cluster_key: None,
            },
            NlogitCase {
                case_key: "4".to_string(),
                rows: vec![9, 10, 11],
                alt_indices: vec![0, 1, 2],
                branch_indices: vec![0, 0, 1],
                chosen_pos: 1,
                x_ind: vec![vec![1.0], vec![0.0], vec![-1.0]],
                z_branch: vec![vec![], vec![]],
                w_alt: vec![vec![], vec![], vec![]],
                weight: 1.0,
                cluster_key: None,
            },
        ];
        let c_rows = vec![vec![0.0, 1.0, 0.0], vec![0.0, 0.0, 1.0]];
        let r_vals = vec![1.0, 1.0];
        let (th_nl, _, ll_nl, ll_c, _, _, _) =
            fit_nlogit(&cases, 1, 2, 0, 1, true, 3, 0, 2, true, false, &c_rows, &r_vals, &VceMode::Oim, false, &mut |_, _| {}).unwrap();
        assert!((ll_nl - ll_c).abs() < 1e-8);
        let cl_cases: Vec<ChoiceCase> = cases
            .iter()
            .map(|nc| ChoiceCase {
                case_key: nc.case_key.clone(),
                rows: nc.rows.clone(),
                alt_indices: nc.alt_indices.clone(),
                chosen_pos: Some(nc.chosen_pos),
                x_ind: nc.x_ind.clone(),
                x_rand: vec![Vec::new(); 3],
                z_case: Vec::new(),
                offsets: vec![0.0; 3],
                weight: 1.0,
                cluster_key: None,
                panel_key: None,
            })
            .collect();
        let (th_cl, _, ll_cl, _, _, _) =
            fit_cmclogit(&cl_cases, 1, 0, 3, 0, true, &VceMode::Oim, false, &[], &[], &mut |_, _| {}).unwrap();
        assert!((th_nl[0] - th_cl[0]).abs() < 1e-5, "nl={} cl={}", th_nl[0], th_cl[0]);
        assert!((ll_nl - ll_cl).abs() < 1e-7, "nl={ll_nl} cl={ll_cl}");
    }

    #[test]
    fn cmroprobit_top1_incomplete_matches_cmmprobit() {
        let c = ChoiceCase {
            case_key: "1".to_string(),
            rows: vec![0, 1, 2, 3],
            alt_indices: vec![0, 1, 2, 3],
            chosen_pos: Some(2),
            x_ind: vec![vec![0.4], vec![-0.2], vec![1.1], vec![0.1]],
            x_rand: vec![Vec::new(); 4],
            z_case: vec![0.7],
            offsets: vec![0.0; 4],
            weight: 1.0,
            cluster_key: None,
            panel_key: None,
        };
        let th = vec![0.8, 0.3, -0.1, -0.4, 0.2, 0.5, 0.1];
        let cov = vec![
            vec![2.0, 0.8, 0.9],
            vec![0.8, 2.5, 1.0],
            vec![0.9, 1.0, 2.2],
        ];
        let draws = generate_probit_case_draws(1, 2, 1000, IntMethod::Hammersley, 0, 0);
        let p_mp = eval_mprobit_choice_prob(
            &c, 2, &th, 1, 1, 4, 0, false, &cov, false, &draws[0], 2, 1000, false, None,
        );
        let p_ro = eval_roprobit_strict_prob(
            &c, &[2], &[0, 1, 3], &th, 1, 1, 4, 0, false, &cov, false, &draws[0], 2, 1000, false, None,
        );
        assert!((p_mp - p_ro).abs() < 1e-12, "mp={p_mp} ro={p_ro}");
    }

    #[test]
    fn expand_rank_orders_guards_factorial_explosion() {
        let too_big = vec![(0..9).collect::<Vec<_>>()];
        assert!(expand_rank_orders(&too_big).is_err());
        let ok = vec![vec![0, 1], vec![2, 3]];
        assert_eq!(expand_rank_orders(&ok).unwrap().len(), 4);
    }

    #[test]
    fn constraint_basis_rejects_inconsistent_constraints() {
        let c_rows = vec![vec![1.0, 0.0], vec![1.0, 0.0]];
        let r_vals = vec![1.0, 2.0];
        let err = ConstraintBasis::from_constraints(2, &c_rows, &r_vals).unwrap_err();
        assert!(err.contains("inconsistent constraints"), "err={err}");
    }

    #[test]
    fn mixlogit_transform_analytical_jacobian_and_zero_sd() {
        // Uncorrelated near zero: exact ±1 derivative (no bias toward 0)
        let g_unc = vec![MixGroupSpec { dist: MixDist::Normal, term_indices: vec![0] }];
        let (b0, j0) = mixlogit_transform_and_jacobian(&[0.5, 0.0], 1, &g_unc, MixCorrMetric::Correlation);
        assert_eq!(b0[1], 0.0);
        assert_eq!(j0[1][1], 1.0);
        let (bn, jn) = mixlogit_transform_and_jacobian(&[0.5, -1e-9], 1, &g_unc, MixCorrMetric::Correlation);
        assert!((bn[1] - 1e-9).abs() < 1e-18);
        assert_eq!(jn[1][1], -1.0);

        // Correlated d=3: compare analytical Jacobian against central FD for Correlation & Covariance
        let g_cor = vec![MixGroupSpec { dist: MixDist::Correlated, term_indices: vec![0, 1, 2] }];
        let th = vec![0.1, -0.2, 0.3, 0.8, 0.3, 0.9, -0.2, 0.4, 0.7];
        for metric in [MixCorrMetric::Correlation, MixCorrMetric::Covariance] {
            let (b_an, j_an) = mixlogit_transform_and_jacobian(&th, 3, &g_cor, metric);
            let p = th.len();
            for col in 0..p {
                let h = 1e-6 * (1.0 + th[col].abs());
                let mut tp = th.clone();
                tp[col] += h;
                let mut tm = th.clone();
                tm[col] -= h;
                let (bp, _) = mixlogit_transform_and_jacobian(&tp, 3, &g_cor, metric);
                let (bm, _) = mixlogit_transform_and_jacobian(&tm, 3, &g_cor, metric);
                for row in 0..p {
                    let fd = (bp[row] - bm[row]) / (2.0 * h);
                    assert!(
                        (j_an[row][col] - fd).abs() < 1e-7,
                        "metric={metric:?} ({row},{col}): an={} fd={fd}",
                        j_an[row][col]
                    );
                }
            }
            let (th_rt, _) = mixlogit_metric_to_chol(&b_an, 3, &g_cor, metric).unwrap();
            for k in 0..p {
                assert!((th_rt[k] - th[k]).abs() < 1e-10, "metric={metric:?} k={k}: rt={} th={}", th_rt[k], th[k]);
            }
        }
    }

    // Mirrors Stata 19 `[CM] cmmixlogit` (Methods and Formulas): TN(0, 1, -1.96, 1.96),
    // U(-1, 1), and symmetric triangular (-1, 1).
    #[test]
    fn mixlogit_distributions_match_stata19_moments() {
        let n = 40_000usize;
        let draws = generate_draws(3, n, IntMethod::Hammersley, 0, 0, AntitheticMode::None);
        let groups = vec![
            MixGroupSpec { dist: MixDist::Tnormal, term_indices: vec![0] },
            MixGroupSpec { dist: MixDist::Uniform, term_indices: vec![1] },
            MixGroupSpec { dist: MixDist::Triangular, term_indices: vec![2] },
        ];
        let eta = precompute_mix_eta_draws(&draws, &groups, 3);
        let var_of = |col: usize| -> (f64, f64, f64) {
            let vals: Vec<f64> = eta.iter().map(|r| r[col]).collect();
            let lo = vals.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let mean = vals.iter().sum::<f64>() / (vals.len() as f64);
            let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (vals.len() as f64);
            (lo, hi, var)
        };
        let (t_lo, t_hi, _) = var_of(0);
        assert!(t_lo >= -1.96 - 1e-9 && t_hi <= 1.96 + 1e-9, "tnorm bounds ({t_lo}, {t_hi})");
        let (u_lo, u_hi, u_var) = var_of(1);
        assert!(u_lo >= -1.0 && u_hi <= 1.0 && (u_var - 1.0 / 3.0).abs() < 1e-3, "unif ({u_lo}, {u_hi}, var={u_var})");
        let (tr_lo, tr_hi, tr_var) = var_of(2);
        assert!(tr_lo >= -1.0 && tr_hi <= 1.0 && (tr_var - 1.0 / 6.0).abs() < 1e-3, "tri ({tr_lo}, {tr_hi}, var={tr_var})");
    }

    #[test]
    fn probit_factor_structural_sets_scale_loading_one() {
        // J=4, dim=1, structural=true, base=0, scale=1 => free loadings for rows 2 and 3
        let names = probit_cov_param_names(&ProbitCovSpec::Factor { dim: 1, structural: true }, 4, 0, 1);
        assert_eq!(names, vec!["/c1_3:_cons", "/c1_4:_cons"]);
        let cov = build_probit_cov_matrix(
            &ProbitCovSpec::Factor { dim: 1, structural: true },
            4, 0, 1, &[0.5, -0.4],
        );
        assert!((cov[0][0] - 1.0).abs() < 1e-12);
        assert!(cov[0][1].abs() < 1e-12 && cov[0][2].abs() < 1e-12 && cov[0][3].abs() < 1e-12);
        assert!((cov[1][1] - 2.0).abs() < 1e-12);
        assert!((cov[1][2] - 0.5).abs() < 1e-12);
        assert!((cov[1][3] + 0.4).abs() < 1e-12);
        assert!((cov[2][3] + 0.2).abs() < 1e-12);
    }

    #[test]
    fn mixlogit_metric_to_chol_rejects_negative_uncorrelated_sd() {
        let groups = vec![
            MixGroupSpec { dist: MixDist::Correlated, term_indices: vec![0, 1] },
            MixGroupSpec { dist: MixDist::Normal, term_indices: vec![2] },
        ];
        // cov_start = 0; [sd0, corr01, sd1, uncorr_sd]
        let phi_ok = [1.0, 0.2, 0.8, 0.0];
        assert!(mixlogit_metric_to_chol(&phi_ok, 0, &groups, MixCorrMetric::Correlation).is_some());
        let phi_pos = [1.0, 0.2, 0.8, 0.5];
        assert!(mixlogit_metric_to_chol(&phi_pos, 0, &groups, MixCorrMetric::Correlation).is_some());
        let phi_neg = [1.0, 0.2, 0.8, -0.1];
        assert!(mixlogit_metric_to_chol(&phi_neg, 0, &groups, MixCorrMetric::Correlation).is_none());
    }

    #[test]
    fn neg_hessian_from_grad_falls_back_to_onesided_at_boundary() {
        // ll(x) = -0.5 * (3 x0^2 + 2 x0 x1 + 5 x1^2), grad(x) = [-(3 x0 + x1), -(x0 + 5 x1)]
        // Domain restricted to x0 >= 0; at x = [0, 1], central diff fails for j = 0.
        let x = [0.0, 1.0];
        let nh = neg_hessian_from_grad(
            &x,
            |v| {
                if v[0] < 0.0 {
                    None
                } else {
                    Some(vec![-(3.0 * v[0] + v[1]), -(v[0] + 5.0 * v[1])])
                }
            },
            1e-5,
        );
        assert!((nh[0][0] - 3.0).abs() < 1e-6, "nh[0][0]={}", nh[0][0]);
        assert!((nh[0][1] - 1.0).abs() < 1e-6, "nh[0][1]={}", nh[0][1]);
        assert!((nh[1][0] - 1.0).abs() < 1e-6, "nh[1][0]={}", nh[1][0]);
        assert!((nh[1][1] - 5.0).abs() < 1e-6, "nh[1][1]={}", nh[1][1]);
    }
}
