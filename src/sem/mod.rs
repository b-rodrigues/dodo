#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::too_many_arguments,
    dead_code
)]

pub mod gsem_engine;
pub mod gsem_postest;
pub mod linear_engine;
pub mod parser;
pub mod sem_postest;
pub mod ssd;

use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SemMethod {
    Ml,
    Mlmv,
    Adf,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SemVce {
    Oim,
    Eim,
    Opg,
    Robust,
    Cluster(String),
    Sbentler,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntMethod {
    Mvaghermite,
    Ghermite,
    Laplace,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CovStructureKind {
    Unstructured,
    Diagonal,
    Identity,
    Exchangeable,
    Zero,
    Pattern(usize),
}

#[derive(Debug, Clone, PartialEq)]
pub enum ParamConstraint {
    Free,
    Fixed(f64),
    Named(String),
}

#[derive(Debug, Clone, PartialEq)]
pub struct RhsTerm {
    /// Raw variable or factor-variable expression (e.g., "x", "1.u#c.x", "M1[id]", "1.u#M2[id]")
    pub raw: String,
    /// Base variable / latent name if simple or multilevel
    pub name: String,
    /// Multilevel nesting spec if present, e.g. Some("id") or Some("nation>region")
    pub level: Option<String>,
    /// Factor variable prefix / interaction parts if any
    pub is_factor: bool,
    /// Optional fixed value or named equality constraint (@# or @name)
    pub constraint: ParamConstraint,
    /// Optional starting value init(#)
    pub init: Option<f64>,
    /// Optional group or class selector override
    pub selector: Option<String>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum GsemFamily {
    Gaussian,
    Bernoulli,
    Binomial { trials: Option<String>, count: Option<f64> },
    Ordinal,
    Multinomial,
    Poisson,
    Nbinomial { mean_disp: bool },
    Gamma,
    Beta,
    Pointmass,
    Exponential,
    Weibull,
    Loglogistic,
    Lognormal,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GsemLink {
    Identity,
    Log,
    Logit,
    Probit,
    Cloglog,
}

#[derive(Debug, Clone, Default)]
pub struct EqFamilyOptions {
    pub family: Option<GsemFamily>,
    pub link: Option<GsemLink>,
    pub exposure: Option<String>,
    pub offset: Option<String>,
    pub lcensored: Option<String>,
    pub rcensored: Option<String>,
    pub udepvar: Option<String>,
    pub failure: Option<String>,
    pub ltruncated: Option<String>,
    pub aft: bool,
    pub ph: bool,
    pub noconstant: bool,
    pub cons_constraint: Option<ParamConstraint>,
    pub cons_init: Option<f64>,
    pub base_outcome: Option<i64>,
}

#[derive(Debug, Clone)]
pub struct PathSpec {
    /// Optional class/group prefix like `1:` or `2:` before `(lhs <- rhs)`
    pub selector: Option<String>,
    /// Target variables (LHS of `<-`, RHS of `->`)
    pub lhs: Vec<String>,
    /// Multilevel spec for LHS if LHS is a latent variable like `M1[id]`
    pub lhs_levels: HashMap<String, String>,
    /// Predictors (RHS of `<-`, LHS of `->`)
    pub rhs: Vec<RhsTerm>,
    /// Per-path options (family, link, noconstant, exposure, censoring, survival, etc.)
    pub opts: EqFamilyOptions,
}

#[derive(Debug, Clone)]
pub struct CovSpec {
    pub var1: String,
    pub var2: String,
    pub constraint: ParamConstraint,
    pub init: Option<f64>,
    pub selector: Option<String>,
}

#[derive(Debug, Clone)]
pub struct VarSpec {
    pub var: String,
    pub constraint: ParamConstraint,
    pub init: Option<f64>,
    pub selector: Option<String>,
}

#[derive(Debug, Clone)]
pub struct MeanSpec {
    pub var: String,
    pub constraint: ParamConstraint,
    pub init: Option<f64>,
    pub selector: Option<String>,
}

#[derive(Debug, Clone)]
pub struct CovStructureSpec {
    pub target: String,
    pub structure: CovStructureKind,
    pub selector: Option<String>,
}

#[derive(Debug, Clone)]
pub struct ReliabilitySpec {
    pub var: String,
    pub reliability: f64,
}

#[derive(Debug, Clone)]
pub struct LclassSpec {
    pub name: String,
    pub n_classes: usize,
    pub base_class: Option<usize>,
}

#[derive(Debug, Clone, Default)]
pub struct StartValuesSpec {
    pub method: String,
    pub classid_var: Option<String>,
    pub draws: Option<usize>,
    pub seed: Option<u64>,
    pub jitter: Option<f64>,
}

#[derive(Debug, Clone, Default)]
pub struct EmOptsSpec {
    pub iterate: Option<usize>,
    pub tolerance: Option<f64>,
    pub log: bool,
}

#[derive(Debug, Clone)]
pub struct SemModelSpec {
    pub is_gsem: bool,
    pub is_replay: bool,
    pub paths: Vec<PathSpec>,
    pub latent_vars: Vec<String>,
    pub cov_specs: Vec<CovSpec>,
    pub var_specs: Vec<VarSpec>,
    pub mean_specs: Vec<MeanSpec>,
    pub cov_structures: Vec<CovStructureSpec>,
    pub reliability_specs: Vec<ReliabilitySpec>,
    pub constraint_ids: Vec<i64>,
    pub global_eq_opts: EqFamilyOptions,
    pub group_var: Option<String>,
    pub ginvariant: Option<Vec<String>>,
    pub lclass: Vec<LclassSpec>,
    pub lcinvariant: Option<Vec<String>>,
    pub method: SemMethod,
    pub vce: SemVce,
    pub xconditional: bool,
    pub nocapslatent: bool,
    pub noanchor: bool,
    pub nomes: bool,
    pub nomeans: bool,
    pub noxconditional_explicit: bool,
    pub xconditional_explicit: bool,
    pub listwise: bool,
    pub nm1: bool,
    pub select_groups: Vec<i64>,
    pub from_spec: Option<String>,
    pub noestimate: bool,
    pub standardized: bool,
    pub byparm: bool,
    pub coeflegend: bool,
    pub eform: bool,
    pub intmethod: IntMethod,
    pub intpoints: Option<usize>,
    pub startvalues: StartValuesSpec,
    pub emopts: EmOptsSpec,
    pub iterate: Option<usize>,
    pub tolerance: Option<f64>,
    pub ltolerance: Option<f64>,
    pub nonrtolerance: bool,
    pub svy: bool,
    pub if_expr: Option<String>,
    pub in_range: Option<String>,
    pub weight: Option<(crate::regression::WeightKind, String)>,
    pub level: f64,
    pub noheader: bool,
    pub nofootnote: bool,
    pub nocnsreport: bool,
    pub nodescribe: bool,
    pub notable: bool,
    pub nolog: bool,
    pub allmissing: bool,
}

impl Default for SemModelSpec {
    fn default() -> Self {
        Self {
            is_gsem: false,
            is_replay: false,
            paths: Vec::new(),
            latent_vars: Vec::new(),
            cov_specs: Vec::new(),
            var_specs: Vec::new(),
            mean_specs: Vec::new(),
            cov_structures: Vec::new(),
            reliability_specs: Vec::new(),
            constraint_ids: Vec::new(),
            global_eq_opts: EqFamilyOptions::default(),
            group_var: None,
            ginvariant: None,
            lclass: Vec::new(),
            lcinvariant: None,
            method: SemMethod::Ml,
            vce: SemVce::Oim,
            xconditional: true,
            nocapslatent: false,
            noanchor: false,
            nomes: false,
            nomeans: false,
            noxconditional_explicit: false,
            xconditional_explicit: false,
            listwise: false,
            nm1: false,
            select_groups: Vec::new(),
            from_spec: None,
            noestimate: false,
            standardized: false,
            byparm: false,
            coeflegend: false,
            eform: false,
            intmethod: IntMethod::Mvaghermite,
            intpoints: None,
            startvalues: StartValuesSpec::default(),
            emopts: EmOptsSpec::default(),
            iterate: None,
            tolerance: None,
            ltolerance: None,
            nonrtolerance: false,
            svy: false,
            if_expr: None,
            in_range: None,
            weight: None,
            level: 95.0,
            noheader: false,
            nofootnote: false,
            nocnsreport: false,
            nodescribe: false,
            notable: false,
            nolog: false,
            allmissing: false,
        }
    }
}

/// Classification of a parameter in a linear SEM model (used for display,
/// `ginvariant`, `standardized`, and `estat` subcommands).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SemParamKind {
    MeasurementCoef,
    StructuralCoef,
    MeasurementCons,
    StructuralCons,
    ExogMean,
    MeasErrVar,
    StructErrVar,
    ExogVar,
    MeasErrCov,
    StructErrCov,
    ExogCov,
}

#[derive(Debug, Clone)]
pub struct SemParamMeta {
    pub name: String,
    pub eq: String,
    pub col: String,
    pub kind: SemParamKind,
    pub group: usize,
    /// Matrix coordinate in Bentler-Weeks parameterization
    pub row_idx: usize,
    pub col_idx: usize,
    pub is_fixed: bool,
    pub fixed_val: Option<f64>,
    pub cns_label: Option<String>,
    pub lhs_var: String,
    pub rhs_var: String,
}

#[derive(Debug, Clone)]
pub struct SemGroupData {
    pub group_id: i64,
    pub group_label: String,
    pub n_obs: usize,
    pub w_sum: f64,
    pub has_means: bool,
    pub means: Vec<f64>,
    /// ML covariance matrix (1/N divisor) in observed var order
    pub cov_ml: Vec<Vec<f64>>,
    /// Unbiased covariance matrix (1/(N-1) divisor) in observed var order
    pub cov_unbiased: Vec<Vec<f64>>,
    /// Fourth-order moments / ADF weight matrix if method(adf) or vce(sbentler)
    pub raw_rows: Vec<Vec<f64>>,
    pub row_weights: Vec<f64>,
    pub row_clusters: Vec<i64>,
    /// Original dataset row indices in estimation sample
    pub sample_indices: Vec<usize>,
    /// MLMV missingness patterns (obs indices, n_m, means_m, cov_ml_m)
    pub mlmv_patterns: Vec<MlmvPattern>,
    pub is_ssd: bool,
    pub is_corr_only: bool,
}

#[derive(Debug, Clone)]
pub struct MlmvPattern {
    pub obs_cols: Vec<usize>,
    pub n_obs: usize,
    pub w_sum: f64,
    pub means: Vec<f64>,
    pub cov_ml: Vec<Vec<f64>>,
    pub raw_rows: Vec<Vec<f64>>,
    pub row_weights: Vec<f64>,
    pub sample_indices: Vec<usize>,
}

#[derive(Debug, Clone)]
pub struct SemGroupMatrices {
    pub beta: Vec<Vec<f64>>,
    pub gamma: Vec<Vec<f64>>,
    pub psi: Vec<Vec<f64>>,
    pub phi: Vec<Vec<f64>>,
    pub alpha: Vec<f64>,
    pub kappa: Vec<f64>,
    pub sigma: Vec<Vec<f64>>,
    pub mu: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct SemFitResult {
    pub spec: SemModelSpec,
    /// Observed endogenous vars
    pub oy_vars: Vec<String>,
    /// Observed exogenous vars
    pub ox_vars: Vec<String>,
    /// Latent endogenous vars
    pub ly_vars: Vec<String>,
    /// Latent exogenous vars
    pub lx_vars: Vec<String>,
    /// Combined observed vars = [oy_vars, ox_vars]
    pub obs_vars: Vec<String>,
    /// Combined endogenous vars = [oy_vars, ly_vars]
    pub endog_vars: Vec<String>,
    /// Combined exogenous vars = [ox_vars, lx_vars]
    pub exog_vars: Vec<String>,
    pub groups: Vec<SemGroupData>,
    pub params: Vec<SemParamMeta>,
    pub theta: Vec<f64>,
    pub vce_mat: Vec<Vec<f64>>,
    pub theta_std: Vec<f64>,
    pub vce_std: Vec<Vec<f64>>,
    /// Reparameterization theta = T * free + c
    pub t_mat: Vec<Vec<f64>>,
    pub c_vec: Vec<f64>,
    pub free_theta: Vec<f64>,
    /// Group implied matrices at optimum
    pub group_mats: Vec<SemGroupMatrices>,
    /// OIM Hessian (in full theta space, and free space)
    pub info_free: Vec<Vec<f64>>,
    pub info_full: Vec<Vec<f64>>,
    pub eim_full: Vec<Vec<f64>>,
    pub n_total: usize,
    pub n_free: usize,
    pub rank: usize,
    pub ll: f64,
    pub ll_s: f64,
    pub ll_b: f64,
    pub chi2_ms: f64,
    pub df_ms: f64,
    pub p_ms: f64,
    pub chi2_bs: f64,
    pub df_bs: f64,
    pub p_bs: f64,
    pub chi2_ms_sb: Option<f64>,
    pub p_ms_sb: Option<f64>,
    pub chi2_bs_sb: Option<f64>,
    pub p_bs_sb: Option<f64>,
    pub c_sb: Option<f64>,
    pub cd: f64,
    pub critvalue: f64,
    pub iterations: usize,
    pub converged: bool,
    pub mean_structure: bool,
    pub is_ssd: bool,
    pub e_sample: Vec<bool>,
    pub cns_notes: Vec<String>,
    pub cns_mat: Vec<Vec<f64>>,
}

#[derive(Debug, Clone)]
pub struct GsemEndogSpec {
    pub var: String,
    pub family: GsemFamily,
    pub link: GsemLink,
    pub is_latent: bool,
    pub level: Option<String>,
    pub rhs_terms: Vec<GsemRhsDesignTerm>,
    pub noconstant: bool,
    pub exposure: Option<String>,
    pub offset: Option<String>,
    pub lcensored: Option<String>,
    pub rcensored: Option<String>,
    pub udepvar: Option<String>,
    pub failure: Option<String>,
    pub ltruncated: Option<String>,
    pub aft: bool,
    pub base_outcome: i64,
    /// Distinct ordered/multinomial outcome values
    pub outcome_levels: Vec<i64>,
    /// Number of non-base outcomes (for mlogit) or cutpoints (for ordinal)
    pub n_cuts_or_eqs: usize,
    pub selector: Option<String>,
}

#[derive(Debug, Clone)]
pub struct GsemRhsDesignTerm {
    pub label: String,
    pub raw: String,
    pub is_latent: bool,
    pub latent_name: Option<String>,
    pub latent_level: Option<String>,
    /// For factor variables: optional categorical variable & level match
    pub factor_conditions: Vec<(String, i64)>,
    /// Continuous variable names to multiply together
    pub cont_vars: Vec<String>,
    pub is_base_zero: bool,
    pub constraint: ParamConstraint,
    pub init: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct GsemLatentSpec {
    pub name: String,
    pub full_name: String,
    pub level: Option<String>,
    /// Nested level parts, e.g. ["nation", "region"] for `M2[nation>region]`
    pub level_parts: Vec<String>,
    /// Distinct cluster IDs in estimation sample (for multilevel)
    pub cluster_values: Vec<String>,
    /// Index in the latent vector for its level
    pub latent_idx: usize,
    /// Structural predictors (for latent endogenous like MIMIC or mediation)
    pub rhs_terms: Vec<GsemRhsDesignTerm>,
    /// Whether variance is fixed (e.g. var(L@1))
    pub var_constraint: ParamConstraint,
}

#[derive(Debug, Clone)]
pub struct GsemParamMeta {
    pub name: String,
    pub eq: String,
    pub col: String,
    pub is_aux: bool,
    pub is_var: bool,
    pub is_cov: bool,
    pub is_cut: bool,
    pub is_cons: bool,
    pub is_fixed: bool,
    pub fixed_val: Option<f64>,
    pub class_idx: Option<usize>,
    pub group_idx: Option<usize>,
    pub target_var: String,
}

#[derive(Debug, Clone)]
pub struct GsemFitResult {
    pub spec: SemModelSpec,
    pub endog: Vec<GsemEndogSpec>,
    pub latents: Vec<GsemLatentSpec>,
    /// Latent error covariance pairs (e.y1, e.y2) or (M1[id], M2[id])
    pub cov_pairs: Vec<(String, String, usize)>,
    pub params: Vec<GsemParamMeta>,
    pub theta: Vec<f64>,
    pub vce_mat: Vec<Vec<f64>>,
    pub t_mat: Vec<Vec<f64>>,
    pub c_vec: Vec<f64>,
    pub free_theta: Vec<f64>,
    pub n_obs: usize,
    pub n_groups: usize,
    pub group_var: Option<String>,
    pub group_levels: Vec<i64>,
    pub group_labels: Vec<String>,
    pub n_classes: usize,
    pub lclass_name: Option<String>,
    /// Per-class prior probabilities (marginal mean over sample)
    pub class_probs: Vec<f64>,
    /// Per-observation posterior class responsibilities (n_obs x n_classes)
    pub class_posteriors: Vec<Vec<f64>>,
    /// Per-observation prior class probabilities (n_obs x n_classes)
    pub class_priors: Vec<Vec<f64>>,
    /// Estimated cluster-level empirical Bayes means & modes: latent_full_name -> (cluster_id -> val)
    pub eb_means: HashMap<String, HashMap<String, f64>>,
    pub eb_modes: HashMap<String, HashMap<String, f64>>,
    pub eb_se: HashMap<String, HashMap<String, f64>>,
    /// Sample indices corresponding to row i in estimation sample
    pub sample_indices: Vec<usize>,
    pub e_sample: Vec<bool>,
    pub ll: f64,
    pub iterations: usize,
    pub converged: bool,
    pub intmethod: IntMethod,
    pub intpoints: usize,
    pub eq_nobs: Vec<(String, usize)>,
    /// Stored raw numeric data snapshot for postestimation predict/margins/lcmean/lcgof
    pub var_data: HashMap<String, Vec<Option<f64>>>,
    pub str_data: HashMap<String, Vec<String>>,
    /// For class membership equations `(C <- x1 x2)`
    pub class_rhs: Vec<GsemRhsDesignTerm>,
    /// Number of parameters in class membership equations
    pub has_class_covs: bool,
    /// Latent profile error covariance indices
    pub lpa_unstructured: bool,
    pub param_map: HashMap<String, usize>,
    pub cov_indices: HashMap<(String, String), usize>,
}

/// Convert a parameter value from `e(b)` name lookup safely.
pub fn find_param_idx(names: &[String], target: &str) -> Option<usize> {
    names.iter().position(|n| n == target)
}
