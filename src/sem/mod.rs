#![allow(
    clippy::needless_range_loop,
    clippy::type_complexity,
    clippy::too_many_arguments
)]

pub(crate) mod sem_serde {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    use std::collections::HashMap;

    #[inline]
    fn enc_f64(v: f64) -> String {
        if v.is_nan() {
            "nan".to_string()
        } else {
            format!("{:016x}", v.to_bits())
        }
    }

    #[inline]
    fn dec_f64(s: &str) -> f64 {
        if s == "nan" || s == "missing" {
            f64::NAN
        } else {
            u64::from_str_radix(s, 16)
                .map(f64::from_bits)
                .unwrap_or(f64::NAN)
        }
    }

    pub mod f64_hex {
        use super::*;
        pub fn serialize<S: Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
            enc_f64(*v).serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
            let st = String::deserialize(d)?;
            Ok(dec_f64(&st))
        }
    }

    pub mod opt_f64_hex {
        use super::*;
        pub fn serialize<S: Serializer>(v: &Option<f64>, s: S) -> Result<S::Ok, S::Error> {
            match v {
                Some(x) => enc_f64(*x).serialize(s),
                None => "".serialize(s),
            }
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
            let st = String::deserialize(d)?;
            if st.is_empty() {
                Ok(None)
            } else {
                Ok(Some(dec_f64(&st)))
            }
        }
    }

    pub mod vec_f64_hex {
        use super::*;
        pub fn serialize<S: Serializer>(v: &[f64], s: S) -> Result<S::Ok, S::Error> {
            let enc: Vec<String> = v.iter().map(|&x| enc_f64(x)).collect();
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<f64>, D::Error> {
            let enc: Vec<String> = Vec::deserialize(d)?;
            Ok(enc.into_iter().map(|x| dec_f64(&x)).collect())
        }
    }

    pub mod vec_vec_f64_hex {
        use super::*;
        pub fn serialize<S: Serializer>(v: &[Vec<f64>], s: S) -> Result<S::Ok, S::Error> {
            let enc: Vec<Vec<String>> = v
                .iter()
                .map(|r| r.iter().map(|&x| enc_f64(x)).collect())
                .collect();
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Vec<f64>>, D::Error> {
            let enc: Vec<Vec<String>> = Vec::deserialize(d)?;
            Ok(enc
                .into_iter()
                .map(|r| r.into_iter().map(|x| dec_f64(&x)).collect())
                .collect())
        }
    }

    pub mod map_vec_opt_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(
            v: &HashMap<String, Vec<Option<f64>>>,
            s: S,
        ) -> Result<S::Ok, S::Error> {
            let enc: HashMap<String, Vec<String>> = v
                .iter()
                .map(|(k, vals)| {
                    let row = vals
                        .iter()
                        .map(|o| match o {
                            Some(x) => enc_f64(*x),
                            None => String::new(),
                        })
                        .collect();
                    (k.clone(), row)
                })
                .collect();
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(
            d: D,
        ) -> Result<HashMap<String, Vec<Option<f64>>>, D::Error> {
            let enc: HashMap<String, Vec<String>> = HashMap::deserialize(d)?;
            Ok(enc
                .into_iter()
                .map(|(k, vals)| {
                    let row = vals
                        .into_iter()
                        .map(|st| if st.is_empty() { None } else { Some(dec_f64(&st)) })
                        .collect();
                    (k, row)
                })
                .collect())
        }
    }

    pub mod map_map_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(
            v: &HashMap<String, HashMap<String, f64>>,
            s: S,
        ) -> Result<S::Ok, S::Error> {
            let enc: HashMap<String, HashMap<String, String>> = v
                .iter()
                .map(|(k, inner)| {
                    let m = inner.iter().map(|(ik, &val)| (ik.clone(), enc_f64(val))).collect();
                    (k.clone(), m)
                })
                .collect();
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(
            d: D,
        ) -> Result<HashMap<String, HashMap<String, f64>>, D::Error> {
            let enc: HashMap<String, HashMap<String, String>> = HashMap::deserialize(d)?;
            Ok(enc
                .into_iter()
                .map(|(k, inner)| {
                    let m = inner.into_iter().map(|(ik, val)| (ik, dec_f64(&val))).collect();
                    (k, m)
                })
                .collect())
        }
    }

    pub mod pair_map_usize {
        use super::*;
        pub fn serialize<S: Serializer>(
            v: &HashMap<(String, String), usize>,
            s: S,
        ) -> Result<S::Ok, S::Error> {
            let enc: Vec<(String, String, usize)> = v
                .iter()
                .map(|((a, b), &idx)| (a.clone(), b.clone(), idx))
                .collect();
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(
            d: D,
        ) -> Result<HashMap<(String, String), usize>, D::Error> {
            let enc: Vec<(String, String, usize)> = Vec::deserialize(d)?;
            Ok(enc.into_iter().map(|(a, b, idx)| ((a, b), idx)).collect())
        }
    }

    pub mod opt_svy_info {
        use super::*;
        pub fn serialize<S: Serializer>(
            v: &Option<(usize, usize, f64, usize)>,
            s: S,
        ) -> Result<S::Ok, S::Error> {
            let enc = v.map(|(a, b, c, d)| (a, b, enc_f64(c), d));
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(
            d: D,
        ) -> Result<Option<(usize, usize, f64, usize)>, D::Error> {
            let enc: Option<(usize, usize, String, usize)> = Option::deserialize(d)?;
            Ok(enc.map(|(a, b, c, d)| (a, b, dec_f64(&c), d)))
        }
    }

    pub mod opt_u64_str {
        use super::*;
        pub fn serialize<S: Serializer>(v: &Option<u64>, s: S) -> Result<S::Ok, S::Error> {
            let enc = v.map(|x| x.to_string());
            enc.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<u64>, D::Error> {
            let enc: Option<String> = Option::deserialize(d)?;
            Ok(enc.and_then(|st| st.parse::<u64>().ok()))
        }
    }
}

pub mod gsem_engine;
pub mod gsem_postest;
pub mod linear_engine;
pub mod parser;
pub mod sem_postest;
pub mod ssd;

use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SemMethod {
    Ml,
    Mlmv,
    Adf,
}

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum SemVce {
    Oim,
    Eim,
    Opg,
    Robust,
    Cluster(String),
    Sbentler,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum IntMethod {
    Mvaghermite,
    Ghermite,
    Laplace,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum CovStructureKind {
    Unstructured,
    Diagonal,
    Identity,
    Exchangeable,
    Zero,
    Pattern(usize),
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum ParamConstraint {
    Free,
    Fixed(#[serde(with = "sem_serde::f64_hex")] f64),
    Named(String),
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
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
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub init: Option<f64>,
    /// Optional group or class selector override
    pub selector: Option<String>,
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub enum GsemFamily {
    Gaussian,
    Bernoulli,
    Binomial {
        trials: Option<String>,
        #[serde(default, with = "sem_serde::opt_f64_hex")]
        count: Option<f64>,
    },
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

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum GsemLink {
    Identity,
    Log,
    Logit,
    Probit,
    Cloglog,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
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
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub cons_init: Option<f64>,
    pub base_outcome: Option<i64>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct CovSpec {
    pub var1: String,
    pub var2: String,
    pub constraint: ParamConstraint,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub init: Option<f64>,
    pub selector: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct VarSpec {
    pub var: String,
    pub constraint: ParamConstraint,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub init: Option<f64>,
    pub selector: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MeanSpec {
    pub var: String,
    pub constraint: ParamConstraint,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub init: Option<f64>,
    pub selector: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct CovStructureSpec {
    pub target: String,
    pub structure: CovStructureKind,
    pub selector: Option<String>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ReliabilitySpec {
    pub var: String,
    #[serde(with = "sem_serde::f64_hex")]
    pub reliability: f64,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct LclassSpec {
    pub name: String,
    pub n_classes: usize,
    pub base_class: Option<usize>,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub struct StartValuesSpec {
    pub method: String,
    pub classid_var: Option<String>,
    pub draws: Option<usize>,
    #[serde(default, with = "sem_serde::opt_u64_str")]
    pub seed: Option<u64>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub jitter: Option<f64>,
}

#[derive(Debug, Clone, Default, serde::Serialize, serde::Deserialize)]
pub struct EmOptsSpec {
    pub iterate: Option<usize>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub tolerance: Option<f64>,
    pub log: bool,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub tolerance: Option<f64>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub ltolerance: Option<f64>,
    pub nonrtolerance: bool,
    pub svy: bool,
    pub svy_vce_explicit: bool,
    pub if_expr: Option<String>,
    pub in_range: Option<String>,
    pub weight: Option<(crate::regression::WeightKind, String)>,
    #[serde(with = "sem_serde::f64_hex")]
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
            svy_vce_explicit: false,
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
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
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

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub fixed_val: Option<f64>,
    pub cns_label: Option<String>,
    pub lhs_var: String,
    pub rhs_var: String,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct SemGroupData {
    pub group_id: i64,
    pub group_label: String,
    pub n_obs: usize,
    #[serde(with = "sem_serde::f64_hex")]
    pub w_sum: f64,
    pub has_means: bool,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub means: Vec<f64>,
    /// ML covariance matrix (1/N divisor) in observed var order
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub cov_ml: Vec<Vec<f64>>,
    /// Unbiased covariance matrix (1/(N-1) divisor) in observed var order
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub cov_unbiased: Vec<Vec<f64>>,
    /// Fourth-order moments / ADF weight matrix if method(adf) or vce(sbentler)
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub raw_rows: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub row_weights: Vec<f64>,
    pub row_clusters: Vec<i64>,
    /// Original dataset row indices in estimation sample
    pub sample_indices: Vec<usize>,
    /// MLMV missingness patterns (obs indices, n_m, means_m, cov_ml_m)
    pub mlmv_patterns: Vec<MlmvPattern>,
    pub is_ssd: bool,
    pub is_corr_only: bool,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct MlmvPattern {
    pub obs_cols: Vec<usize>,
    pub n_obs: usize,
    #[serde(with = "sem_serde::f64_hex")]
    pub w_sum: f64,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub means: Vec<f64>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub cov_ml: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub raw_rows: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub row_weights: Vec<f64>,
    pub sample_indices: Vec<usize>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct SemGroupMatrices {
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub beta: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub gamma: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub psi: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub phi: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub alpha: Vec<f64>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub kappa: Vec<f64>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub sigma: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub mu: Vec<f64>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub theta: Vec<f64>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub vce_mat: Vec<Vec<f64>>,
    #[serde(default, with = "sem_serde::vec_vec_f64_hex")]
    pub v_modelbased: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub theta_std: Vec<f64>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub vce_std: Vec<Vec<f64>>,
    #[serde(default, with = "sem_serde::vec_f64_hex")]
    pub gradient: Vec<f64>,
    /// Reparameterization theta = T * free + c
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub t_mat: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub c_vec: Vec<f64>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub free_theta: Vec<f64>,
    /// Group implied matrices at optimum
    pub group_mats: Vec<SemGroupMatrices>,
    /// OIM Hessian (in full theta space, and free space)
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub info_free: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub info_full: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub eim_full: Vec<Vec<f64>>,
    pub n_total: usize,
    pub n_free: usize,
    pub rank: usize,
    #[serde(default)]
    pub n_clust: Option<usize>,
    #[serde(default)]
    pub n_missing: usize,
    #[serde(with = "sem_serde::f64_hex")]
    pub ll: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub ll_s: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub ll_b: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub chi2_ms: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub df_ms: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub p_ms: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub chi2_bs: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub df_bs: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub p_bs: f64,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub chi2_ms_sb: Option<f64>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub p_ms_sb: Option<f64>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub chi2_bs_sb: Option<f64>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub p_bs_sb: Option<f64>,
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub c_sb: Option<f64>,
    #[serde(with = "sem_serde::f64_hex")]
    pub cd: f64,
    #[serde(with = "sem_serde::f64_hex")]
    pub critvalue: f64,
    #[serde(default, with = "sem_serde::f64_hex")]
    pub df_b: f64,
    #[serde(default, with = "sem_serde::f64_hex")]
    pub df_s: f64,
    #[serde(default, with = "sem_serde::f64_hex")]
    pub critvalue_b: f64,
    #[serde(default, with = "sem_serde::f64_hex")]
    pub critvalue_s: f64,
    pub iterations: usize,
    pub converged: bool,
    pub mean_structure: bool,
    pub is_ssd: bool,
    pub e_sample: Vec<bool>,
    pub cns_notes: Vec<String>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub cns_mat: Vec<Vec<f64>>,
    #[serde(default, with = "sem_serde::opt_svy_info")]
    pub svy_info: Option<(usize, usize, f64, usize)>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub init: Option<f64>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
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
    #[serde(default, with = "sem_serde::opt_f64_hex")]
    pub fixed_val: Option<f64>,
    pub class_idx: Option<usize>,
    pub group_idx: Option<usize>,
    pub target_var: String,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct GsemFitResult {
    pub spec: SemModelSpec,
    pub endog: Vec<GsemEndogSpec>,
    pub latents: Vec<GsemLatentSpec>,
    /// Latent or observed Gaussian error covariance pairs
    pub cov_pairs: Vec<(String, String, usize)>,
    pub params: Vec<GsemParamMeta>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub theta: Vec<f64>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub vce_mat: Vec<Vec<f64>>,
    #[serde(default, with = "sem_serde::vec_vec_f64_hex")]
    pub v_modelbased: Vec<Vec<f64>>,
    #[serde(default, with = "sem_serde::vec_f64_hex")]
    pub gradient: Vec<f64>,
    #[serde(default, with = "sem_serde::vec_vec_f64_hex")]
    pub cns_mat: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub t_mat: Vec<Vec<f64>>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub c_vec: Vec<f64>,
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub free_theta: Vec<f64>,
    pub n_obs: usize,
    #[serde(default)]
    pub n_clust: Option<usize>,
    pub n_groups: usize,
    pub group_var: Option<String>,
    pub group_levels: Vec<i64>,
    pub group_labels: Vec<String>,
    pub n_classes: usize,
    pub lclass_name: Option<String>,
    /// Per-class prior probabilities (marginal mean over sample)
    #[serde(with = "sem_serde::vec_f64_hex")]
    pub class_probs: Vec<f64>,
    /// Per-observation posterior class responsibilities (n_obs x n_classes)
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub class_posteriors: Vec<Vec<f64>>,
    /// Per-observation prior class probabilities (n_obs x n_classes)
    #[serde(with = "sem_serde::vec_vec_f64_hex")]
    pub class_priors: Vec<Vec<f64>>,
    /// Estimated cluster-level empirical Bayes means & modes: latent_full_name -> (cluster_id -> val)
    #[serde(with = "sem_serde::map_map_f64")]
    pub eb_means: HashMap<String, HashMap<String, f64>>,
    #[serde(with = "sem_serde::map_map_f64")]
    pub eb_modes: HashMap<String, HashMap<String, f64>>,
    /// Sample indices corresponding to row i in estimation sample
    pub sample_indices: Vec<usize>,
    pub e_sample: Vec<bool>,
    #[serde(with = "sem_serde::f64_hex")]
    pub ll: f64,
    pub iterations: usize,
    pub converged: bool,
    pub intmethod: IntMethod,
    pub intpoints: usize,
    pub eq_nobs: Vec<(String, usize)>,
    /// Stored raw numeric data snapshot for postestimation predict/margins/lcmean/lcgof
    #[serde(with = "sem_serde::map_vec_opt_f64")]
    pub var_data: HashMap<String, Vec<Option<f64>>>,
    /// For class membership equations `(C <- x1 x2)`
    pub class_rhs: Vec<GsemRhsDesignTerm>,
    /// Number of parameters in class membership equations
    pub has_class_covs: bool,
    /// Latent profile error covariance indices
    pub lpa_unstructured: bool,
    pub param_map: HashMap<String, usize>,
    #[serde(with = "sem_serde::pair_map_usize")]
    pub cov_indices: HashMap<(String, String), usize>,
    #[serde(default, with = "sem_serde::opt_svy_info")]
    pub svy_info: Option<(usize, usize, f64, usize)>,
    #[serde(default, with = "sem_serde::vec_f64_hex")]
    pub obs_weights: Vec<f64>,
    #[serde(default, with = "sem_serde::vec_vec_f64_hex")]
    pub obs_scores_free: Vec<Vec<f64>>,
    #[serde(default, with = "sem_serde::vec_vec_f64_hex")]
    pub a_inv_free: Vec<Vec<f64>>,
}

impl GsemFitResult {
    /// True when the model was estimated with frequency weights (`[fw=w]`).
    pub fn is_fweight(&self) -> bool {
        matches!(
            self.spec.weight,
            Some((crate::regression::WeightKind::FWeight, _))
        )
    }

    /// Reported sample size: sum of frequency weights under `[fw=w]`, else row count.
    pub fn effective_n_obs(&self) -> f64 {
        if self.is_fweight() {
            self.obs_weights.iter().sum::<f64>().round()
        } else {
            self.n_obs as f64
        }
    }
}

#[derive(Debug, Clone)]
pub struct SvySemDesign {
    pub psu_ids: Vec<i64>,
    pub strata_ids: Vec<i64>,
    pub weights: Vec<f64>,
    pub subpop_mask: Option<Vec<bool>>,
    /// Deduplicated `(stratum, psu)` pairs across the full design (including out-of-subpop PSUs).
    pub design_psus: Vec<(i64, i64)>,
}

#[derive(Debug, Clone)]
pub struct GsemPredictOpts {
    pub mode: String,
    pub storage_type: dta::stata::dta::variable_type::VariableType,
    pub targets: Vec<String>,
    pub outcome: Option<String>,
    pub class_idx: Option<usize>,
    pub fixedonly: bool,
    pub pred_mask: Vec<bool>,
}

/// Compute Taylor-linearized survey sandwich VCE in free parameter space:
/// `V = V_oim * (sum_h factor_h * sum_c (z_hc - zbar_h)(z_hc - zbar_h)') * V_oim`.
pub fn compute_svy_linearized_vce(
    v_free_oim: &[Vec<f64>],
    obs_scores_free: &[Vec<f64>],
    strata: &[i64],
    psus: &[i64],
    design_psus: &[(i64, i64)],
) -> Vec<Vec<f64>> {
    let nf = v_free_oim.len();
    if nf == 0 || (obs_scores_free.is_empty() && design_psus.is_empty()) {
        return vec![vec![0.0; nf]; nf];
    }
    let mut psu_scores: HashMap<(i64, i64), Vec<f64>> = HashMap::new();
    // Pre-populate zero score vectors for all full-design PSUs so out-of-subpopulation
    // PSUs and strata still contribute to n_h, n_h/(n_h-1), and zbar_h.
    for &(h, c) in design_psus {
        psu_scores.entry((h, c)).or_insert_with(|| vec![0.0; nf]);
    }
    for (i, sc) in obs_scores_free.iter().enumerate() {
        let h = strata.get(i).copied().unwrap_or(1);
        let c = psus.get(i).copied().unwrap_or(i as i64);
        let entry = psu_scores.entry((h, c)).or_insert_with(|| vec![0.0; nf]);
        for j in 0..nf {
            entry[j] += sc[j];
        }
    }
    let mut by_stratum: HashMap<i64, Vec<Vec<f64>>> = HashMap::new();
    let mut total_mean = vec![0.0; nf];
    let mut total_psus = 0usize;
    for ((h, _), z) in psu_scores {
        for j in 0..nf {
            total_mean[j] += z[j];
        }
        total_psus += 1;
        by_stratum.entry(h).or_default().push(z);
    }
    if total_psus > 0 {
        for v in &mut total_mean {
            *v /= total_psus as f64;
        }
    }
    let mut meat = vec![vec![0.0; nf]; nf];
    for zs in by_stratum.values() {
        let nh = zs.len();
        if nh > 1 {
            let mut mean_h = vec![0.0; nf];
            for z in zs {
                for j in 0..nf {
                    mean_h[j] += z[j];
                }
            }
            for v in &mut mean_h {
                *v /= nh as f64;
            }
            let factor = nh as f64 / (nh as f64 - 1.0);
            for z in zs {
                for i in 0..nf {
                    let di = z[i] - mean_h[i];
                    for j in 0..nf {
                        meat[i][j] += factor * di * (z[j] - mean_h[j]);
                    }
                }
            }
        } else if nh == 1 {
            let z = &zs[0];
            for i in 0..nf {
                let di = z[i] - total_mean[i];
                for j in 0..nf {
                    meat[i][j] += di * (z[j] - total_mean[j]);
                }
            }
        }
    }
    let mut vm = vec![vec![0.0; nf]; nf];
    for i in 0..nf {
        for j in 0..nf {
            let mut s = 0.0;
            for k in 0..nf {
                s += v_free_oim[i][k] * meat[k][j];
            }
            vm[i][j] = s;
        }
    }
    let mut out = vec![vec![0.0; nf]; nf];
    for i in 0..nf {
        for j in 0..nf {
            let mut s = 0.0;
            for k in 0..nf {
                s += vm[i][k] * v_free_oim[j][k];
            }
            out[i][j] = s;
        }
    }
    out
}
