//! Finite Mixture Models (`[FMM]`) numerical engine.
//!
//! Supports all 18 Stata 19 `fmm:` component models plus `pointmass`, standard
//! and hybrid component-specific specifications, `lcinvariant()`, linear
//! constraints via nullspace projection, all `startvalues()` strategies, EM
//! refinement, covariate-scaled modified Newton-Raphson / BFGS marginal MLE,
//! OIM/OPG/robust/cluster variance estimation, analytical/numerical delta-method
//! helpers, and Vuong–Lo–Mendell–Rubin / LMR-adjusted tests via Imhof's
//! characteristic-function quadrature.

#![allow(clippy::needless_range_loop)]

use std::collections::HashMap;
use std::f64::consts::PI;

use crate::distributions::{gammaptail, ibetatail};
use crate::output::println;
use crate::regression::{
    digamma, inv_mills, invert_matrix, jacobi_eigen_symmetric, ln_gamma, ln_normal_cdf, normal_cdf,
    solve_linear_system, solve_ols_qr, DesignTerm, VceMode,
};
use crate::rng::Mt64;

mod serde_float {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    #[derive(Serialize, Deserialize)]
    #[serde(untagged)]
    enum Repr {
        Num(f64),
        Tag(String),
    }

    fn from_repr(r: Repr) -> Result<f64, String> {
        match r {
            Repr::Num(v) => Ok(v),
            Repr::Tag(s) => match s.as_str() {
                "NaN" => Ok(f64::NAN),
                "Inf" => Ok(f64::INFINITY),
                "-Inf" => Ok(f64::NEG_INFINITY),
                other => Err(format!("invalid float tag '{other}'")),
            },
        }
    }

    fn to_repr(v: f64) -> Repr {
        if v.is_finite() {
            Repr::Num(v)
        } else if v.is_nan() {
            Repr::Tag("NaN".to_string())
        } else if v.is_sign_positive() {
            Repr::Tag("Inf".to_string())
        } else {
            Repr::Tag("-Inf".to_string())
        }
    }

    pub mod f64_val {
        use super::*;
        pub fn serialize<S: Serializer>(v: &f64, s: S) -> Result<S::Ok, S::Error> {
            to_repr(*v).serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
            from_repr(Repr::deserialize(d)?).map_err(serde::de::Error::custom)
        }
    }

    pub mod opt_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(v: &Option<f64>, s: S) -> Result<S::Ok, S::Error> {
            v.map(to_repr).serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
            Option::<Repr>::deserialize(d)?
                .map(|r| from_repr(r).map_err(serde::de::Error::custom))
                .transpose()
        }
    }

    pub mod vec_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(v: &[f64], s: S) -> Result<S::Ok, S::Error> {
            let reprs: Vec<Repr> = v.iter().copied().map(to_repr).collect();
            reprs.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<f64>, D::Error> {
            let reprs: Vec<Repr> = Vec::deserialize(d)?;
            reprs
                .into_iter()
                .map(|r| from_repr(r).map_err(serde::de::Error::custom))
                .collect()
        }
    }

    pub mod vec_vec_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(v: &[Vec<f64>], s: S) -> Result<S::Ok, S::Error> {
            let reprs: Vec<Vec<Repr>> = v
                .iter()
                .map(|r| r.iter().copied().map(to_repr).collect())
                .collect();
            reprs.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Vec<f64>>, D::Error> {
            let reprs: Vec<Vec<Repr>> = Vec::deserialize(d)?;
            reprs
                .into_iter()
                .map(|row| {
                    row.into_iter()
                        .map(|r| from_repr(r).map_err(serde::de::Error::custom))
                        .collect()
                })
                .collect()
        }
    }

    pub mod opt_vec_vec_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(v: &Option<Vec<Vec<f64>>>, s: S) -> Result<S::Ok, S::Error> {
            let reprs: Option<Vec<Vec<Repr>>> = v.as_ref().map(|m| {
                m.iter()
                    .map(|r| r.iter().copied().map(to_repr).collect())
                    .collect()
            });
            reprs.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(
            d: D,
        ) -> Result<Option<Vec<Vec<f64>>>, D::Error> {
            Option::<Vec<Vec<Repr>>>::deserialize(d)?
                .map(|m| {
                    m.into_iter()
                        .map(|row| {
                            row.into_iter()
                                .map(|r| from_repr(r).map_err(serde::de::Error::custom))
                                .collect()
                        })
                        .collect()
                })
                .transpose()
        }
    }

    pub mod vec_opt_f64 {
        use super::*;
        pub fn serialize<S: Serializer>(v: &[Option<f64>], s: S) -> Result<S::Ok, S::Error> {
            let reprs: Vec<Repr> = v
                .iter()
                .map(|x| match x {
                    Some(val) => to_repr(*val),
                    None => Repr::Tag("None".to_string()),
                })
                .collect();
            reprs.serialize(s)
        }
        pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Option<f64>>, D::Error> {
            let reprs: Vec<Repr> = Vec::deserialize(d)?;
            reprs
                .into_iter()
                .map(|r| match r {
                    Repr::Tag(ref t) if t == "None" => Ok(None),
                    other => from_repr(other).map(Some).map_err(serde::de::Error::custom),
                })
                .collect()
        }
    }
}

const LN_2PI: f64 = 1.8378770664093453;
const LN_SQRT_2PI: f64 = 0.9189385332046727;

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum FmmLink {
    Identity,
    Log,
    Logit,
    Probit,
    Cloglog,
}

impl FmmLink {
    pub fn as_str(&self) -> &'static str {
        match self {
            FmmLink::Identity => "identity",
            FmmLink::Log => "log",
            FmmLink::Logit => "logit",
            FmmLink::Probit => "probit",
            FmmLink::Cloglog => "cloglog",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum FmmGlmFamily {
    Gaussian,
    Bernoulli,
    Beta,
    Binomial,
    Poisson,
    NBinomial,
    Exponential,
    Gamma,
    Lognormal,
    Loglogistic,
    Weibull,
}

impl FmmGlmFamily {
    pub fn as_str(&self) -> &'static str {
        match self {
            FmmGlmFamily::Gaussian => "gaussian",
            FmmGlmFamily::Bernoulli => "bernoulli",
            FmmGlmFamily::Beta => "beta",
            FmmGlmFamily::Binomial => "binomial",
            FmmGlmFamily::Poisson => "poisson",
            FmmGlmFamily::NBinomial => "nbinomial",
            FmmGlmFamily::Exponential => "exponential",
            FmmGlmFamily::Gamma => "gamma",
            FmmGlmFamily::Lognormal => "lognormal",
            FmmGlmFamily::Loglogistic => "loglogistic",
            FmmGlmFamily::Weibull => "weibull",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum FmmSurvivalDist {
    Exponential,
    Weibull,
    Gamma,
    Loglogistic,
    Lognormal,
}

impl FmmSurvivalDist {
    pub fn as_str(&self) -> &'static str {
        match self {
            FmmSurvivalDist::Exponential => "exponential",
            FmmSurvivalDist::Weibull => "weibull",
            FmmSurvivalDist::Gamma => "gamma",
            FmmSurvivalDist::Loglogistic => "loglogistic",
            FmmSurvivalDist::Lognormal => "lognormal",
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub enum FmmComponentKind {
    Regress,
    Betareg {
        link: FmmLink,
    },
    Cloglog,
    Glm {
        family: FmmGlmFamily,
        link: FmmLink,
        binom_trials: Option<Vec<f64>>,
        nb_const_disp: bool,
    },
    Intreg {
        #[serde(with = "serde_float::vec_f64")]
        y_upper: Vec<f64>,
    },
    Ivregress {
        endog_names: Vec<String>,
        #[serde(with = "serde_float::vec_vec_f64")]
        endog_y: Vec<Vec<f64>>,
        /// First-stage design matrix Z (rows x k_iv)
        #[serde(with = "serde_float::vec_vec_f64")]
        z_mat: Vec<Vec<f64>>,
        z_names: Vec<String>,
        z_has_cons: bool,
        #[serde(skip)]
        z_terms: Vec<DesignTerm>,
    },
    Logit,
    Mlogit {
        outcomes: Vec<f64>,
        base_outcome: f64,
    },
    Nbreg {
        const_disp: bool,
    },
    Ologit {
        categories: Vec<f64>,
    },
    Oprobit {
        categories: Vec<f64>,
    },
    Pointmass {
        value: i64,
    },
    Poisson,
    Probit,
    Streg {
        dist: FmmSurvivalDist,
        aft: bool,
        t0: Vec<f64>,
        d: Vec<f64>,
    },
    Tobit {
        #[serde(with = "serde_float::vec_opt_f64")]
        ll: Vec<Option<f64>>,
        #[serde(with = "serde_float::vec_opt_f64")]
        ul: Vec<Option<f64>>,
    },
    Tpoisson {
        #[serde(with = "serde_float::vec_f64")]
        ll: Vec<f64>,
    },
    Truncreg {
        #[serde(with = "serde_float::vec_opt_f64")]
        ll: Vec<Option<f64>>,
        #[serde(with = "serde_float::vec_opt_f64")]
        ul: Vec<Option<f64>>,
    },
}

impl FmmComponentKind {
    pub fn model_name(&self) -> &'static str {
        match self {
            FmmComponentKind::Regress => "regress",
            FmmComponentKind::Betareg { .. } => "betareg",
            FmmComponentKind::Cloglog => "cloglog",
            FmmComponentKind::Glm { .. } => "glm",
            FmmComponentKind::Intreg { .. } => "intreg",
            FmmComponentKind::Ivregress { .. } => "ivregress",
            FmmComponentKind::Logit => "logit",
            FmmComponentKind::Mlogit { .. } => "mlogit",
            FmmComponentKind::Nbreg { .. } => "nbreg",
            FmmComponentKind::Ologit { .. } => "ologit",
            FmmComponentKind::Oprobit { .. } => "oprobit",
            FmmComponentKind::Pointmass { .. } => "pointmass",
            FmmComponentKind::Poisson => "poisson",
            FmmComponentKind::Probit => "probit",
            FmmComponentKind::Streg { .. } => "streg",
            FmmComponentKind::Tobit { .. } => "tobit",
            FmmComponentKind::Tpoisson { .. } => "tpoisson",
            FmmComponentKind::Truncreg { .. } => "truncreg",
        }
    }

    pub fn display_model(&self) -> String {
        match self {
            FmmComponentKind::Streg { dist, aft, .. } => {
                if *aft {
                    format!("streg, dist({}) time", dist.as_str())
                } else {
                    format!("streg, dist({})", dist.as_str())
                }
            }
            FmmComponentKind::Glm { family, link, nb_const_disp, .. } => {
                let fam = if matches!(family, FmmGlmFamily::NBinomial) && *nb_const_disp {
                    "nbinomial constant".to_string()
                } else {
                    family.as_str().to_string()
                };
                format!("glm, family({fam}) link({})", link.as_str())
            }
            FmmComponentKind::Betareg { link } => format!("betareg, link({})", link.as_str()),
            FmmComponentKind::Nbreg { const_disp: true } => "nbreg, disp(constant)".to_string(),
            other => other.model_name().to_string(),
        }
    }

    pub fn is_pointmass(&self) -> bool {
        matches!(self, FmmComponentKind::Pointmass { .. })
    }

    /// Returns number of auxiliary parameters for this component.
    pub fn n_aux(&self) -> usize {
        match self {
            FmmComponentKind::Regress
            | FmmComponentKind::Betareg { .. }
            | FmmComponentKind::Intreg { .. }
            | FmmComponentKind::Nbreg { .. }
            | FmmComponentKind::Tobit { .. }
            | FmmComponentKind::Truncreg { .. } => 1,
            FmmComponentKind::Glm {
                family:
                    FmmGlmFamily::Gaussian
                    | FmmGlmFamily::Beta
                    | FmmGlmFamily::NBinomial
                    | FmmGlmFamily::Gamma
                    | FmmGlmFamily::Lognormal
                    | FmmGlmFamily::Loglogistic
                    | FmmGlmFamily::Weibull,
                ..
            } => 1,
            FmmComponentKind::Glm { .. } => 0,
            FmmComponentKind::Streg { dist, .. } => match dist {
                FmmSurvivalDist::Exponential => 0,
                _ => 1,
            },
            FmmComponentKind::Ologit { categories }
            | FmmComponentKind::Oprobit { categories } => categories.len().saturating_sub(1),
            FmmComponentKind::Ivregress { endog_names, .. } => {
                let d = 1 + endog_names.len();
                d * (d + 1) / 2
            }
            _ => 0,
        }
    }

    /// Whether `eform` has a special title for this component.
    pub fn eform_label(&self) -> &'static str {
        match self {
            FmmComponentKind::Logit | FmmComponentKind::Ologit { .. } => "Odds ratio",
            FmmComponentKind::Mlogit { .. } => "RRR",
            FmmComponentKind::Poisson | FmmComponentKind::Nbreg { .. } => "IRR",
            FmmComponentKind::Glm { family, link, .. } => match (family, link) {
                (FmmGlmFamily::Bernoulli, FmmLink::Logit) => "Odds ratio",
                (FmmGlmFamily::Poisson, FmmLink::Log)
                | (FmmGlmFamily::NBinomial, FmmLink::Log) => "IRR",
                _ => "exp(b)",
            },
            FmmComponentKind::Streg { dist, aft, .. } => match (dist, aft) {
                (FmmSurvivalDist::Exponential, false) | (FmmSurvivalDist::Weibull, false) => {
                    "Haz. ratio"
                }
                (FmmSurvivalDist::Exponential, true)
                | (FmmSurvivalDist::Weibull, true)
                | (FmmSurvivalDist::Gamma, _)
                | (FmmSurvivalDist::Loglogistic, _)
                | (FmmSurvivalDist::Lognormal, _) => "Time ratio",
            },
            _ => "exp(b)",
        }
    }

    pub fn outcome_levels(&self) -> Option<&[f64]> {
        match self {
            FmmComponentKind::Ologit { categories }
            | FmmComponentKind::Oprobit { categories } => Some(categories),
            FmmComponentKind::Mlogit { outcomes, .. } => Some(outcomes),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, serde::Serialize, serde::Deserialize)]
pub enum ParamClass {
    /// 1 = coef (fixed slope coefficients)
    Coef = 1,
    /// 2 = cons (intercepts and cutpoints)
    Cons = 2,
    /// 3 = errvar (error variances and covariances)
    ErrVar = 3,
    /// 4 = scale (scale/dispersion/shape parameters)
    Scale = 4,
    /// 8 = latent class logit parameters (never affected by lcinvariant)
    LcProb = 8,
}

#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FmmComponentSpec {
    pub class_idx: usize, // 0-based
    pub kind: FmmComponentKind,
    pub depvar_name: String,
    #[serde(with = "serde_float::vec_f64")]
    pub y: Vec<f64>,
    /// Unscaled design matrix (N x k_x); last col is 1.0 when `!noconstant`.
    #[serde(with = "serde_float::vec_vec_f64")]
    pub x: Vec<Vec<f64>>,
    pub x_names: Vec<String>,
    #[serde(skip)]
    pub x_terms: Vec<DesignTerm>,
    pub has_cons: bool,
    #[serde(with = "serde_float::vec_f64")]
    pub offset: Vec<f64>,
    pub offset_name: Option<String>,
    /// Hybrid per-class lcprob design matrix (optional; if None uses global Z)
    #[serde(default, with = "serde_float::opt_vec_vec_f64")]
    pub lcprob_z: Option<Vec<Vec<f64>>>,
    pub lcprob_names: Option<Vec<String>>,
    #[serde(skip)]
    pub lcprob_terms: Option<Vec<DesignTerm>>,
    pub lcprob_has_cons: bool,
    pub asis: bool,
}

#[derive(Debug, Clone, Copy, Default, serde::Serialize, serde::Deserialize)]
pub struct LcInvariant {
    pub cons: bool,
    pub coef: bool,
    pub errvar: bool,
    pub scale: bool,
}

impl LcInvariant {
    pub fn includes(&self, pclass: ParamClass) -> bool {
        match pclass {
            ParamClass::Coef => self.coef,
            ParamClass::Cons => self.cons,
            ParamClass::ErrVar => self.errvar,
            ParamClass::Scale => self.scale,
            ParamClass::LcProb => false,
        }
    }
}

#[derive(Debug, Clone)]
pub enum StartValuesSpec {
    Factor,
    ClassId(Vec<usize>),
    ClassPr(Vec<Vec<f64>>),
    RandomId { draws: usize, seed: Option<u64> },
    RandomPr { draws: usize, seed: Option<u64> },
    Jitter { c_mag: f64, v_mag: f64, draws: usize, seed: Option<u64> },
    Zero,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct FmmOptions {
    pub lclabel: String,
    pub lcbase: usize, // 0-based
    pub lcinvariant: LcInvariant,
    pub vce: VceMode,
    pub cluster_ids: Option<Vec<String>>,
    pub startvalues: StartValuesSpec,
    pub em_iterate: usize,
    pub em_tol: f64,
    pub em_ltol: f64,
    pub iterate: usize,
    pub tol: f64,
    pub ltol: f64,
    pub nrtol: f64,
    pub nonrtol: bool,
    pub difficult: bool,
    pub technique: String,
    pub log: bool,
    pub trace: bool,
    pub noestimate: bool,
    pub from: Option<Vec<f64>>,
    /// Linear constraints in full posted parameter space: `(a, rhs)` meaning `a . theta = rhs`.
    pub constraints: Vec<(Vec<f64>, f64)>,
}

/// Metadata for a single entry in the full posted parameter vector `e(b)`.
#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FmmParamMeta {
    /// Stata equation name, e.g. `"2.Class"`, `"lmedexp"`, `"/var(e.lmedexp)"`, `"/_t"`.
    pub eq: String,
    /// Stata column name, e.g. `"totchr"`, `"1.Class#c.income"`, `"1.Class"`, `"ln_p"`.
    pub col: String,
    /// Full legend string, e.g. `"lmedexp:1.sex#1.Class"`.
    pub legend: String,
    /// Short display label used inside per-class tables, e.g. `"income"`, `"1.sex"`, `"_cons"`.
    pub display_name: String,
    /// 0-based class index (`None` for latent-class logit parameters).
    pub class_idx: Option<usize>,
    /// True for latent-class membership equation parameters.
    pub is_lcprob: bool,
    /// True for auxiliary parameters (`var(e.*)`, `cov(...)`, `ln_p`, `lnalpha`, `logs`, `cut#`).
    pub is_aux: bool,
    /// Parameter class for `e(b_pclass)` and `lcinvariant()`.
    pub pclass: ParamClass,
    /// How this parameter maps from unconstrained optimization vector `u` to posted `theta`.
    pub transform: ParamTransform,
    /// Which internal slot in `u_unconstrained` (before tying/constraints) owns this parameter.
    pub tied_group: usize,
    /// Internal index of covariate scaling factor (if `is_lcprob` or structural coef).
    pub is_intercept: bool,
    /// Optional sub-equation index (for `mlogit` outcome eq or `ivregress` endog eq).
    pub sub_eq: usize,
    /// Optional auxiliary index within the component.
    pub aux_idx: usize,
    /// For `ivregress` MVN covariance entries: `(d, row, col)` in `Sigma = L L'`.
    pub mvn_entry: Option<(usize, usize, usize)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum ParamTransform {
    Identity,
    ExpVariance,
    LogScale,
    FirstCut,
    IncCut,
    MvnVarOrCov,
}

#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FmmResult {
    pub components: Vec<FmmComponentSpec>,
    pub n_classes: usize,
    pub lclabel: String,
    pub lcbase: usize,
    #[serde(with = "serde_float::vec_vec_f64")]
    pub lcprob_z: Vec<Vec<f64>>,
    pub lcprob_names: Vec<String>,
    #[serde(skip)]
    pub lcprob_terms: Vec<DesignTerm>,
    #[serde(skip)]
    pub dataset_col_names: Vec<String>,
    pub lcprob_has_cons: bool,
    pub global_lcprob: bool,
    pub params: Vec<FmmParamMeta>,
    /// Full posted parameter vector `e(b)` (length `k`).
    #[serde(with = "serde_float::vec_f64")]
    pub b: Vec<f64>,
    /// Variance-covariance matrix `e(V)` (`k x k`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub vcov: Vec<Vec<f64>>,
    /// Model-based OIM variance-covariance matrix `e(V_modelbased)` (`k x k`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub vcov_modelbased: Vec<Vec<f64>>,
    /// Exact variance-covariance matrix in free optimization coordinates (`p_free x p_free`).
    #[serde(default, with = "serde_float::vec_vec_f64")]
    pub v_free: Vec<Vec<f64>>,
    /// Unconstrained optimization parameter vector at optimum (for exact score/eval).
    #[serde(with = "serde_float::vec_f64")]
    pub u_hat: Vec<f64>,
    /// Inverse negative Hessian in free optimization coordinates (`p_free x p_free`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub a_inv_free: Vec<Vec<f64>>,
    /// Observation-level scores in free optimization coordinates (`N x p_free`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub obs_scores_free: Vec<Vec<f64>>,
    /// Observation-level scores in posted parameter coordinates (`N x k`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub obs_scores: Vec<Vec<f64>>,
    /// Observation-level marginal log-likelihoods (`N`).
    #[serde(with = "serde_float::vec_f64")]
    pub obs_ll: Vec<f64>,
    /// Posterior class probabilities (`N x C`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub post_probs: Vec<Vec<f64>>,
    /// Prior class probabilities (`N x C`).
    #[serde(with = "serde_float::vec_vec_f64")]
    pub prior_probs: Vec<Vec<f64>>,
    /// Constraints matrix `e(Cns)` if user constraints were supplied.
    #[serde(default, with = "serde_float::opt_vec_vec_f64")]
    pub cns_mat: Option<Vec<Vec<f64>>>,
    /// Log-likelihood at optimum.
    #[serde(with = "serde_float::f64_val")]
    pub ll: f64,
    /// Iteration log values (up to 20).
    #[serde(with = "serde_float::vec_f64")]
    pub ilog: Vec<f64>,
    /// Gradient vector in posted coordinates (length `k`).
    #[serde(with = "serde_float::vec_f64")]
    pub gradient: Vec<f64>,
    /// Total effective sample size (sum of fweights, else N).
    pub n_obs_eff: f64,
    /// Number of sample rows (`weights.len()`).
    pub n_rows: usize,
    /// Estimation sample mask in original dataset (`dataset.row_count()`).
    pub sample_mask: Vec<bool>,
    /// Observation weights (`N`).
    #[serde(with = "serde_float::vec_f64")]
    pub weights: Vec<f64>,
    pub weight_kind: Option<String>,
    pub weight_exp: Option<String>,
    pub vce_mode: VceMode,
    pub n_clust: Option<usize>,
    pub rank: usize,
    pub ic: usize,
    pub converged: bool,
    pub rc: i32,
    #[serde(default, with = "serde_float::opt_f64")]
    pub st_failures: Option<f64>,
    #[serde(default, with = "serde_float::opt_f64")]
    pub st_time_at_risk: Option<f64>,
    pub param_map: FmmParamMap,
    pub depvar_summary: String,
    /// Cached scaling for reconstructing exact free->posted mapping.
    pub lcinvariant: LcInvariant,
    pub is_svy: bool,
    #[serde(default)]
    pub svy_n_strata: Option<usize>,
    #[serde(default)]
    pub svy_n_psu: Option<usize>,
    #[serde(default)]
    pub svy_df_r: Option<usize>,
    #[serde(default)]
    pub svy_n_obs: Option<usize>,
    #[serde(default, with = "serde_float::opt_f64")]
    pub svy_n_pop: Option<f64>,
    #[serde(default)]
    pub svy_n_sub: Option<usize>,
    #[serde(default, with = "serde_float::opt_f64")]
    pub svy_n_subpop: Option<f64>,
}

/// Internal scaling & tying/constraint map for a fitted FMM.
#[allow(dead_code)]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct FmmParamMap {
    /// Total length of posted `theta` (`params.len()`).
    pub k_full: usize,
    /// Number of tied parameters `p_tied` before linear constraints.
    pub p_tied: usize,
    /// For each full param `j in 0..k_full`, which tied param index `t in 0..p_tied` it uses.
    pub full_to_tied: Vec<usize>,
    /// Per-tied parameter scale factor applied to linear predictor coefs (1.0 for aux/intercepts).
    /// Actually covariate scaling is done directly on design matrices `x_scaled` and `z_scaled`,
    /// so `u` lives in the scaled linear-predictor space and `scale_mat` transforms back!
    pub tied_to_unscaled_shift: Vec<f64>,
    pub tied_to_unscaled_scale: Vec<f64>,
    /// Linear constraints in tied space: `u_tied = theta0 + null_basis * v`.
    pub p_free: usize,
    pub theta0: Vec<f64>,
    /// `p_tied x p_free` nullspace basis (empty if unconstrained, meaning identity).
    pub null_basis: Option<Vec<Vec<f64>>>,
    /// Per-class indices into `full` parameter vector:
    /// `lc_full_idx[c]` has length `z_c.cols` (empty for base class).
    pub lc_full_idx: Vec<Vec<usize>>,
    /// `comp_coef_idx[c][eq]` has indices into `full` for structural equation `eq` of class `c`.
    pub comp_coef_idx: Vec<Vec<Vec<usize>>>,
    /// `comp_aux_idx[c]` has indices into `full` for auxiliary parameters of class `c`.
    pub comp_aux_idx: Vec<Vec<usize>>,
    /// Column scaling specs for unscaling structural X and Z matrices.
    pub comp_x_means: Vec<Vec<f64>>,
    pub comp_x_sds: Vec<Vec<f64>>,
    pub iv_z_means: Vec<Vec<f64>>,
    pub iv_z_sds: Vec<Vec<f64>>,
    pub lc_z_means: Vec<Vec<f64>>,
    pub lc_z_sds: Vec<Vec<f64>>,
    /// Floor for Gaussian log-variance `ln(sigma^2)` scaled to `Var(y)`.
    pub comp_lnvar_floor: Vec<f64>,
}

// ============================================================================
// Scalar mathematical helpers
// ============================================================================

#[inline]
pub fn invlogit(x: f64) -> f64 {
    if x >= 0.0 {
        let e = (-x).exp();
        1.0 / (1.0 + e)
    } else {
        let e = x.exp();
        e / (1.0 + e)
    }
}

#[inline]
pub fn log1p_exp(x: f64) -> f64 {
    if x > 35.0 {
        x
    } else if x < -35.0 {
        x.exp()
    } else {
        x.exp().ln_1p()
    }
}

#[inline]
pub fn log_sum_exp(vals: &[f64]) -> f64 {
    let mut mx = f64::NEG_INFINITY;
    for &v in vals {
        if v > mx {
            mx = v;
        }
    }
    if !mx.is_finite() {
        return f64::NEG_INFINITY;
    }
    let mut s = 0.0;
    for &v in vals {
        if v.is_finite() {
            s += (v - mx).exp();
        }
    }
    mx + s.ln()
}

#[inline]
fn ln_normal_pdf(x: f64, mu: f64, sd: f64) -> f64 {
    let z = (x - mu) / sd;
    -LN_SQRT_2PI - sd.ln() - 0.5 * z * z
}

#[inline]
fn normal_pdf(z: f64) -> f64 {
    (-0.5 * z * z - LN_SQRT_2PI).exp()
}

#[inline]
fn inv_link(eta: f64, link: FmmLink) -> f64 {
    match link {
        FmmLink::Identity => eta,
        FmmLink::Log => eta.clamp(-50.0, 50.0).exp(),
        FmmLink::Logit => invlogit(eta),
        FmmLink::Probit => normal_cdf(eta),
        FmmLink::Cloglog => {
            let e = eta.clamp(-50.0, 30.0).exp();
            -(-e).exp_m1()
        }
    }
}

#[inline]
fn log_inv_link(eta: f64, link: FmmLink) -> f64 {
    match link {
        FmmLink::Logit => -log1p_exp(-eta),
        FmmLink::Probit => ln_normal_cdf(eta),
        FmmLink::Cloglog => {
            let e = eta.clamp(-50.0, 30.0).exp();
            (-(-e).exp_m1()).max(1e-300).ln()
        }
        FmmLink::Log => eta.clamp(-50.0, 50.0),
        FmmLink::Identity => eta.max(1e-300).ln(),
    }
}

#[inline]
fn log_1m_inv_link(eta: f64, link: FmmLink) -> f64 {
    match link {
        FmmLink::Logit => -log1p_exp(eta),
        FmmLink::Probit => ln_normal_cdf(-eta),
        FmmLink::Cloglog => -eta.clamp(-50.0, 30.0).exp(),
        FmmLink::Log => (1.0 - eta.clamp(-50.0, 0.0).exp()).max(1e-300).ln(),
        FmmLink::Identity => (1.0 - eta).max(1e-300).ln(),
    }
}

#[inline]
fn d_inv_link(eta: f64, link: FmmLink) -> f64 {
    match link {
        FmmLink::Identity => 1.0,
        FmmLink::Log => {
            if eta.abs() < 50.0 {
                eta.exp()
            } else {
                0.0
            }
        }
        FmmLink::Logit => {
            let p = invlogit(eta);
            p * (1.0 - p)
        }
        FmmLink::Probit => normal_pdf(eta),
        FmmLink::Cloglog => {
            if eta > -50.0 && eta < 30.0 {
                let e = eta.exp();
                e * (-e).exp()
            } else {
                0.0
            }
        }
    }
}

#[inline]
fn d_log_inv_link(eta: f64, link: FmmLink) -> f64 {
    match link {
        FmmLink::Logit => 1.0 - invlogit(eta),
        FmmLink::Probit => inv_mills(eta),
        FmmLink::Cloglog => {
            if eta > -50.0 && eta < 30.0 {
                let e = eta.exp();
                let p = (-(-e).exp_m1()).max(1e-300);
                e * (-e).exp() / p
            } else {
                0.0
            }
        }
        FmmLink::Log => {
            if eta.abs() < 50.0 {
                1.0
            } else {
                0.0
            }
        }
        FmmLink::Identity => {
            if eta > 1e-300 {
                1.0 / eta
            } else {
                0.0
            }
        }
    }
}

#[inline]
fn d_log_1m_inv_link(eta: f64, link: FmmLink) -> f64 {
    match link {
        FmmLink::Logit => -invlogit(eta),
        FmmLink::Probit => -inv_mills(-eta),
        FmmLink::Cloglog => {
            if eta > -50.0 && eta < 30.0 {
                -eta.exp()
            } else {
                0.0
            }
        }
        FmmLink::Log => {
            if eta > -50.0 && eta < 0.0 {
                let e = eta.exp();
                -e / (1.0 - e).max(1e-300)
            } else {
                0.0
            }
        }
        FmmLink::Identity => {
            if 1.0 - eta > 1e-300 {
                -1.0 / (1.0 - eta)
            } else {
                0.0
            }
        }
    }
}

fn log_diff_normal_cdf(za: f64, zb: f64) -> f64 {
    if za.is_infinite() && za.is_sign_negative() {
        return ln_normal_cdf(zb);
    }
    if zb.is_infinite() && zb.is_sign_positive() {
        return ln_normal_cdf(-za);
    }
    if zb <= za {
        return -1e12;
    }
    if za > 0.0 {
        let la = ln_normal_cdf(-za);
        let lb = ln_normal_cdf(-zb);
        let gap = (lb - la).exp_m1();
        la + (-gap).max(1e-300).ln()
    } else if zb < 0.0 {
        let lb = ln_normal_cdf(zb);
        let la = ln_normal_cdf(za);
        let gap = (la - lb).exp_m1();
        lb + (-gap).max(1e-300).ln()
    } else {
        let diff = normal_cdf(zb) - normal_cdf(za);
        if diff > 1e-12 {
            diff.ln()
        } else {
            (zb - za).max(1e-300).ln() - LN_SQRT_2PI - 0.5 * za * za
        }
    }
}

fn ln_gammaptail(shape: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if let Some(s) = gammaptail(shape, x) {
        if s > 1e-250 {
            return s.ln();
        }
    }
    if x > shape {
        let mut sum = 1.0;
        let mut term = 1.0;
        for k in 1..=30 {
            let next = term * (shape - k as f64) / x;
            if next.abs() > term.abs() || next.abs() < 1e-15 {
                break;
            }
            term = next;
            sum += term;
        }
        if sum > 0.0 {
            return (shape - 1.0) * x.ln() - x - ln_gamma(shape) + sum.ln();
        }
    }
    -1e12
}

fn poisson_cdf(k: f64, mu: f64) -> f64 {
    if k < 0.0 {
        return 0.0;
    }
    let kk = k.floor();
    gammaptail(kk + 1.0, mu).unwrap_or(0.0)
}

fn poisson_sf(k: f64, mu: f64) -> f64 {
    if k < 0.0 {
        return 1.0;
    }
    if k == 0.0 {
        return (-(-mu).exp_m1()).max(1e-300);
    }
    (1.0 - poisson_cdf(k, mu)).max(1e-300)
}

// ============================================================================
// Component density, CDF, survivor, and expected value evaluations
// ============================================================================

/// Evaluate log-density/pmf for observation `i` in component `c`.
/// `etas` holds structural linear predictions (length = `n_struct_eqs`, plus offset already added).
/// `aux` holds the component's auxiliary parameters in **posted** scale (variance for Gaussian,
/// cutpoints for ordinal, log-scale for `ln_p`/`lnalpha`/`lndelta`/`logs`, packed Sigma for MVN).
pub fn component_logpdf_obs(
    comp: &FmmComponentSpec,
    i: usize,
    etas: &[f64],
    aux: &[f64],
    lnvar_floor: f64,
) -> f64 {
    let y = comp.y[i];
    match &comp.kind {
        FmmComponentKind::Pointmass { value } => {
            if (y - (*value as f64)).abs() < 1e-12 {
                0.0
            } else {
                f64::NEG_INFINITY
            }
        }
        FmmComponentKind::Regress => {
            let s2 = aux[0].max(lnvar_floor.exp());
            let sd = s2.sqrt();
            ln_normal_pdf(y, etas[0], sd)
        }
        FmmComponentKind::Betareg { link } => {
            if !(y > 0.0 && y < 1.0) {
                return f64::NEG_INFINITY;
            }
            let mu = inv_link(etas[0], *link).clamp(1e-12, 1.0 - 1e-12);
            let s = aux[0].clamp(-12.0, 12.0).exp();
            let a = (mu * s).max(1e-10);
            let b = ((1.0 - mu) * s).max(1e-10);
            ln_gamma(s) - ln_gamma(a) - ln_gamma(b) + (a - 1.0) * y.ln() + (b - 1.0) * (1.0 - y).ln()
        }
        FmmComponentKind::Logit => {
            let yb = if y != 0.0 { 1.0 } else { 0.0 };
            yb * log_inv_link(etas[0], FmmLink::Logit)
                + (1.0 - yb) * log_1m_inv_link(etas[0], FmmLink::Logit)
        }
        FmmComponentKind::Probit => {
            let yb = if y != 0.0 { 1.0 } else { 0.0 };
            yb * log_inv_link(etas[0], FmmLink::Probit)
                + (1.0 - yb) * log_1m_inv_link(etas[0], FmmLink::Probit)
        }
        FmmComponentKind::Cloglog => {
            let yb = if y != 0.0 { 1.0 } else { 0.0 };
            yb * log_inv_link(etas[0], FmmLink::Cloglog)
                + (1.0 - yb) * log_1m_inv_link(etas[0], FmmLink::Cloglog)
        }
        FmmComponentKind::Glm {
            family,
            link,
            binom_trials,
            nb_const_disp,
        } => {
            let z = etas[0];
            match family {
                FmmGlmFamily::Gaussian => {
                    let s2 = aux[0].max(lnvar_floor.exp());
                    let sd = s2.sqrt();
                    let mu = if *link == FmmLink::Log {
                        z.clamp(-50.0, 50.0).exp()
                    } else {
                        z
                    };
                    ln_normal_pdf(y, mu, sd)
                }
                FmmGlmFamily::Bernoulli => {
                    let yb = if y != 0.0 { 1.0 } else { 0.0 };
                    yb * log_inv_link(z, *link) + (1.0 - yb) * log_1m_inv_link(z, *link)
                }
                FmmGlmFamily::Beta => {
                    if !(y > 0.0 && y < 1.0) {
                        return f64::NEG_INFINITY;
                    }
                    let mu = inv_link(z, *link).clamp(1e-12, 1.0 - 1e-12);
                    let s = aux[0].clamp(-12.0, 12.0).exp();
                    let a = (mu * s).max(1e-10);
                    let b = ((1.0 - mu) * s).max(1e-10);
                    ln_gamma(s) - ln_gamma(a) - ln_gamma(b)
                        + (a - 1.0) * y.ln()
                        + (b - 1.0) * (1.0 - y).ln()
                }
                FmmGlmFamily::Binomial => {
                    let k = binom_trials.as_ref().map(|v| v[i]).unwrap_or(1.0);
                    let lp = log_inv_link(z, *link);
                    let lq = log_1m_inv_link(z, *link);
                    ln_gamma(k + 1.0) - ln_gamma(y + 1.0) - ln_gamma((k - y).max(0.0) + 1.0)
                        + y * lp
                        + (k - y) * lq
                }
                FmmGlmFamily::Poisson => {
                    let zc = z.clamp(-50.0, 50.0);
                    let mu = zc.exp();
                    -mu + y * zc - ln_gamma(y + 1.0)
                }
                FmmGlmFamily::NBinomial => {
                    let mu = z.clamp(-50.0, 50.0).exp();
                    nb_logpdf(y, mu, aux[0], *nb_const_disp)
                }
                FmmGlmFamily::Exponential => {
                    let yt = y.max(1e-300);
                    let lam = (-z).clamp(-50.0, 50.0).exp();
                    lam.ln() - lam * yt
                }
                FmmGlmFamily::Gamma => {
                    let yt = y.max(1e-300);
                    let s = aux[0].clamp(-10.0, 10.0).exp();
                    let shape = (1.0 / (s * s)).max(1e-8);
                    let log_theta = z.clamp(-50.0, 50.0) + 2.0 * aux[0].clamp(-10.0, 10.0);
                    let theta = log_theta.exp();
                    -ln_gamma(shape) - shape * log_theta + (shape - 1.0) * yt.ln() - yt / theta
                }
                FmmGlmFamily::Lognormal => {
                    let yt = y.max(1e-300);
                    let s = aux[0].clamp(-12.0, 10.0).exp();
                    let lny = yt.ln();
                    ln_normal_pdf(lny, z, s) - lny
                }
                FmmGlmFamily::Loglogistic => {
                    let yt = y.max(1e-300);
                    let s = aux[0].clamp(-12.0, 10.0).exp();
                    let lny = yt.ln();
                    let w = (lny - z) / s;
                    w - s.ln() - lny - 2.0 * log1p_exp(w)
                }
                FmmGlmFamily::Weibull => {
                    let yt = y.max(1e-300);
                    let s = aux[0].clamp(-10.0, 10.0).exp();
                    let log_lam = -s * z.clamp(-50.0, 50.0);
                    let lam_ys = (log_lam + s * yt.ln()).clamp(-500.0, 500.0).exp();
                    log_lam + s.ln() + (s - 1.0) * yt.ln() - lam_ys
                }
            }
        }
        FmmComponentKind::Poisson => {
            let zc = etas[0].clamp(-50.0, 50.0);
            let mu = zc.exp();
            -mu + y * zc - ln_gamma(y + 1.0)
        }
        FmmComponentKind::Nbreg { const_disp } => {
            let mu = etas[0].clamp(-50.0, 50.0).exp();
            nb_logpdf(y, mu, aux[0], *const_disp)
        }
        FmmComponentKind::Tpoisson { ll } => {
            if y <= ll[i] {
                return f64::NEG_INFINITY;
            }
            let zc = etas[0].clamp(-50.0, 50.0);
            let mu = zc.exp();
            let base = -mu + y * zc - ln_gamma(y + 1.0);
            let sf = poisson_sf(ll[i], mu);
            base - sf.ln()
        }
        FmmComponentKind::Tobit { ll, ul } => {
            let s2 = aux[0].max(lnvar_floor.exp());
            let sd = s2.sqrt();
            if let Some(lo) = ll[i] {
                if y <= lo {
                    return ln_normal_cdf((lo - etas[0]) / sd);
                }
            }
            if let Some(hi) = ul[i] {
                if y >= hi {
                    return ln_normal_cdf((etas[0] - hi) / sd);
                }
            }
            ln_normal_pdf(y, etas[0], sd)
        }
        FmmComponentKind::Intreg { y_upper } => {
            let s2 = aux[0].max(lnvar_floor.exp());
            let sd = s2.sqrt();
            let yl = y;
            let yu = y_upper[i];
            let l_fin = yl.is_finite();
            let u_fin = yu.is_finite();
            if l_fin && u_fin && (yu - yl).abs() == 0.0 {
                ln_normal_pdf(yl, etas[0], sd)
            } else if !l_fin && u_fin {
                ln_normal_cdf((yu - etas[0]) / sd)
            } else if l_fin && !u_fin {
                ln_normal_cdf((etas[0] - yl) / sd)
            } else if l_fin && u_fin {
                log_diff_normal_cdf((yl - etas[0]) / sd, (yu - etas[0]) / sd)
            } else {
                0.0
            }
        }
        FmmComponentKind::Truncreg { ll, ul } => {
            if ll[i].is_some_and(|l| y <= l) || ul[i].is_some_and(|u| y >= u) {
                return f64::NEG_INFINITY;
            }
            let s2 = aux[0].max(lnvar_floor.exp());
            let sd = s2.sqrt();
            let za = ll[i].map(|v| (v - etas[0]) / sd).unwrap_or(f64::NEG_INFINITY);
            let zb = ul[i].map(|v| (v - etas[0]) / sd).unwrap_or(f64::INFINITY);
            ln_normal_pdf(y, etas[0], sd) - log_diff_normal_cdf(za, zb)
        }
        FmmComponentKind::Ologit { categories } => {
            let z = etas[0];
            let idx = categories
                .iter()
                .position(|&c| (c - y).abs() < 1e-12)
                .unwrap_or(0);
            if idx == 0 {
                if categories.len() <= 1 {
                    0.0
                } else {
                    -log1p_exp(-(aux[0] - z))
                }
            } else if idx + 1 >= categories.len() {
                -log1p_exp(aux[idx - 1] - z)
            } else {
                let a = aux[idx - 1] - z;
                let b = aux[idx] - z;
                let diff = b - a;
                if diff <= 0.0 {
                    -1e12
                } else {
                    (-(-diff).exp_m1()).ln() - log1p_exp(-b) - log1p_exp(a)
                }
            }
        }
        FmmComponentKind::Oprobit { categories } => {
            let z = etas[0];
            let idx = categories
                .iter()
                .position(|&c| (c - y).abs() < 1e-12)
                .unwrap_or(0);
            let za = if idx == 0 {
                f64::NEG_INFINITY
            } else {
                aux[idx - 1] - z
            };
            let zb = if idx + 1 >= categories.len() {
                f64::INFINITY
            } else {
                aux[idx] - z
            };
            log_diff_normal_cdf(za, zb)
        }
        FmmComponentKind::Mlogit {
            outcomes,
            base_outcome,
        } => {
            let mut lps = Vec::with_capacity(outcomes.len());
            let mut eq = 0usize;
            let mut chosen_lp = 0.0;
            for &out in outcomes {
                let lp = if (out - *base_outcome).abs() < 1e-12 {
                    0.0
                } else {
                    let v = etas[eq];
                    eq += 1;
                    v
                };
                if (out - y).abs() < 1e-12 {
                    chosen_lp = lp;
                }
                lps.push(lp);
            }
            chosen_lp - log_sum_exp(&lps)
        }
        FmmComponentKind::Ivregress { endog_y, .. } => {
            let d = 1 + endog_y.len();
            let mut e = Vec::with_capacity(d);
            e.push(y - etas[0]);
            for (k, ey) in endog_y.iter().enumerate() {
                e.push(ey[i] - etas[1 + k]);
            }
            // `aux` stores packed lower-triangular entries of Sigma (row-major: (0,0), (1,0), (1,1), ...)
            let mut sig = vec![vec![0.0; d]; d];
            let mut p = 0;
            for r in 0..d {
                for c in 0..=r {
                    sig[r][c] = aux[p];
                    sig[c][r] = aux[p];
                    p += 1;
                }
            }
            let Some((logdet, inv)) = cholesky_logdet_inv(&sig) else {
                return -1e10;
            };
            let mut quad = 0.0;
            for r in 0..d {
                for c in 0..d {
                    quad += e[r] * inv[r][c] * e[c];
                }
            }
            -0.5 * ((d as f64) * LN_2PI + logdet + quad)
        }
        FmmComponentKind::Streg { dist, aft, t0, d } => {
            let t = y.max(1e-300);
            let t0i = t0[i].max(0.0);
            let di = d[i];
            let z = etas[0].clamp(-50.0, 50.0);
            let (log_f, log_s, log_s0) = survival_terms(*dist, *aft, t, t0i, z, aux);
            di * log_f + (1.0 - di) * log_s - log_s0
        }
    }
}

fn nb_logpdf(y: f64, mu: f64, log_disp: f64, const_disp: bool) -> f64 {
    let disp = log_disp.clamp(-14.0, 14.0).exp();
    if const_disp {
        let m = (mu / disp).max(1e-10);
        let log_p = -(1.0 + disp).ln();
        let log_q = disp.ln() - (1.0 + disp).ln();
        ln_gamma(y + m) - ln_gamma(y + 1.0) - ln_gamma(m) + m * log_p + y * log_q
    } else {
        let m = (1.0 / disp).max(1e-10);
        let amu = disp * mu;
        let log_p = -(1.0 + amu).ln();
        let log_q = if amu > 1e-12 {
            amu.ln() - (1.0 + amu).ln()
        } else {
            (amu / (1.0 + amu)).max(1e-300).ln()
        };
        ln_gamma(y + m) - ln_gamma(y + 1.0) - ln_gamma(m) + m * log_p + y * log_q
    }
}

fn nb_logpdf_grad(y: f64, z: f64, log_disp: f64, const_disp: bool) -> (f64, f64) {
    let zc = z.clamp(-50.0, 50.0);
    let mu = zc.exp();
    let dz = if z.abs() < 50.0 { mu } else { 0.0 };
    let ldc = log_disp.clamp(-14.0, 14.0);
    let disp = ldc.exp();
    let ddisp = if log_disp.abs() < 14.0 { disp } else { 0.0 };
    if const_disp {
        let m_raw = mu / disp;
        let m = m_raw.max(1e-10);
        let dm_part = if m_raw > 1e-10 {
            digamma(y + m) - digamma(m) - (1.0 + disp).ln()
        } else {
            0.0
        };
        let d_eta = dz * (dm_part / disp);
        let d_aux = ddisp
            * (-dm_part * mu / (disp * disp) - m / (1.0 + disp) + y / disp - y / (1.0 + disp));
        (d_eta, d_aux)
    } else {
        let m_raw = 1.0 / disp;
        let m = m_raw.max(1e-10);
        let amu = disp * mu;
        let dm_part = if m_raw > 1e-10 {
            digamma(y + m) - digamma(m) - (1.0 + amu).ln()
        } else {
            0.0
        };
        let d_eta = if z.abs() < 50.0 {
            (y - m * amu) / (1.0 + amu)
        } else {
            0.0
        };
        let d_aux = ddisp
            * (-dm_part / (disp * disp) - m * mu / (1.0 + amu) + y / disp - y * mu / (1.0 + amu));
        (d_eta, d_aux)
    }
}

/// Exact analytical derivatives `(d_lf_d_eta, d_lf_d_aux)` of `component_logpdf_obs`.
/// Returns `None` only for `Streg { dist: Gamma }` where censored `gammaptail` has no
/// closed-form shape derivative.
fn component_logpdf_grad_obs(
    comp: &FmmComponentSpec,
    i: usize,
    etas: &[f64],
    aux: &[f64],
    lnvar_floor: f64,
) -> Option<(Vec<f64>, Vec<f64>)> {
    let y = comp.y[i];
    let v_floor = lnvar_floor.exp();
    match &comp.kind {
        FmmComponentKind::Pointmass { .. } => Some((Vec::new(), Vec::new())),
        FmmComponentKind::Regress => {
            let s2 = aux[0].max(v_floor);
            let e = y - etas[0];
            let d_eta = e / s2;
            let d_aux = if aux[0] > v_floor {
                0.5 * (e * e / (s2 * s2) - 1.0 / s2)
            } else {
                0.0
            };
            Some((vec![d_eta], vec![d_aux]))
        }
        FmmComponentKind::Betareg { link } => {
            if !(y > 0.0 && y < 1.0) {
                return Some((vec![0.0], vec![0.0]));
            }
            let mu_raw = inv_link(etas[0], *link);
            let mu = mu_raw.clamp(1e-12, 1.0 - 1e-12);
            let sc = aux[0].clamp(-12.0, 12.0);
            let s = sc.exp();
            let a_raw = mu * s;
            let b_raw = (1.0 - mu) * s;
            let a = a_raw.max(1e-10);
            let b = b_raw.max(1e-10);
            let yc = y.clamp(1e-12, 1.0 - 1e-12);
            let da = if a_raw > 1e-10 { -digamma(a) + yc.ln() } else { 0.0 };
            let db = if b_raw > 1e-10 { -digamma(b) + (1.0 - yc).ln() } else { 0.0 };
            let d_eta = if mu_raw > 1e-12 && mu_raw < 1.0 - 1e-12 {
                s * (da - db) * d_inv_link(etas[0], *link)
            } else {
                0.0
            };
            let d_aux = if aux[0] > -12.0 && aux[0] < 12.0 {
                s * (digamma(s) + mu * da + (1.0 - mu) * db)
            } else {
                0.0
            };
            Some((vec![d_eta], vec![d_aux]))
        }
        FmmComponentKind::Logit => {
            let yb = if y != 0.0 { 1.0 } else { 0.0 };
            Some((vec![yb - invlogit(etas[0])], Vec::new()))
        }
        FmmComponentKind::Probit => {
            let yb = if y != 0.0 { 1.0 } else { 0.0 };
            let d_eta = yb * inv_mills(etas[0]) - (1.0 - yb) * inv_mills(-etas[0]);
            Some((vec![d_eta], Vec::new()))
        }
        FmmComponentKind::Cloglog => {
            let yb = if y != 0.0 { 1.0 } else { 0.0 };
            let d_eta = yb * d_log_inv_link(etas[0], FmmLink::Cloglog)
                + (1.0 - yb) * d_log_1m_inv_link(etas[0], FmmLink::Cloglog);
            Some((vec![d_eta], Vec::new()))
        }
        FmmComponentKind::Glm {
            family,
            link,
            binom_trials,
            nb_const_disp,
        } => {
            let z = etas[0];
            match family {
                FmmGlmFamily::Gaussian => {
                    let s2 = aux[0].max(v_floor);
                    let (mu, dmu) = if *link == FmmLink::Log {
                        let m = z.clamp(-50.0, 50.0).exp();
                        (m, if z.abs() < 50.0 { m } else { 0.0 })
                    } else {
                        (z, 1.0)
                    };
                    let e = y - mu;
                    let d_eta = (e / s2) * dmu;
                    let d_aux = if aux[0] > v_floor {
                        0.5 * (e * e / (s2 * s2) - 1.0 / s2)
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmGlmFamily::Bernoulli => {
                    let yb = if y != 0.0 { 1.0 } else { 0.0 };
                    let d_eta = yb * d_log_inv_link(z, *link)
                        + (1.0 - yb) * d_log_1m_inv_link(z, *link);
                    Some((vec![d_eta], Vec::new()))
                }
                FmmGlmFamily::Beta => {
                    if !(y > 0.0 && y < 1.0) {
                        return Some((vec![0.0], vec![0.0]));
                    }
                    let mu_raw = inv_link(z, *link);
                    let mu = mu_raw.clamp(1e-12, 1.0 - 1e-12);
                    let sc = aux[0].clamp(-12.0, 12.0);
                    let s = sc.exp();
                    let a_raw = mu * s;
                    let b_raw = (1.0 - mu) * s;
                    let a = a_raw.max(1e-10);
                    let b = b_raw.max(1e-10);
                    let yc = y.clamp(1e-12, 1.0 - 1e-12);
                    let da = if a_raw > 1e-10 { -digamma(a) + yc.ln() } else { 0.0 };
                    let db = if b_raw > 1e-10 { -digamma(b) + (1.0 - yc).ln() } else { 0.0 };
                    let d_eta = if mu_raw > 1e-12 && mu_raw < 1.0 - 1e-12 {
                        s * (da - db) * d_inv_link(z, *link)
                    } else {
                        0.0
                    };
                    let d_aux = if aux[0] > -12.0 && aux[0] < 12.0 {
                        s * (digamma(s) + mu * da + (1.0 - mu) * db)
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmGlmFamily::Binomial => {
                    let k = binom_trials.as_ref().map(|v| v[i]).unwrap_or(1.0);
                    let d_eta = y * d_log_inv_link(z, *link)
                        + (k - y) * d_log_1m_inv_link(z, *link);
                    Some((vec![d_eta], Vec::new()))
                }
                FmmGlmFamily::Poisson => {
                    let d_eta = if z.abs() < 50.0 { y - z.exp() } else { 0.0 };
                    Some((vec![d_eta], Vec::new()))
                }
                FmmGlmFamily::NBinomial => {
                    let (de, da) = nb_logpdf_grad(y, z, aux[0], *nb_const_disp);
                    Some((vec![de], vec![da]))
                }
                FmmGlmFamily::Exponential => {
                    let yt = y.max(1e-300);
                    let d_eta = if z.abs() < 50.0 {
                        let lam = (-z).exp();
                        -1.0 + lam * yt
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], Vec::new()))
                }
                FmmGlmFamily::Gamma => {
                    let yt = y.max(1e-300);
                    let logs = aux[0].clamp(-10.0, 10.0);
                    let s = logs.exp();
                    let sh_raw = 1.0 / (s * s);
                    let sh = sh_raw.max(1e-8);
                    let zc = z.clamp(-50.0, 50.0);
                    let lt = zc + 2.0 * logs;
                    let th = lt.exp();
                    let d_eta = if z.abs() < 50.0 { -sh + yt / th } else { 0.0 };
                    let d_aux = if aux[0].abs() < 10.0 {
                        let dsh = if sh_raw > 1e-8 { -2.0 * sh } else { 0.0 };
                        dsh * (-digamma(sh) - lt + yt.ln()) + 2.0 * (-sh + yt / th)
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmGlmFamily::Lognormal => {
                    let yt = y.max(1e-300);
                    let logs = aux[0].clamp(-12.0, 10.0);
                    let s = logs.exp();
                    let w = (yt.ln() - z) / s;
                    let d_eta = w / s;
                    let d_aux = if aux[0] > -12.0 && aux[0] < 10.0 {
                        w * w - 1.0
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmGlmFamily::Loglogistic => {
                    let yt = y.max(1e-300);
                    let logs = aux[0].clamp(-12.0, 10.0);
                    let s = logs.exp();
                    let w = (yt.ln() - z) / s;
                    let df_dw = 1.0 - 2.0 * invlogit(w);
                    let d_eta = -df_dw / s;
                    let d_aux = if aux[0] > -12.0 && aux[0] < 10.0 {
                        -df_dw * w - 1.0
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmGlmFamily::Weibull => {
                    let yt = y.max(1e-300);
                    let logs = aux[0].clamp(-10.0, 10.0);
                    let s = logs.exp();
                    let zc = z.clamp(-50.0, 50.0);
                    let lny = yt.ln();
                    let arg = -s * zc + s * lny;
                    let dlam = if arg.abs() < 500.0 { arg.exp() } else { 0.0 };
                    let d_eta = if z.abs() < 50.0 { -s + s * dlam } else { 0.0 };
                    let d_aux = if aux[0].abs() < 10.0 {
                        s * (lny - zc) * (1.0 - dlam) + 1.0
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
            }
        }
        FmmComponentKind::Poisson => {
            let d_eta = if etas[0].abs() < 50.0 {
                y - etas[0].exp()
            } else {
                0.0
            };
            Some((vec![d_eta], Vec::new()))
        }
        FmmComponentKind::Nbreg { const_disp } => {
            let (de, da) = nb_logpdf_grad(y, etas[0], aux[0], *const_disp);
            Some((vec![de], vec![da]))
        }
        FmmComponentKind::Tpoisson { ll } => {
            if y <= ll[i] || etas[0].abs() >= 50.0 {
                return Some((vec![0.0], Vec::new()));
            }
            let mu = etas[0].exp();
            let sf = poisson_sf(ll[i], mu);
            let dsf_dmu = if ll[i] < 0.0 {
                0.0
            } else if ll[i] == 0.0 {
                (-mu).exp()
            } else {
                let kk = ll[i].floor();
                (-mu + kk * etas[0] - ln_gamma(kk + 1.0)).exp()
            };
            let d_eta = (y - mu) - (dsf_dmu / sf) * mu;
            Some((vec![d_eta], Vec::new()))
        }
        FmmComponentKind::Tobit { ll, ul } => {
            let s2 = aux[0].max(v_floor);
            let sd = s2.sqrt();
            let da_dv = if aux[0] > v_floor { 0.5 / s2 } else { 0.0 };
            if let Some(lo) = ll[i] {
                if y <= lo {
                    let z = (lo - etas[0]) / sd;
                    let lam = inv_mills(z);
                    return Some((vec![-lam / sd], vec![-lam * z * da_dv]));
                }
            }
            if let Some(hi) = ul[i] {
                if y >= hi {
                    let z = (etas[0] - hi) / sd;
                    let lam = inv_mills(z);
                    return Some((vec![lam / sd], vec![-lam * z * da_dv]));
                }
            }
            let e = y - etas[0];
            let d_aux = if aux[0] > v_floor {
                0.5 * (e * e / (s2 * s2) - 1.0 / s2)
            } else {
                0.0
            };
            Some((vec![e / s2], vec![d_aux]))
        }
        FmmComponentKind::Intreg { y_upper } => {
            let s2 = aux[0].max(v_floor);
            let sd = s2.sqrt();
            let da_dv = if aux[0] > v_floor { 0.5 / s2 } else { 0.0 };
            let yl = y;
            let yu = y_upper[i];
            let l_fin = yl.is_finite();
            let u_fin = yu.is_finite();
            if l_fin && u_fin && (yu - yl).abs() == 0.0 {
                let e = yl - etas[0];
                let d_aux = if aux[0] > v_floor {
                    0.5 * (e * e / (s2 * s2) - 1.0 / s2)
                } else {
                    0.0
                };
                Some((vec![e / s2], vec![d_aux]))
            } else if !l_fin && u_fin {
                let z = (yu - etas[0]) / sd;
                let lam = inv_mills(z);
                Some((vec![-lam / sd], vec![-lam * z * da_dv]))
            } else if l_fin && !u_fin {
                let z = (etas[0] - yl) / sd;
                let lam = inv_mills(z);
                Some((vec![lam / sd], vec![-lam * z * da_dv]))
            } else if l_fin && u_fin {
                let za = (yl - etas[0]) / sd;
                let zb = (yu - etas[0]) / sd;
                if zb <= za {
                    return Some((vec![0.0], vec![0.0]));
                }
                let lp = log_diff_normal_cdf(za, zb);
                let ra = (-0.5 * za * za - LN_SQRT_2PI - lp).exp();
                let rb = (-0.5 * zb * zb - LN_SQRT_2PI - lp).exp();
                Some((vec![(ra - rb) / sd], vec![(za * ra - zb * rb) * da_dv]))
            } else {
                Some((vec![0.0], vec![0.0]))
            }
        }
        FmmComponentKind::Truncreg { ll, ul } => {
            if ll[i].is_some_and(|l| y <= l) || ul[i].is_some_and(|u| y >= u) {
                return Some((vec![0.0], vec![0.0]));
            }
            let s2 = aux[0].max(v_floor);
            let sd = s2.sqrt();
            let da_dv = if aux[0] > v_floor { 0.5 / s2 } else { 0.0 };
            let e = y - etas[0];
            let mut d_eta = e / s2;
            let mut d_aux = if aux[0] > v_floor {
                0.5 * (e * e / (s2 * s2) - 1.0 / s2)
            } else {
                0.0
            };
            let za = ll[i].map(|v| (v - etas[0]) / sd).unwrap_or(f64::NEG_INFINITY);
            let zb = ul[i].map(|v| (v - etas[0]) / sd).unwrap_or(f64::INFINITY);
            if za.is_finite() || zb.is_finite() {
                if zb <= za {
                    return Some((vec![0.0], vec![0.0]));
                }
                let lp = log_diff_normal_cdf(za, zb);
                let ra = if za.is_finite() {
                    (-0.5 * za * za - LN_SQRT_2PI - lp).exp()
                } else {
                    0.0
                };
                let rb = if zb.is_finite() {
                    (-0.5 * zb * zb - LN_SQRT_2PI - lp).exp()
                } else {
                    0.0
                };
                let za_term = if za.is_finite() { za * ra } else { 0.0 };
                let zb_term = if zb.is_finite() { zb * rb } else { 0.0 };
                d_eta -= (ra - rb) / sd;
                d_aux -= (za_term - zb_term) * da_dv;
            }
            Some((vec![d_eta], vec![d_aux]))
        }
        FmmComponentKind::Ologit { categories } => {
            let z = etas[0];
            let idx = categories
                .iter()
                .position(|&c| (c - y).abs() < 1e-12)
                .unwrap_or(0);
            let mut d_aux = vec![0.0; aux.len()];
            let d_eta = if categories.len() <= 1 {
                0.0
            } else if idx == 0 {
                let p_gt = invlogit(-(aux[0] - z));
                d_aux[0] = p_gt;
                -p_gt
            } else if idx + 1 >= categories.len() {
                let p_le = invlogit(aux[idx - 1] - z);
                d_aux[idx - 1] = -p_le;
                p_le
            } else {
                let a = aux[idx - 1] - z;
                let b = aux[idx] - z;
                let diff = b - a;
                if diff <= 0.0 {
                    0.0
                } else {
                    let e_neg = (-diff).exp();
                    let inv_gap = e_neg / (-(-diff).exp_m1()).max(1e-300);
                    d_aux[idx] = inv_gap + invlogit(-b);
                    d_aux[idx - 1] = -inv_gap - invlogit(a);
                    invlogit(a) + invlogit(b) - 1.0
                }
            };
            Some((vec![d_eta], d_aux))
        }
        FmmComponentKind::Oprobit { categories } => {
            let z = etas[0];
            let idx = categories
                .iter()
                .position(|&c| (c - y).abs() < 1e-12)
                .unwrap_or(0);
            let mut d_aux = vec![0.0; aux.len()];
            let d_eta = if categories.len() <= 1 {
                0.0
            } else if idx == 0 {
                let zb = aux[0] - z;
                let lam = inv_mills(zb);
                d_aux[0] = lam;
                -lam
            } else if idx + 1 >= categories.len() {
                let za = aux[idx - 1] - z;
                let lam = inv_mills(-za);
                d_aux[idx - 1] = -lam;
                lam
            } else {
                let za = aux[idx - 1] - z;
                let zb = aux[idx] - z;
                if zb <= za {
                    0.0
                } else {
                    let lp = log_diff_normal_cdf(za, zb);
                    let ra = (-0.5 * za * za - LN_SQRT_2PI - lp).exp();
                    let rb = (-0.5 * zb * zb - LN_SQRT_2PI - lp).exp();
                    d_aux[idx - 1] = -ra;
                    d_aux[idx] = rb;
                    ra - rb
                }
            };
            Some((vec![d_eta], d_aux))
        }
        FmmComponentKind::Mlogit {
            outcomes,
            base_outcome,
        } => {
            let mut lps = Vec::with_capacity(outcomes.len());
            let mut eq = 0usize;
            for &out in outcomes {
                if (out - *base_outcome).abs() < 1e-12 {
                    lps.push(0.0);
                } else {
                    lps.push(etas[eq]);
                    eq += 1;
                }
            }
            let lse = log_sum_exp(&lps);
            let mut d_eta = Vec::with_capacity(etas.len());
            let mut eq2 = 0usize;
            for (oi, &out) in outcomes.iter().enumerate() {
                if (out - *base_outcome).abs() < 1e-12 {
                    continue;
                }
                let ind = if (out - y).abs() < 1e-12 { 1.0 } else { 0.0 };
                let p = (lps[oi] - lse).exp();
                d_eta.push(ind - p);
                eq2 += 1;
            }
            let _ = eq2;
            Some((d_eta, Vec::new()))
        }
        FmmComponentKind::Ivregress { endog_y, .. } => {
            let d = 1 + endog_y.len();
            let mut e = Vec::with_capacity(d);
            e.push(y - etas[0]);
            for (k, ey) in endog_y.iter().enumerate() {
                e.push(ey[i] - etas[1 + k]);
            }
            let mut sig = vec![vec![0.0; d]; d];
            let mut p = 0;
            for r in 0..d {
                for c in 0..=r {
                    sig[r][c] = aux[p];
                    sig[c][r] = aux[p];
                    p += 1;
                }
            }
            let Some((_, inv)) = cholesky_logdet_inv(&sig) else {
                return Some((vec![0.0; d], vec![0.0; aux.len()]));
            };
            let mut s_inv_e = vec![0.0; d];
            for r in 0..d {
                let mut acc = 0.0;
                for c in 0..d {
                    acc += inv[r][c] * e[c];
                }
                s_inv_e[r] = acc;
            }
            let mut d_aux = Vec::with_capacity(aux.len());
            for r in 0..d {
                for c in 0..=r {
                    let g = 0.5 * (s_inv_e[r] * s_inv_e[c] - inv[r][c]);
                    d_aux.push(if r == c { g } else { 2.0 * g });
                }
            }
            Some((s_inv_e, d_aux))
        }
        FmmComponentKind::Streg { dist, aft, t0, d } => {
            let t = y.max(1e-300);
            let t0i = t0[i].max(0.0);
            let di = d[i];
            let z_raw = etas[0];
            let z = z_raw.clamp(-50.0, 50.0);
            let z_in = z_raw.abs() < 50.0;
            match dist {
                FmmSurvivalDist::Exponential => {
                    let log_lam = if *aft { -z } else { z };
                    let lam = log_lam.exp();
                    let dlog_lam = if z_in {
                        if *aft { -1.0 } else { 1.0 }
                    } else {
                        0.0
                    };
                    let d_eta = dlog_lam * (di - lam * t + if t0i > 0.0 { lam * t0i } else { 0.0 });
                    Some((vec![d_eta], Vec::new()))
                }
                FmmSurvivalDist::Weibull => {
                    let ln_p = aux[0].clamp(-10.0, 10.0);
                    let p = ln_p.exp();
                    let log_lam = if *aft { -p * z } else { z };
                    let lnt = t.ln();
                    let a1 = log_lam + p * lnt;
                    let dh1 = if a1.abs() < 500.0 { a1.exp() } else { 0.0 };
                    let (dh0, lnt0) = if t0i > 0.0 {
                        let lt0 = t0i.ln();
                        let a0 = log_lam + p * lt0;
                        (if a0.abs() < 500.0 { a0.exp() } else { 0.0 }, lt0)
                    } else {
                        (0.0, 0.0)
                    };
                    let dlog_lam_dz = if z_in {
                        if *aft { -p } else { 1.0 }
                    } else {
                        0.0
                    };
                    let d_eta = dlog_lam_dz * (di - dh1 + dh0);
                    let d_aux = if aux[0].abs() < 10.0 {
                        let dlog_lam_dlnp = if *aft { -p * z } else { 0.0 };
                        di * (dlog_lam_dlnp + 1.0 + p * lnt)
                            - dh1 * (dlog_lam_dlnp + p * lnt)
                            + dh0 * (dlog_lam_dlnp + if t0i > 0.0 { p * lnt0 } else { 0.0 })
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmSurvivalDist::Gamma => None,
                FmmSurvivalDist::Loglogistic => {
                    let logs = aux[0].clamp(-10.0, 10.0);
                    let s = logs.exp();
                    let lnt = t.ln();
                    let w = (lnt - z) / s;
                    let pw = invlogit(w);
                    let df_dw = 1.0 - 2.0 * pw;
                    let ds_dw = -pw;
                    let comb_dw = di * df_dw + (1.0 - di) * ds_dw;
                    let (w0, d0_dw0) = if t0i > 0.0 {
                        let ww0 = (t0i.ln() - z) / s;
                        (ww0, -invlogit(ww0))
                    } else {
                        (0.0, 0.0)
                    };
                    let d_eta = if z_in {
                        (comb_dw - d0_dw0) * (-1.0 / s)
                    } else {
                        0.0
                    };
                    let d_aux = if aux[0].abs() < 10.0 {
                        -di + comb_dw * (-w) - d0_dw0 * (-w0)
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
                FmmSurvivalDist::Lognormal => {
                    let logs = aux[0].clamp(-12.0, 10.0);
                    let s = logs.exp();
                    let lnt = t.ln();
                    let w = (lnt - z) / s;
                    let lm = inv_mills(-w);
                    let (w0, lm0) = if t0i > 0.0 {
                        let ww0 = (t0i.ln() - z) / s;
                        (ww0, inv_mills(-ww0))
                    } else {
                        (0.0, 0.0)
                    };
                    let d_eta = if z_in {
                        (di * w + (1.0 - di) * lm - lm0) / s
                    } else {
                        0.0
                    };
                    let d_aux = if aux[0] > -12.0 && aux[0] < 10.0 {
                        di * (w * w - 1.0) + (1.0 - di) * lm * w - lm0 * w0
                    } else {
                        0.0
                    };
                    Some((vec![d_eta], vec![d_aux]))
                }
            }
        }
    }
}

fn survival_terms(
    dist: FmmSurvivalDist,
    aft: bool,
    t: f64,
    t0: f64,
    z: f64,
    aux: &[f64],
) -> (f64, f64, f64) {
    match dist {
        FmmSurvivalDist::Exponential => {
            let log_lam = if aft { -z } else { z };
            let lam = log_lam.exp();
            let log_s = -lam * t;
            let log_f = log_lam + log_s;
            let log_s0 = if t0 > 0.0 { -lam * t0 } else { 0.0 };
            (log_f, log_s, log_s0)
        }
        FmmSurvivalDist::Weibull => {
            let ln_p = aux[0].clamp(-10.0, 10.0);
            let p = ln_p.exp();
            let log_lam = if aft { -p * z } else { z };
            let lnt = t.ln();
            let log_s = -(log_lam + p * lnt).clamp(-500.0, 500.0).exp();
            let log_f = log_lam + ln_p + (p - 1.0) * lnt + log_s;
            let log_s0 = if t0 > 0.0 {
                -(log_lam + p * t0.ln()).clamp(-500.0, 500.0).exp()
            } else {
                0.0
            };
            (log_f, log_s, log_s0)
        }
        FmmSurvivalDist::Gamma => {
            let logs = aux[0].clamp(-10.0, 10.0);
            let s = logs.exp();
            let shape = (1.0 / (s * s)).max(1e-8);
            let log_theta = z + 2.0 * logs;
            let theta = log_theta.exp();
            let log_f = -ln_gamma(shape) - shape * log_theta + (shape - 1.0) * t.ln() - t / theta;
            let log_s = ln_gammaptail(shape, t / theta);
            let log_s0 = if t0 > 0.0 {
                ln_gammaptail(shape, t0 / theta)
            } else {
                0.0
            };
            (log_f, log_s, log_s0)
        }
        FmmSurvivalDist::Loglogistic => {
            let logs = aux[0].clamp(-10.0, 10.0);
            let s = logs.exp();
            let lnt = t.ln();
            let w = (lnt - z) / s;
            let log_s = -log1p_exp(w);
            let log_f = w - logs - lnt + 2.0 * log_s;
            let log_s0 = if t0 > 0.0 {
                let w0 = (t0.ln() - z) / s;
                -log1p_exp(w0)
            } else {
                0.0
            };
            (log_f, log_s, log_s0)
        }
        FmmSurvivalDist::Lognormal => {
            let logs = aux[0].clamp(-12.0, 10.0);
            let s = logs.exp();
            let lnt = t.ln();
            let w = (lnt - z) / s;
            let log_f = ln_normal_pdf(lnt, z, s) - lnt;
            let log_s = ln_normal_cdf(-w);
            let log_s0 = if t0 > 0.0 {
                ln_normal_cdf(-(t0.ln() - z) / s)
            } else {
                0.0
            };
            (log_f, log_s, log_s0)
        }
    }
}

/// Expected value `mu` for observation `i` in component `c`.
/// `outcome_idx` selects the response level for `ologit`/`oprobit`/`mlogit` or response eq for `ivregress`.
pub fn component_mu_obs(
    comp: &FmmComponentSpec,
    i: usize,
    etas: &[f64],
    aux: &[f64],
    outcome_idx: usize,
) -> f64 {
    match &comp.kind {
        FmmComponentKind::Pointmass { value } => *value as f64,
        FmmComponentKind::Regress => etas[0],
        FmmComponentKind::Betareg { link } => inv_link(etas[0], *link),
        FmmComponentKind::Logit => inv_link(etas[0], FmmLink::Logit),
        FmmComponentKind::Probit => inv_link(etas[0], FmmLink::Probit),
        FmmComponentKind::Cloglog => inv_link(etas[0], FmmLink::Cloglog),
        FmmComponentKind::Glm {
            family,
            link,
            binom_trials,
            ..
        } => match family {
            FmmGlmFamily::Binomial => {
                let k = binom_trials.as_ref().map(|v| v[i]).unwrap_or(1.0);
                k * inv_link(etas[0], *link)
            }
            FmmGlmFamily::Exponential => etas[0].clamp(-50.0, 50.0).exp(),
            FmmGlmFamily::Weibull => {
                let s = aux[0].clamp(-10.0, 10.0).exp();
                (ln_gamma(1.0 + 1.0 / s) + etas[0].clamp(-50.0, 50.0)).exp()
            }
            FmmGlmFamily::Gamma => etas[0].clamp(-50.0, 50.0).exp(),
            FmmGlmFamily::Lognormal => {
                let s = aux[0].clamp(-12.0, 10.0).exp();
                (etas[0] + 0.5 * s * s).clamp(-50.0, 50.0).exp()
            }
            FmmGlmFamily::Loglogistic => {
                let s = aux[0].clamp(-10.0, 10.0).exp();
                if s >= 1.0 {
                    f64::NAN
                } else {
                    (PI * s / (PI * s).sin()) * etas[0].clamp(-50.0, 50.0).exp()
                }
            }
            _ => inv_link(etas[0], *link),
        },
        FmmComponentKind::Poisson | FmmComponentKind::Nbreg { .. } => {
            etas[0].clamp(-50.0, 50.0).exp()
        }
        FmmComponentKind::Tpoisson { ll } => {
            let mu = etas[0].clamp(-50.0, 50.0).exp();
            let num = poisson_sf(ll[i] - 1.0, mu);
            let den = poisson_sf(ll[i], mu);
            mu * num / den
        }
        FmmComponentKind::Tobit { .. } | FmmComponentKind::Intreg { .. } => etas[0],
        FmmComponentKind::Truncreg { ll, ul } => {
            let sd = aux[0].max(1e-24).sqrt();
            let za = ll[i].map(|v| (v - etas[0]) / sd).unwrap_or(f64::NEG_INFINITY);
            let zb = ul[i].map(|v| (v - etas[0]) / sd).unwrap_or(f64::INFINITY);
            let pa = if za.is_finite() { normal_pdf(za) } else { 0.0 };
            let pb = if zb.is_finite() { normal_pdf(zb) } else { 0.0 };
            let fa = if za.is_finite() { normal_cdf(za) } else { 0.0 };
            let fb = if zb.is_finite() { normal_cdf(zb) } else { 1.0 };
            let den = (fb - fa).max(1e-300);
            etas[0] + sd * (pa - pb) / den
        }
        FmmComponentKind::Ologit { categories } => {
            let z = etas[0];
            let idx = outcome_idx.min(categories.len().saturating_sub(1));
            let p_hi = if idx + 1 >= categories.len() { 1.0 } else { invlogit(aux[idx] - z) };
            let p_lo = if idx == 0 { 0.0 } else { invlogit(aux[idx - 1] - z) };
            (p_hi - p_lo).clamp(0.0, 1.0)
        }
        FmmComponentKind::Oprobit { categories } => {
            let z = etas[0];
            let idx = outcome_idx.min(categories.len().saturating_sub(1));
            let p_hi = if idx + 1 >= categories.len() { 1.0 } else { normal_cdf(aux[idx] - z) };
            let p_lo = if idx == 0 { 0.0 } else { normal_cdf(aux[idx - 1] - z) };
            (p_hi - p_lo).clamp(0.0, 1.0)
        }
        FmmComponentKind::Mlogit { outcomes, base_outcome } => {
            let mut lps = Vec::with_capacity(outcomes.len());
            let mut eq = 0usize;
            for &out in outcomes {
                if (out - *base_outcome).abs() < 1e-12 {
                    lps.push(0.0);
                } else {
                    lps.push(etas[eq]);
                    eq += 1;
                }
            }
            let lse = log_sum_exp(&lps);
            let idx = outcome_idx.min(outcomes.len().saturating_sub(1));
            (lps[idx] - lse).exp()
        }
        FmmComponentKind::Ivregress { .. } => {
            let idx = outcome_idx.min(etas.len().saturating_sub(1));
            etas[idx]
        }
        FmmComponentKind::Streg { dist, aft, .. } => {
            let z = etas[0].clamp(-50.0, 50.0);
            match dist {
                FmmSurvivalDist::Exponential => {
                    if *aft { z.exp() } else { (-z).exp() }
                }
                FmmSurvivalDist::Weibull => {
                    let s = aux[0].clamp(-10.0, 10.0).exp();
                    let lm = if *aft { z } else { -z / s };
                    (ln_gamma(1.0 + 1.0 / s) + lm).exp()
                }
                FmmSurvivalDist::Gamma => z.exp(),
                FmmSurvivalDist::Loglogistic => {
                    let s = aux[0].clamp(-10.0, 10.0).exp();
                    if s >= 1.0 {
                        f64::NAN
                    } else {
                        (PI * s / (PI * s).sin()) * z.exp()
                    }
                }
                FmmSurvivalDist::Lognormal => {
                    let s = aux[0].clamp(-12.0, 10.0).exp();
                    (z + 0.5 * s * s).exp()
                }
            }
        }
    }
}

/// Cumulative distribution function `F(y)` for observation `i` in component `c`.
/// When `outcome_idx` is `None` for ordinal models, uses the observation's own category `comp.y[i]`.
pub fn component_cdf_obs(
    comp: &FmmComponentSpec,
    i: usize,
    etas: &[f64],
    aux: &[f64],
    outcome_idx: Option<usize>,
) -> Result<f64, String> {
    let y = comp.y[i];
    let resolve_ord_idx = |cats: &[f64]| -> Option<usize> {
        if let Some(oi) = outcome_idx {
            Some(oi.min(cats.len().saturating_sub(1)))
        } else if cats.is_empty() || y < cats[0] - 1e-9 {
            None
        } else {
            cats.iter().rposition(|&c| c <= y + 1e-9)
        }
    };
    Ok(match &comp.kind {
        FmmComponentKind::Mlogit { .. } => {
            return Err("[rc=198] distribution is not allowed for mlogit outcomes".to_string());
        }
        FmmComponentKind::Pointmass { value } => {
            if y >= *value as f64 - 1e-12 { 1.0 } else { 0.0 }
        }
        FmmComponentKind::Regress | FmmComponentKind::Tobit { .. } | FmmComponentKind::Intreg { .. } => {
            normal_cdf((y - etas[0]) / aux[0].max(1e-24).sqrt())
        }
        FmmComponentKind::Truncreg { ll, ul } => {
            if ll[i].is_some_and(|l| y <= l) {
                0.0
            } else if ul[i].is_some_and(|u| y >= u) {
                1.0
            } else {
                let sd = aux[0].max(1e-24).sqrt();
                let lo = ll[i].map(|v| normal_cdf((v - etas[0]) / sd)).unwrap_or(0.0);
                let hi = ul[i].map(|v| normal_cdf((v - etas[0]) / sd)).unwrap_or(1.0);
                let fy = normal_cdf((y - etas[0]) / sd);
                ((fy - lo) / (hi - lo).max(1e-300)).clamp(0.0, 1.0)
            }
        }
        FmmComponentKind::Betareg { link } => {
            if y <= 0.0 {
                0.0
            } else if y >= 1.0 {
                1.0
            } else {
                let mu = inv_link(etas[0], *link).clamp(1e-12, 1.0 - 1e-12);
                let s = aux[0].clamp(-12.0, 12.0).exp();
                let a = (mu * s).max(1e-10);
                let b = ((1.0 - mu) * s).max(1e-10);
                1.0 - ibetatail(a, b, y).unwrap_or(0.5)
            }
        }
        FmmComponentKind::Logit => {
            let p = inv_link(etas[0], FmmLink::Logit);
            if y < 0.0 { 0.0 } else if y < 1.0 { 1.0 - p } else { 1.0 }
        }
        FmmComponentKind::Probit => {
            let p = inv_link(etas[0], FmmLink::Probit);
            if y < 0.0 { 0.0 } else if y < 1.0 { 1.0 - p } else { 1.0 }
        }
        FmmComponentKind::Cloglog => {
            let p = inv_link(etas[0], FmmLink::Cloglog);
            if y < 0.0 { 0.0 } else if y < 1.0 { 1.0 - p } else { 1.0 }
        }
        FmmComponentKind::Poisson => poisson_cdf(y, etas[0].clamp(-50.0, 50.0).exp()),
        FmmComponentKind::Tpoisson { ll } => {
            let mu = etas[0].clamp(-50.0, 50.0).exp();
            if y <= ll[i] {
                0.0
            } else {
                let fl = poisson_cdf(ll[i], mu);
                let fy = poisson_cdf(y, mu);
                ((fy - fl) / (1.0 - fl).max(1e-300)).clamp(0.0, 1.0)
            }
        }
        FmmComponentKind::Nbreg { const_disp } => {
            let mu = etas[0].clamp(-50.0, 50.0).exp();
            let k_max = y.floor().max(0.0) as usize;
            let mut sum = 0.0;
            for k in 0..=k_max.min(10000) {
                sum += nb_logpdf(k as f64, mu, aux[0], *const_disp).exp();
            }
            sum.clamp(0.0, 1.0)
        }
        FmmComponentKind::Ologit { categories } => {
            match resolve_ord_idx(categories) {
                None => 0.0,
                Some(idx) if idx + 1 >= categories.len() => 1.0,
                Some(idx) => invlogit(aux[idx] - etas[0]),
            }
        }
        FmmComponentKind::Oprobit { categories } => {
            match resolve_ord_idx(categories) {
                None => 0.0,
                Some(idx) if idx + 1 >= categories.len() => 1.0,
                Some(idx) => normal_cdf(aux[idx] - etas[0]),
            }
        }
        FmmComponentKind::Streg { dist, aft, .. } => {
            let (_, log_s, _) = survival_terms(*dist, *aft, y.max(1e-300), 0.0, etas[0], aux);
            (1.0 - log_s.exp()).clamp(0.0, 1.0)
        }
        FmmComponentKind::Glm {
            family,
            link,
            binom_trials,
            nb_const_disp,
        } => match family {
            FmmGlmFamily::Gaussian => {
                let mu = if *link == FmmLink::Log { etas[0].exp() } else { etas[0] };
                normal_cdf((y - mu) / aux[0].max(1e-24).sqrt())
            }
            FmmGlmFamily::Bernoulli => {
                let p = inv_link(etas[0], *link);
                if y < 0.0 { 0.0 } else if y < 1.0 { 1.0 - p } else { 1.0 }
            }
            FmmGlmFamily::Beta => {
                if y <= 0.0 {
                    0.0
                } else if y >= 1.0 {
                    1.0
                } else {
                    let mu = inv_link(etas[0], *link).clamp(1e-12, 1.0 - 1e-12);
                    let s = aux[0].clamp(-12.0, 12.0).exp();
                    1.0 - ibetatail((mu * s).max(1e-10), ((1.0 - mu) * s).max(1e-10), y).unwrap_or(0.5)
                }
            }
            FmmGlmFamily::Binomial => {
                let n_tr = binom_trials.as_ref().map(|v| v[i]).unwrap_or(1.0).round().max(1.0);
                let p = inv_link(etas[0], *link).clamp(1e-15, 1.0 - 1e-15);
                let k = y.floor();
                if k < 0.0 {
                    0.0
                } else if k >= n_tr {
                    1.0
                } else {
                    ibetatail(k + 1.0, n_tr - k, p).unwrap_or(0.0).clamp(0.0, 1.0)
                }
            }
            FmmGlmFamily::Poisson => poisson_cdf(y, etas[0].clamp(-50.0, 50.0).exp()),
            FmmGlmFamily::NBinomial => {
                let mu = etas[0].clamp(-50.0, 50.0).exp();
                let k_max = y.floor().max(0.0) as usize;
                let mut sum = 0.0;
                for k in 0..=k_max.min(10000) {
                    sum += nb_logpdf(k as f64, mu, aux[0], *nb_const_disp).exp();
                }
                sum.clamp(0.0, 1.0)
            }
            FmmGlmFamily::Exponential => {
                let (_, log_s, _) = survival_terms(FmmSurvivalDist::Exponential, true, y.max(1e-300), 0.0, etas[0], aux);
                (1.0 - log_s.exp()).clamp(0.0, 1.0)
            }
            FmmGlmFamily::Gamma => {
                let (_, log_s, _) = survival_terms(FmmSurvivalDist::Gamma, true, y.max(1e-300), 0.0, etas[0], aux);
                (1.0 - log_s.exp()).clamp(0.0, 1.0)
            }
            FmmGlmFamily::Lognormal => {
                let (_, log_s, _) = survival_terms(FmmSurvivalDist::Lognormal, true, y.max(1e-300), 0.0, etas[0], aux);
                (1.0 - log_s.exp()).clamp(0.0, 1.0)
            }
            FmmGlmFamily::Loglogistic => {
                let (_, log_s, _) = survival_terms(FmmSurvivalDist::Loglogistic, true, y.max(1e-300), 0.0, etas[0], aux);
                (1.0 - log_s.exp()).clamp(0.0, 1.0)
            }
            FmmGlmFamily::Weibull => {
                let (_, log_s, _) = survival_terms(FmmSurvivalDist::Weibull, true, y.max(1e-300), 0.0, etas[0], aux);
                (1.0 - log_s.exp()).clamp(0.0, 1.0)
            }
        },
        FmmComponentKind::Ivregress { .. } => {
            let sd = aux[0].max(1e-24).sqrt();
            normal_cdf((y - etas[0]) / sd)
        }
    })
}

/// Survivor function `S(t)` for `streg` components.
pub fn component_survival_obs(
    comp: &FmmComponentSpec,
    i: usize,
    etas: &[f64],
    aux: &[f64],
) -> Result<f64, String> {
    match &comp.kind {
        FmmComponentKind::Streg { dist, aft, .. } => {
            let (_, log_s, _) = survival_terms(*dist, *aft, comp.y[i].max(1e-300), 0.0, etas[0], aux);
            Ok(log_s.exp().clamp(0.0, 1.0))
        }
        _ => Err("[rc=198] survival is allowed only for streg outcomes".to_string()),
    }
}

// ============================================================================
// Matrix / Cholesky / Nullspace helpers
// ============================================================================

fn cholesky_logdet_inv(a: &[Vec<f64>]) -> Option<(f64, Vec<Vec<f64>>)> {
    let d = a.len();
    let mut l = vec![vec![0.0; d]; d];
    for i in 0..d {
        for j in 0..=i {
            let mut s = a[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if s <= 1e-18 || !s.is_finite() {
                    return None;
                }
                l[i][j] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    let mut logdet = 0.0;
    for (i, row) in l.iter().enumerate() {
        logdet += 2.0 * row[i].ln();
    }
    let mut inv = vec![vec![0.0; d]; d];
    for col in 0..d {
        let mut y = vec![0.0; d];
        for i in 0..d {
            let mut s = if i == col { 1.0 } else { 0.0 };
            for k in 0..i {
                s -= l[i][k] * y[k];
            }
            y[i] = s / l[i][i];
        }
        for i in (0..d).rev() {
            let mut s = y[i];
            for k in i + 1..d {
                s -= l[k][i] * inv[k][col];
            }
            inv[i][col] = s / l[i][i];
        }
    }
    Some((logdet, inv))
}

/// Symmetrized matrix square root via Jacobi eigendecomposition (`A^{1/2}`), clamping tiny negatives.
fn sym_sqrt(a: &[Vec<f64>], inv: bool) -> Vec<Vec<f64>> {
    let n = a.len();
    let (evals, evecs) = jacobi_eigen_symmetric(a);
    let max_ev = evals.iter().cloned().fold(0.0_f64, f64::max).max(1e-12);
    let tol = 1e-12 * max_ev;
    let mut out = vec![vec![0.0; n]; n];
    for k in 0..n {
        if evals[k] <= tol {
            continue;
        }
        let w = if inv { 1.0 / evals[k].sqrt() } else { evals[k].sqrt() };
        for i in 0..n {
            for j in 0..n {
                out[i][j] += w * evecs[i][k] * evecs[j][k];
            }
        }
    }
    out
}

/// Invert symmetric PSD matrix via eigendecomposition (returns `(pinv, rank)`).
fn sym_pinv_rank(a: &[Vec<f64>]) -> (Vec<Vec<f64>>, usize) {
    let n = a.len();
    if n == 0 {
        return (Vec::new(), 0);
    }
    let mut sym = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            sym[i][j] = 0.5 * (a[i][j] + a[j][i]);
        }
    }
    let (evals, evecs) = jacobi_eigen_symmetric(&sym);
    let max_ev = evals.iter().cloned().fold(0.0_f64, |m, v| m.max(v.abs())).max(1e-14);
    let tol = 1e-10 * max_ev;
    let mut rank = 0usize;
    let mut inv = vec![vec![0.0; n]; n];
    for (k, &ev) in evals.iter().enumerate() {
        if ev > tol {
            rank += 1;
            let w = 1.0 / ev;
            for i in 0..n {
                for j in 0..n {
                    inv[i][j] += w * evecs[i][k] * evecs[j][k];
                }
            }
        }
    }
    (inv, rank)
}

/// Compute a particular solution `x0` and orthonormal nullspace basis `N` (`p x r`)
/// for linear system `A x = b` (`m x p`).
fn nullspace_reparam(a: &[Vec<f64>], b: &[f64], p: usize) -> Result<(Vec<f64>, Vec<Vec<f64>>), String> {
    let m = a.len();
    if m == 0 {
        return Ok((vec![0.0; p], Vec::new()));
    }
    // Gauss-Jordan RREF on [A | b]
    let mut aug: Vec<Vec<f64>> = a
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut r = row.clone();
            r.push(b[i]);
            r
        })
        .collect();
    let mut pivot_cols = Vec::new();
    let mut row = 0usize;
    for col in 0..p {
        if row >= m {
            break;
        }
        let mut best = row;
        let mut best_abs = aug[row][col].abs();
        for (r, ar) in aug.iter().enumerate().skip(row + 1) {
            if ar[col].abs() > best_abs {
                best_abs = ar[col].abs();
                best = r;
            }
        }
        if best_abs < 1e-12 {
            continue;
        }
        aug.swap(row, best);
        let piv = aug[row][col];
        for v in &mut aug[row] {
            *v /= piv;
        }
        for r in 0..m {
            if r == row {
                continue;
            }
            let f = aug[r][col];
            if f.abs() > 0.0 {
                for c in col..=p {
                    let sub = f * aug[row][c];
                    aug[r][c] -= sub;
                }
            }
        }
        pivot_cols.push((row, col));
        row += 1;
    }
    for r in row..m {
        if aug[r][p].abs() > 1e-9 {
            return Err("[rc=412] constraints are inconsistent".to_string());
        }
    }
    let is_piv: Vec<bool> = (0..p).map(|c| pivot_cols.iter().any(|&(_, pc)| pc == c)).collect();
    let free_cols: Vec<usize> = (0..p).filter(|&c| !is_piv[c]).collect();
    let mut x0 = vec![0.0; p];
    for &(r, pc) in &pivot_cols {
        x0[pc] = aug[r][p];
    }
    let mut basis = vec![vec![0.0; free_cols.len()]; p];
    for (k, &fc) in free_cols.iter().enumerate() {
        basis[fc][k] = 1.0;
        for &(r, pc) in &pivot_cols {
            basis[pc][k] = -aug[r][fc];
        }
    }
    // 2-pass Modified Gram-Schmidt orthonormalization so N' N = I
    let r_cols = free_cols.len();
    for k in 0..r_cols {
        for _pass in 0..2 {
            for j in 0..k {
                let mut dot = 0.0;
                for i in 0..p {
                    dot += basis[i][j] * basis[i][k];
                }
                for i in 0..p {
                    basis[i][k] -= dot * basis[i][j];
                }
            }
        }
        let norm: f64 = basis.iter().map(|row| row[k] * row[k]).sum::<f64>().sqrt();
        if norm > 1e-15 {
            for row in &mut basis {
                row[k] /= norm;
            }
        }
    }
    Ok((x0, basis))
}

fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = if m > 0 { a[0].len() } else { 0 };
    let n = if !b.is_empty() { b[0].len() } else { 0 };
    let mut out = vec![vec![0.0; n]; m];
    for i in 0..m {
        for l in 0..k {
            let a_il = a[i][l];
            if a_il == 0.0 {
                continue;
            }
            for j in 0..n {
                out[i][j] += a_il * b[l][j];
            }
        }
    }
    out
}

fn column_scale_matrix(
    x: &[Vec<f64>],
    has_cons: bool,
    weights: &[f64],
) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>) {
    let n = x.len();
    let k = if n > 0 { x[0].len() } else { 0 };
    let mut means = vec![0.0; k];
    let mut sds = vec![1.0; k];
    let k_var = if has_cons && k > 0 { k - 1 } else { k };
    let wsum: f64 = weights.iter().sum::<f64>().max(1e-12);
    for j in 0..k_var {
        let mut m = 0.0;
        for i in 0..n {
            m += weights[i] * x[i][j];
        }
        m /= wsum;
        let mut v = 0.0;
        for i in 0..n {
            let d = x[i][j] - m;
            v += weights[i] * d * d;
        }
        let sd = (v / wsum).sqrt();
        if has_cons && sd > 1e-10 {
            means[j] = m;
            sds[j] = sd;
        } else if !has_cons && sd > 1e-10 {
            means[j] = 0.0;
            sds[j] = sd;
        }
    }
    let mut xs = vec![vec![0.0; k]; n];
    for i in 0..n {
        for j in 0..k {
            xs[i][j] = (x[i][j] - means[j]) / sds[j];
        }
    }
    (xs, means, sds)
}

fn unscale_betas(beta_s: &[f64], means: &[f64], sds: &[f64], has_cons: bool) -> Vec<f64> {
    let k = beta_s.len();
    let mut beta = vec![0.0; k];
    let k_var = if has_cons && k > 0 { k - 1 } else { k };
    let mut shift = 0.0;
    for j in 0..k_var {
        beta[j] = beta_s[j] / sds[j];
        shift += beta[j] * means[j];
    }
    if has_cons && k > 0 {
        beta[k - 1] = beta_s[k - 1] - shift;
    }
    beta
}

fn scale_betas(beta: &[f64], means: &[f64], sds: &[f64], has_cons: bool) -> Vec<f64> {
    let k = beta.len();
    let mut bs = vec![0.0; k];
    let k_var = if has_cons && k > 0 { k - 1 } else { k };
    let mut shift = 0.0;
    for j in 0..k_var {
        bs[j] = beta[j] * sds[j];
        shift += beta[j] * means[j];
    }
    if has_cons && k > 0 {
        bs[k - 1] = beta[k - 1] + shift;
    }
    bs
}

// ============================================================================
// Parameter vector construction & transforms
// ============================================================================

#[allow(clippy::type_complexity)]
fn build_params_and_map(
    components: &[FmmComponentSpec],
    lcprob_z: &[Vec<f64>],
    lcprob_names: &[String],
    lcprob_has_cons: bool,
    global_lcprob: bool,
    opts: &FmmOptions,
    weights: &[f64],
) -> Result<(Vec<FmmParamMeta>, FmmParamMap, Vec<Vec<Vec<f64>>>, Vec<Option<Vec<Vec<f64>>>>, Vec<Vec<Vec<f64>>>, Vec<Vec<f64>>), String> {
    let g = components.len();
    let mut params: Vec<FmmParamMeta> = Vec::new();
    let mut lc_full_idx = vec![Vec::new(); g];
    let mut comp_coef_idx: Vec<Vec<Vec<usize>>> = vec![Vec::new(); g];
    let mut comp_aux_idx: Vec<Vec<usize>> = vec![Vec::new(); g];

    // 1. Scale Z matrices and X matrices
    let mut lc_z_scaled: Vec<Vec<Vec<f64>>> = Vec::with_capacity(g);
    let mut lc_z_means: Vec<Vec<f64>> = Vec::with_capacity(g);
    let mut lc_z_sds: Vec<Vec<f64>> = Vec::with_capacity(g);
    let (gz_s, gz_m, gz_sd) = column_scale_matrix(lcprob_z, lcprob_has_cons, weights);
    for comp in components {
        if let Some(ref cz) = comp.lcprob_z {
            let (zs, zm, zsd) = column_scale_matrix(cz, comp.lcprob_has_cons, weights);
            lc_z_scaled.push(zs);
            lc_z_means.push(zm);
            lc_z_sds.push(zsd);
        } else {
            lc_z_scaled.push(gz_s.clone());
            lc_z_means.push(gz_m.clone());
            lc_z_sds.push(gz_sd.clone());
        }
    }

    let mut comp_x_scaled: Vec<Vec<Vec<f64>>> = Vec::with_capacity(g);
    let mut comp_x_means: Vec<Vec<f64>> = Vec::with_capacity(g);
    let mut comp_x_sds: Vec<Vec<f64>> = Vec::with_capacity(g);
    let mut iv_z_scaled: Vec<Option<Vec<Vec<f64>>>> = Vec::with_capacity(g);
    let mut iv_z_means: Vec<Vec<f64>> = Vec::with_capacity(g);
    let mut iv_z_sds: Vec<Vec<f64>> = Vec::with_capacity(g);
    let mut comp_lnvar_floor: Vec<f64> = Vec::with_capacity(g);

    let wsum: f64 = weights.iter().sum::<f64>().max(1e-12);
    for comp in components {
        let (xs, xm, xsd) = column_scale_matrix(&comp.x, comp.has_cons, weights);
        comp_x_scaled.push(xs);
        comp_x_means.push(xm);
        comp_x_sds.push(xsd);
        if let FmmComponentKind::Ivregress { ref z_mat, z_has_cons, .. } = comp.kind {
            let (zs, zm, zsd) = column_scale_matrix(z_mat, z_has_cons, weights);
            iv_z_scaled.push(Some(zs));
            iv_z_means.push(zm);
            iv_z_sds.push(zsd);
        } else {
            iv_z_scaled.push(None);
            iv_z_means.push(Vec::new());
            iv_z_sds.push(Vec::new());
        }
        // Compute variance floor relative to outcome variance (critical for small-scale data like stamp.dta!)
        let ym: f64 = comp.y.iter().zip(weights).filter(|(y, _)| y.is_finite()).map(|(y, w)| y * w).sum::<f64>() / wsum;
        let yv: f64 = comp.y.iter().zip(weights).filter(|(y, _)| y.is_finite()).map(|(y, w)| w * (y - ym).powi(2)).sum::<f64>() / wsum;
        let v_floor = (yv * 1e-12).max(1e-24);
        comp_lnvar_floor.push(v_floor.ln());
    }

    // 2. Build latent class probability parameters
    let mut tying_map: HashMap<(String, String, ParamClass), (usize, usize, f64)> = HashMap::new();
    let mut pending_coef_eqs: Vec<(usize, usize)> = Vec::new();
    let mut next_tied = 0usize;
    let mut full_to_tied: Vec<usize> = Vec::new();

    for (c, comp) in components.iter().enumerate() {
        if c == opts.lcbase {
            continue;
        }
        let eq = format!("{}.{}", c + 1, opts.lclabel);
        let z_names = if let Some(ref cn) = comp.lcprob_names {
            cn.as_slice()
        } else {
            lcprob_names
        };
        let z_has_cons = if comp.lcprob_z.is_some() {
            comp.lcprob_has_cons
        } else {
            lcprob_has_cons
        };
        for (j, name) in z_names.iter().enumerate() {
            let is_int = z_has_cons && j + 1 == z_names.len();
            let col = if is_int { "_cons".to_string() } else { name.clone() };
            let legend = if eq.starts_with('/') && col.ends_with(&format!(".{}", opts.lclabel)) {
                format!("{eq}#{col}")
            } else {
                format!("{eq}:{col}")
            };
            let idx = params.len();
            lc_full_idx[c].push(idx);
            full_to_tied.push(next_tied);
            params.push(FmmParamMeta {
                eq: eq.clone(),
                col: col.clone(),
                legend,
                display_name: col,
                class_idx: Some(c),
                is_lcprob: true,
                is_aux: false,
                pclass: ParamClass::LcProb,
                transform: ParamTransform::Identity,
                tied_group: next_tied,
                is_intercept: is_int,
                sub_eq: 0,
                aux_idx: 0,
                mvn_entry: None,
            });
            next_tied += 1;
        }
    }

    let _ = global_lcprob;

    // 3. Build structural + auxiliary parameters for each non-pointmass component
    for (c, comp) in components.iter().enumerate() {
        if comp.kind.is_pointmass() {
            continue;
        }
        let cnum = c + 1;
        let clbl = format!("{cnum}.{}", opts.lclabel);
        let dep = if matches!(comp.kind, FmmComponentKind::Streg { .. }) {
            "_t".to_string()
        } else {
            comp.depvar_name.clone()
        };

        let mut push_param = |eq: String,
                              col: String,
                              display_name: String,
                              pclass: ParamClass,
                              transform: ParamTransform,
                              is_aux: bool,
                              is_int: bool,
                              sub_eq: usize,
                              aux_idx: usize,
                              tie_key: Option<(String, String)>,
                              tie_sd: f64,
                              mvn_entry: Option<(usize, usize, usize)>|
         -> usize {
            let idx = params.len();
            // Never tie intercepts via full_to_tied: posted intercepts depend on mean/sd
            // of slopes and must be equated in posted space via linear constraints instead.
            let tied = if opts.lcinvariant.includes(pclass) && !is_int {
                if let Some((tk_eq, tk_nm)) = tie_key {
                    let key = (tk_eq, tk_nm, pclass);
                    if let Some(&(tg, j0, sd0)) = tying_map.get(&key) {
                        if pclass == ParamClass::Coef && (tie_sd - sd0).abs() > 1e-12 * sd0.max(1.0)
                        {
                            let new_tg = next_tied;
                            next_tied += 1;
                            pending_coef_eqs.push((j0, idx));
                            new_tg
                        } else {
                            tg
                        }
                    } else {
                        let tg = next_tied;
                        next_tied += 1;
                        tying_map.insert(key, (tg, idx, tie_sd));
                        tg
                    }
                } else {
                    let tg = next_tied;
                    next_tied += 1;
                    tg
                }
            } else {
                let tg = next_tied;
                next_tied += 1;
                tg
            };
            let legend = if eq.starts_with('/') && col.ends_with(&format!(".{}", opts.lclabel)) {
                format!("{eq}#{col}")
            } else {
                format!("{eq}:{col}")
            };
            full_to_tied.push(tied);
            params.push(FmmParamMeta {
                eq,
                col,
                legend,
                display_name,
                class_idx: Some(c),
                is_lcprob: false,
                is_aux,
                pclass,
                transform,
                tied_group: tied,
                is_intercept: is_int,
                sub_eq,
                aux_idx,
                mvn_entry,
            });
            idx
        };

        match &comp.kind {
            FmmComponentKind::Mlogit { outcomes, base_outcome } => {
                let mut eq_idx = 0usize;
                for &out in outcomes {
                    if (out - *base_outcome).abs() < 1e-12 {
                        continue;
                    }
                    let out_lbl = fmt_num_compact(out);
                    let eq_nm = format!("{out_lbl}.{dep}");
                    let mut idxs = Vec::new();
                    for (j, nm) in comp.x_names.iter().enumerate() {
                        let is_int = comp.has_cons && j + 1 == comp.x_names.len();
                        let (col, disp, pclass) = if is_int {
                            (clbl.clone(), "_cons".to_string(), ParamClass::Cons)
                        } else {
                            (class_interact_col(nm, &clbl), nm.clone(), ParamClass::Coef)
                        };
                        let sd = if is_int { 1.0 } else { comp_x_sds[c].get(j).copied().unwrap_or(1.0) };
                        let idx = push_param(
                            eq_nm.clone(),
                            col,
                            disp,
                            pclass,
                            ParamTransform::Identity,
                            false,
                            is_int,
                            eq_idx,
                            0,
                            Some((eq_nm.clone(), nm.clone())),
                            sd,
                            None,
                        );
                        idxs.push(idx);
                    }
                    comp_coef_idx[c].push(idxs);
                    eq_idx += 1;
                }
            }
            FmmComponentKind::Ivregress { endog_names, z_names, z_has_cons, .. } => {
                // Main equation y
                let mut idxs = Vec::new();
                for (j, nm) in comp.x_names.iter().enumerate() {
                    let is_int = comp.has_cons && j + 1 == comp.x_names.len();
                    let (col, disp, pclass) = if is_int {
                        (clbl.clone(), "_cons".to_string(), ParamClass::Cons)
                    } else {
                        (class_interact_col(nm, &clbl), nm.clone(), ParamClass::Coef)
                    };
                    let sd = if is_int { 1.0 } else { comp_x_sds[c].get(j).copied().unwrap_or(1.0) };
                    idxs.push(push_param(
                        dep.clone(),
                        col,
                        disp,
                        pclass,
                        ParamTransform::Identity,
                        false,
                        is_int,
                        0,
                        0,
                        Some((dep.clone(), nm.clone())),
                        sd,
                        None,
                    ));
                }
                comp_coef_idx[c].push(idxs);
                // Reduced-form endogenous equations
                for (e_i, ename) in endog_names.iter().enumerate() {
                    let mut eidxs = Vec::new();
                    for (j, nm) in z_names.iter().enumerate() {
                        let is_int = *z_has_cons && j + 1 == z_names.len();
                        let (col, disp, pclass) = if is_int {
                            (clbl.clone(), "_cons".to_string(), ParamClass::Cons)
                        } else {
                            (class_interact_col(nm, &clbl), nm.clone(), ParamClass::Coef)
                        };
                        let sd = if is_int { 1.0 } else { iv_z_sds[c].get(j).copied().unwrap_or(1.0) };
                        eidxs.push(push_param(
                            ename.clone(),
                            col,
                            disp,
                            pclass,
                            ParamTransform::Identity,
                            false,
                            is_int,
                            1 + e_i,
                            0,
                            Some((ename.clone(), nm.clone())),
                            sd,
                            None,
                        ));
                    }
                    comp_coef_idx[c].push(eidxs);
                }
            }
            _ => {
                let mut idxs = Vec::new();
                for (j, nm) in comp.x_names.iter().enumerate() {
                    let is_int = comp.has_cons && j + 1 == comp.x_names.len();
                    let (col, disp, pclass) = if is_int {
                        (clbl.clone(), "_cons".to_string(), ParamClass::Cons)
                    } else {
                        (class_interact_col(nm, &clbl), nm.clone(), ParamClass::Coef)
                    };
                    let sd = if is_int { 1.0 } else { comp_x_sds[c].get(j).copied().unwrap_or(1.0) };
                    idxs.push(push_param(
                        dep.clone(),
                        col,
                        disp,
                        pclass,
                        ParamTransform::Identity,
                        false,
                        is_int,
                        0,
                        0,
                        Some((dep.clone(), nm.clone())),
                        sd,
                        None,
                    ));
                }
                comp_coef_idx[c].push(idxs);
            }
        }

        // Auxiliary parameters
        let n_aux = comp.kind.n_aux();
        match &comp.kind {
            FmmComponentKind::Regress
            | FmmComponentKind::Intreg { .. }
            | FmmComponentKind::Tobit { .. }
            | FmmComponentKind::Truncreg { .. }
            | FmmComponentKind::Glm { family: FmmGlmFamily::Gaussian, .. } => {
                let raw_var = format!("var(e.{dep})");
                let eq = format!("/{raw_var}");
                let idx = push_param(
                    eq.clone(),
                    clbl.clone(),
                    abbrev_var_label(&raw_var),
                    ParamClass::ErrVar,
                    ParamTransform::ExpVariance,
                    true,
                    false,
                    0,
                    0,
                    Some((eq, "var".to_string())),
                    1.0,
                    None,
                );
                comp_aux_idx[c].push(idx);
            }
            FmmComponentKind::Betareg { .. } | FmmComponentKind::Glm { family: FmmGlmFamily::Beta, .. } => {
                let eq = format!("/{dep}");
                let idx = push_param(
                    eq,
                    format!("logs#{clbl}"),
                    "logs".to_string(),
                    ParamClass::Scale,
                    ParamTransform::LogScale,
                    true,
                    false,
                    0,
                    0,
                    Some((format!("/{dep}"), "logs".to_string())),
                    1.0,
                    None,
                );
                comp_aux_idx[c].push(idx);
            }
            FmmComponentKind::Nbreg { const_disp }
            | FmmComponentKind::Glm {
                family: FmmGlmFamily::NBinomial,
                nb_const_disp: const_disp,
                ..
            } => {
                let nm = if *const_disp { "lndelta" } else { "lnalpha" };
                let eq = format!("/{dep}");
                let idx = push_param(
                    eq.clone(),
                    format!("{nm}#{clbl}"),
                    nm.to_string(),
                    ParamClass::Scale,
                    ParamTransform::LogScale,
                    true,
                    false,
                    0,
                    0,
                    Some((eq, nm.to_string())),
                    1.0,
                    None,
                );
                comp_aux_idx[c].push(idx);
            }
            FmmComponentKind::Streg { dist, .. } => {
                if n_aux == 1 {
                    let nm = match dist {
                        FmmSurvivalDist::Weibull => "ln_p",
                        FmmSurvivalDist::Gamma => "ln_gam",
                        FmmSurvivalDist::Loglogistic => "ln_gam",
                        FmmSurvivalDist::Lognormal => "ln_sig",
                        FmmSurvivalDist::Exponential => unreachable!(),
                    };
                    let eq = "/_t".to_string();
                    let idx = push_param(
                        eq.clone(),
                        format!("{nm}#{clbl}"),
                        nm.to_string(),
                        ParamClass::Scale,
                        ParamTransform::LogScale,
                        true,
                        false,
                        0,
                        0,
                        Some((eq, nm.to_string())),
                        1.0,
                        None,
                    );
                    comp_aux_idx[c].push(idx);
                }
            }
            FmmComponentKind::Glm { family, .. } if n_aux == 1 => {
                let nm = match family {
                    FmmGlmFamily::Weibull => "ln_p",
                    FmmGlmFamily::Lognormal => "ln_sig",
                    _ => "ln_gam",
                };
                let eq = format!("/{dep}");
                let idx = push_param(
                    eq.clone(),
                    format!("{nm}#{clbl}"),
                    nm.to_string(),
                    ParamClass::Scale,
                    ParamTransform::LogScale,
                    true,
                    false,
                    0,
                    0,
                    Some((eq, nm.to_string())),
                    1.0,
                    None,
                );
                comp_aux_idx[c].push(idx);
            }
            FmmComponentKind::Ologit { categories } | FmmComponentKind::Oprobit { categories } => {
                let k_cut = categories.len().saturating_sub(1);
                for a in 0..k_cut {
                    let nm = format!("cut{}", a + 1);
                    let eq = format!("/{dep}");
                    let tf = if a == 0 {
                        ParamTransform::FirstCut
                    } else {
                        ParamTransform::IncCut
                    };
                    let idx = push_param(
                        eq.clone(),
                        format!("{nm}#{clbl}"),
                        format!("/{nm}"),
                        ParamClass::Cons,
                        tf,
                        true,
                        false,
                        0,
                        a,
                        Some((eq, nm)),
                        1.0,
                        None,
                    );
                    comp_aux_idx[c].push(idx);
                }
            }
            FmmComponentKind::Ivregress { endog_names, .. } => {
                let mut names = vec![dep.clone()];
                names.extend(endog_names.iter().cloned());
                let d = names.len();
                let mut a_idx = 0usize;
                for r in 0..d {
                    for cc in 0..=r {
                        let raw_nm = if r == cc {
                            format!("var(e.{})", names[r])
                        } else {
                            format!("cov(e.{},e.{})", names[r], names[cc])
                        };
                        let eq = format!("/{raw_nm}");
                        let idx = push_param(
                            eq.clone(),
                            clbl.clone(),
                            raw_nm,
                            ParamClass::ErrVar,
                            ParamTransform::MvnVarOrCov,
                            true,
                            false,
                            0,
                            a_idx,
                            Some((eq, "mvn".to_string())),
                            1.0,
                            Some((d, r, cc)),
                        );
                        comp_aux_idx[c].push(idx);
                        a_idx += 1;
                    }
                }
            }
            _ => {}
        }
    }

    let k_full = params.len();
    let p_tied = next_tied;

    // 3b. Internal posted-space constraints for lcinvariant(cons) and mismatched-SD lcinvariant(coef).
    // Kept separate from opts.constraints so e(Cns) reports only user-specified constraints.
    let mut internal_constraints: Vec<(Vec<f64>, f64)> = Vec::new();
    for (j0, jr) in pending_coef_eqs {
        let mut a = vec![0.0; k_full];
        a[jr] = 1.0;
        a[j0] = -1.0;
        internal_constraints.push((a, 0.0));
    }
    if opts.lcinvariant.cons {
        let mut int_groups: Vec<(String, Vec<usize>)> = Vec::new();
        for (j, pm) in params.iter().enumerate() {
            if !pm.is_lcprob && !pm.is_aux && pm.is_intercept {
                let eq_low = pm.eq.to_ascii_lowercase();
                if let Some((_, v)) = int_groups.iter_mut().find(|(k, _)| *k == eq_low) {
                    v.push(j);
                } else {
                    int_groups.push((eq_low, vec![j]));
                }
            }
        }
        for (_, grp) in int_groups {
            if grp.len() >= 2 {
                let j0 = grp[0];
                for &jr in &grp[1..] {
                    let mut a = vec![0.0; k_full];
                    a[jr] = 1.0;
                    a[j0] = -1.0;
                    internal_constraints.push((a, 0.0));
                }
            }
        }
    }

    // 4. Build constraint nullspace in scaled tied coordinates using exact posted->scaled map
    let (p_free, theta0, null_basis) = if internal_constraints.is_empty() && opts.constraints.is_empty() {
        (p_tied, vec![0.0; p_tied], None)
    } else {
        let mut mat: Vec<Vec<f64>> = Vec::new();
        let mut rhs_v: Vec<f64> = Vec::new();
        for (a_full, rhs) in internal_constraints.iter().chain(opts.constraints.iter()) {
            let mut a_tied = vec![0.0; p_tied];
            let mut adj_rhs = *rhs;
            let nz: Vec<(usize, f64)> = a_full
                .iter()
                .enumerate()
                .filter_map(|(j, &coef)| (coef.abs() >= 1e-15).then_some((j, coef)))
                .collect();
            let nonlin: Vec<(usize, f64)> = nz
                .iter()
                .copied()
                .filter(|&(j, _)| {
                    params[j].is_aux
                        && matches!(
                            params[j].transform,
                            ParamTransform::ExpVariance
                                | ParamTransform::IncCut
                                | ParamTransform::MvnVarOrCov
                        )
                })
                .collect();
            if !nonlin.is_empty() {
                let all_exp_var = nonlin.len() == nz.len()
                    && nonlin
                        .iter()
                        .all(|&(j, _)| params[j].transform == ParamTransform::ExpVariance);
                if all_exp_var && nonlin.len() == 1 {
                    let (j, c_coef) = nonlin[0];
                    let target = adj_rhs / c_coef;
                    if !(target > 0.0 && target.is_finite()) {
                        return Err("[rc=198] invalid variance constraint: variance must be positive".to_string());
                    }
                    a_tied[full_to_tied[j]] = 1.0;
                    adj_rhs = target.ln();
                } else if all_exp_var && nonlin.len() == 2 && adj_rhs.abs() < 1e-12 {
                    let (j1, c1) = nonlin[0];
                    let (j2, c2) = nonlin[1];
                    let ratio = -c2 / c1;
                    if !(ratio > 0.0 && ratio.is_finite()) {
                        return Err("[rc=198] nonlinear constraint on auxiliary parameter is not supported in fmm".to_string());
                    }
                    a_tied[full_to_tied[j1]] += 1.0;
                    a_tied[full_to_tied[j2]] -= 1.0;
                    adj_rhs = ratio.ln();
                } else {
                    return Err("[rc=198] nonlinear constraint on auxiliary parameter is not supported in fmm".to_string());
                }
            } else {
                for (j, coef) in nz {
                    let pm = &params[j];
                    let tg = full_to_tied[j];
                    if let Some(c) = pm.class_idx {
                        if pm.is_lcprob {
                            let idxs = &lc_full_idx[c];
                            if pm.is_intercept {
                                a_tied[tg] += coef;
                                let k_var = idxs.len().saturating_sub(1);
                                for p in 0..k_var {
                                    let mn = lc_z_means[c].get(p).copied().unwrap_or(0.0);
                                    let sd = lc_z_sds[c].get(p).copied().unwrap_or(1.0);
                                    a_tied[full_to_tied[idxs[p]]] -= coef * (mn / sd);
                                }
                            } else {
                                let sd = get_lc_sd(&lc_z_sds[c], pm, idxs, j);
                                a_tied[tg] += coef / sd;
                            }
                        } else if !pm.is_aux {
                            let idxs = &comp_coef_idx[c][pm.sub_eq];
                            if pm.is_intercept {
                                a_tied[tg] += coef;
                                let k_var = idxs.len().saturating_sub(1);
                                let (mns, sds) = if matches!(components[c].kind, FmmComponentKind::Ivregress { .. }) && pm.sub_eq > 0 {
                                    (&iv_z_means[c], &iv_z_sds[c])
                                } else {
                                    (&comp_x_means[c], &comp_x_sds[c])
                                };
                                for p in 0..k_var {
                                    let mn = mns.get(p).copied().unwrap_or(0.0);
                                    let sd = sds.get(p).copied().unwrap_or(1.0);
                                    a_tied[full_to_tied[idxs[p]]] -= coef * (mn / sd);
                                }
                            } else {
                                let (sd, _) = get_comp_sd_mean(
                                    &components[c],
                                    &comp_x_sds[c],
                                    &comp_x_means[c],
                                    &iv_z_sds[c],
                                    &iv_z_means[c],
                                    pm,
                                    idxs,
                                    j,
                                );
                                a_tied[tg] += coef / sd;
                            }
                        } else {
                            a_tied[tg] += coef;
                        }
                    }
                }
            }
            if a_tied.iter().any(|v| v.abs() > 1e-15) {
                mat.push(a_tied);
                rhs_v.push(adj_rhs);
            } else if adj_rhs.abs() > 1e-9 {
                return Err("[rc=412] constraints are inconsistent".to_string());
            }
        }
        if mat.is_empty() {
            (p_tied, vec![0.0; p_tied], None)
        } else {
            let (x0, basis) = nullspace_reparam(&mat, &rhs_v, p_tied)?;
            let pf = if basis.is_empty() { 0 } else { basis[0].len() };
            (pf, x0, Some(basis))
        }
    };

    let map = FmmParamMap {
        k_full,
        p_tied,
        full_to_tied,
        tied_to_unscaled_shift: vec![0.0; p_tied],
        tied_to_unscaled_scale: vec![1.0; p_tied],
        p_free,
        theta0,
        null_basis,
        lc_full_idx,
        comp_coef_idx,
        comp_aux_idx,
        comp_x_means,
        comp_x_sds,
        iv_z_means,
        iv_z_sds,
        lc_z_means: lc_z_means.clone(),
        lc_z_sds,
        comp_lnvar_floor,
    };

    Ok((params, map, comp_x_scaled, iv_z_scaled, lc_z_scaled, lc_z_means))
}

fn get_lc_sd(sds: &[f64], pm: &FmmParamMeta, idxs: &[usize], j: usize) -> f64 {
    if pm.is_intercept {
        1.0
    } else if let Some(pos) = idxs.iter().position(|&x| x == j) {
        sds.get(pos).copied().unwrap_or(1.0)
    } else {
        1.0
    }
}

#[allow(clippy::too_many_arguments)]
fn get_comp_sd_mean(
    comp: &FmmComponentSpec,
    xsds: &[f64],
    xmeans: &[f64],
    zsds: &[f64],
    zmeans: &[f64],
    pm: &FmmParamMeta,
    eq_idxs: &[usize],
    j: usize,
) -> (f64, f64) {
    if pm.is_intercept {
        return (1.0, 0.0);
    }
    let pos = eq_idxs.iter().position(|&x| x == j).unwrap_or(0);
    if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && pm.sub_eq > 0 {
        (zsds.get(pos).copied().unwrap_or(1.0), zmeans.get(pos).copied().unwrap_or(0.0))
    } else {
        (xsds.get(pos).copied().unwrap_or(1.0), xmeans.get(pos).copied().unwrap_or(0.0))
    }
}

fn class_interact_col(nm: &str, clbl: &str) -> String {
    let fx = fv_interaction_name(nm);
    let is_factor = fx.chars().next().is_some_and(|ch| ch.is_ascii_digit());
    if is_factor {
        format!("{fx}#{clbl}")
    } else {
        format!("{clbl}#{fx}")
    }
}

fn fv_interaction_name(nm: &str) -> String {
    if nm.contains('#') {
        return nm
            .split('#')
            .map(fv_interaction_name)
            .collect::<Vec<_>>()
            .join("#");
    }
    if nm.contains('.') {
        nm.to_string()
    } else {
        format!("c.{nm}")
    }
}

pub fn abbrev_var_label(s: &str) -> String {
    if s.len() <= 13 {
        return s.to_string();
    }
    // Truncate inside var(e.<name>) -> var(e.lmed~p) matching Stata 12-char column stub
    if let Some(inner) = s.strip_prefix("var(e.").and_then(|r| r.strip_suffix(')')) {
        let head = &inner[..4.min(inner.len())];
        let tail = &inner[inner.len().saturating_sub(1)..];
        return format!("var(e.{head}~{tail})");
    }
    format!("{}~{}", &s[..10], &s[s.len() - 1..])
}

fn fmt_num_compact(v: f64) -> String {
    if (v - v.round()).abs() < 1e-12 {
        format!("{}", v.round() as i64)
    } else {
        format!("{v}")
    }
}

/// Expand free vector `v` (`p_free`) -> tied scaled vector `u_tied` (`p_tied`).
fn expand_free_to_tied(v: &[f64], map: &FmmParamMap) -> Vec<f64> {
    if let Some(ref nb) = map.null_basis {
        let mut out = map.theta0.clone();
        for i in 0..map.p_tied {
            let mut s = 0.0;
            for (k, &vk) in v.iter().enumerate() {
                s += nb[i][k] * vk;
            }
            out[i] += s;
        }
        out
    } else {
        v.to_vec()
    }
}

/// Unpack unconstrained scaled vector `v` -> **posted** Stata parameter vector `theta` (`k_full`).
pub fn unpack_free_to_posted(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
) -> Vec<f64> {
    let u_tied = expand_free_to_tied(v, map);
    let mut u_full = vec![0.0; map.k_full];
    for (j, &tg) in map.full_to_tied.iter().enumerate() {
        u_full[j] = u_tied[tg];
    }
    let mut theta = vec![0.0; map.k_full];

    // Latent class probability params
    for (c, idxs) in map.lc_full_idx.iter().enumerate() {
        if c == lcbase || idxs.is_empty() {
            continue;
        }
        let bs: Vec<f64> = idxs.iter().map(|&j| u_full[j]).collect();
        let has_cons = params[*idxs.last().unwrap()].is_intercept;
        let b = unscale_betas(&bs, &map.lc_z_means[c], &map.lc_z_sds[c], has_cons);
        for (p, &j) in idxs.iter().enumerate() {
            theta[j] = b[p];
        }
    }

    // Component structural & auxiliary params
    for (c, comp) in components.iter().enumerate() {
        if comp.kind.is_pointmass() {
            continue;
        }
        for (eq, idxs) in map.comp_coef_idx[c].iter().enumerate() {
            if idxs.is_empty() {
                continue;
            }
            let bs: Vec<f64> = idxs.iter().map(|&j| u_full[j]).collect();
            let has_cons = params[*idxs.last().unwrap()].is_intercept;
            let (mns, sds) = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                (&map.iv_z_means[c], &map.iv_z_sds[c])
            } else {
                (&map.comp_x_means[c], &map.comp_x_sds[c])
            };
            let b = unscale_betas(&bs, mns, sds, has_cons);
            for (p, &j) in idxs.iter().enumerate() {
                theta[j] = b[p];
            }
        }
        let aidxs = &map.comp_aux_idx[c];
        if aidxs.is_empty() {
            continue;
        }
        match &comp.kind {
            FmmComponentKind::Ologit { .. } | FmmComponentKind::Oprobit { .. } => {
                let mut prev = 0.0;
                for (a, &j) in aidxs.iter().enumerate() {
                    let val = if a == 0 {
                        u_full[j]
                    } else {
                        prev + u_full[j].clamp(-15.0, 15.0).exp()
                    };
                    theta[j] = val;
                    prev = val;
                }
            }
            FmmComponentKind::Ivregress { endog_names, .. } => {
                let d = 1 + endog_names.len();
                let mut l = vec![vec![0.0; d]; d];
                let mut p = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        let raw = u_full[aidxs[p]];
                        l[r][cc] = if r == cc {
                            raw.clamp(-12.0, 12.0).exp()
                        } else {
                            raw
                        };
                        p += 1;
                    }
                }
                let mut p2 = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        let mut s = 0.0;
                        for k in 0..=cc {
                            s += l[r][k] * l[cc][k];
                        }
                        theta[aidxs[p2]] = s;
                        p2 += 1;
                    }
                }
            }
            _ => {
                let floor = map.comp_lnvar_floor[c];
                for &j in aidxs {
                    match params[j].transform {
                        ParamTransform::ExpVariance => {
                            theta[j] = u_full[j].clamp(floor, 35.0).exp();
                        }
                        _ => {
                            theta[j] = u_full[j];
                        }
                    }
                }
            }
        }
    }
    theta
}

/// Extract per-class **scaled** linear predictions & **posted** aux vectors from free `v`.
struct UnpackedScaled {
    /// `lc_gamma[c]` has length `lc_z_scaled[c][0].len()` (empty for base class).
    lc_gamma: Vec<Vec<f64>>,
    /// `comp_beta[c][eq]` has scaled coefficients for equation `eq` of class `c`.
    comp_beta: Vec<Vec<Vec<f64>>>,
    /// `comp_aux[c]` has posted-scale aux vector for component `c`.
    comp_aux: Vec<Vec<f64>>,
}

fn unpack_free_to_scaled(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
) -> UnpackedScaled {
    let u_tied = expand_free_to_tied(v, map);
    let mut u_full = vec![0.0; map.k_full];
    for (j, &tg) in map.full_to_tied.iter().enumerate() {
        u_full[j] = u_tied[tg];
    }
    let g = components.len();
    let mut lc_gamma = vec![Vec::new(); g];
    for (c, idxs) in map.lc_full_idx.iter().enumerate() {
        if c != lcbase {
            lc_gamma[c] = idxs.iter().map(|&j| u_full[j]).collect();
        }
    }
    let mut comp_beta = vec![Vec::new(); g];
    let mut comp_aux = vec![Vec::new(); g];
    for (c, comp) in components.iter().enumerate() {
        if comp.kind.is_pointmass() {
            continue;
        }
        for idxs in &map.comp_coef_idx[c] {
            comp_beta[c].push(idxs.iter().map(|&j| u_full[j]).collect());
        }
        let aidxs = &map.comp_aux_idx[c];
        if aidxs.is_empty() {
            continue;
        }
        match &comp.kind {
            FmmComponentKind::Ologit { .. } | FmmComponentKind::Oprobit { .. } => {
                let mut prev = 0.0;
                for (a, &j) in aidxs.iter().enumerate() {
                    let val = if a == 0 {
                        u_full[j]
                    } else {
                        prev + u_full[j].clamp(-15.0, 15.0).exp()
                    };
                    comp_aux[c].push(val);
                    prev = val;
                }
            }
            FmmComponentKind::Ivregress { endog_names, .. } => {
                let d = 1 + endog_names.len();
                let mut l = vec![vec![0.0; d]; d];
                let mut p = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        let raw = u_full[aidxs[p]];
                        l[r][cc] = if r == cc {
                            raw.clamp(-12.0, 12.0).exp()
                        } else {
                            raw
                        };
                        p += 1;
                    }
                }
                for r in 0..d {
                    for cc in 0..=r {
                        let mut s = 0.0;
                        for k in 0..=cc {
                            s += l[r][k] * l[cc][k];
                        }
                        comp_aux[c].push(s);
                    }
                }
            }
            _ => {
                let floor = map.comp_lnvar_floor[c];
                for &j in aidxs {
                    if params[j].transform == ParamTransform::ExpVariance {
                        comp_aux[c].push(u_full[j].clamp(floor, 35.0).exp());
                    } else {
                        comp_aux[c].push(u_full[j]);
                    }
                }
            }
        }
    }
    UnpackedScaled {
        lc_gamma,
        comp_beta,
        comp_aux,
    }
}

/// Pack a posted `from(b)` parameter vector into free scaled vector `v`.
fn pack_posted_to_free(
    b_posted: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
) -> Vec<f64> {
    let mut u_tied = vec![0.0; map.p_tied];
    let mut counts = vec![0usize; map.p_tied];
    for (c, idxs) in map.lc_full_idx.iter().enumerate() {
        if c == lcbase || idxs.is_empty() {
            continue;
        }
        let b: Vec<f64> = idxs.iter().map(|&j| b_posted[j]).collect();
        let has_cons = params[*idxs.last().unwrap()].is_intercept;
        let bs = scale_betas(&b, &map.lc_z_means[c], &map.lc_z_sds[c], has_cons);
        for (p, &j) in idxs.iter().enumerate() {
            let tg = map.full_to_tied[j];
            u_tied[tg] += bs[p];
            counts[tg] += 1;
        }
    }
    for (c, comp) in components.iter().enumerate() {
        if comp.kind.is_pointmass() {
            continue;
        }
        for (eq, idxs) in map.comp_coef_idx[c].iter().enumerate() {
            if idxs.is_empty() {
                continue;
            }
            let b: Vec<f64> = idxs.iter().map(|&j| b_posted[j]).collect();
            let has_cons = params[*idxs.last().unwrap()].is_intercept;
            let (mns, sds) = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                (&map.iv_z_means[c], &map.iv_z_sds[c])
            } else {
                (&map.comp_x_means[c], &map.comp_x_sds[c])
            };
            let bs = scale_betas(&b, mns, sds, has_cons);
            for (p, &j) in idxs.iter().enumerate() {
                let tg = map.full_to_tied[j];
                u_tied[tg] += bs[p];
                counts[tg] += 1;
            }
        }
        let aidxs = &map.comp_aux_idx[c];
        if aidxs.is_empty() {
            continue;
        }
        match &comp.kind {
            FmmComponentKind::Ologit { .. } | FmmComponentKind::Oprobit { .. } => {
                let mut prev = 0.0;
                for (a, &j) in aidxs.iter().enumerate() {
                    let val = if a == 0 {
                        b_posted[j]
                    } else {
                        (b_posted[j] - prev).max(1e-4).ln()
                    };
                    prev = b_posted[j];
                    let tg = map.full_to_tied[j];
                    u_tied[tg] += val;
                    counts[tg] += 1;
                }
            }
            FmmComponentKind::Ivregress { endog_names, .. } => {
                let d = 1 + endog_names.len();
                let mut sig = vec![vec![0.0; d]; d];
                let mut p = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        sig[r][cc] = b_posted[aidxs[p]];
                        sig[cc][r] = sig[r][cc];
                        p += 1;
                    }
                }
                let mut l = vec![vec![0.0; d]; d];
                for i in 0..d {
                    for j in 0..=i {
                        let mut s = sig[i][j];
                        for k in 0..j {
                            s -= l[i][k] * l[j][k];
                        }
                        if i == j {
                            l[i][j] = s.max(1e-8).sqrt();
                        } else {
                            l[i][j] = s / l[j][j];
                        }
                    }
                }
                let mut p2 = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        let val = if r == cc { l[r][cc].ln() } else { l[r][cc] };
                        let tg = map.full_to_tied[aidxs[p2]];
                        u_tied[tg] += val;
                        counts[tg] += 1;
                        p2 += 1;
                    }
                }
            }
            _ => {
                for &j in aidxs {
                    let val = if params[j].transform == ParamTransform::ExpVariance {
                        b_posted[j].max(map.comp_lnvar_floor[c].exp()).ln()
                    } else {
                        b_posted[j]
                    };
                    let tg = map.full_to_tied[j];
                    u_tied[tg] += val;
                    counts[tg] += 1;
                }
            }
        }
    }
    for i in 0..map.p_tied {
        if counts[i] > 0 {
            u_tied[i] /= counts[i] as f64;
        }
    }
    if let Some(ref nb) = map.null_basis {
        // Project u_tied - theta0 onto orthonormal-ish columns of null_basis: (N'N)^{-1} N' (u - theta0)
        let pf = map.p_free;
        if pf == 0 {
            return Vec::new();
        }
        let mut nt_n = vec![vec![0.0; pf]; pf];
        let mut nt_r = vec![0.0; pf];
        for i in 0..map.p_tied {
            let ri = u_tied[i] - map.theta0[i];
            for a in 0..pf {
                nt_r[a] += nb[i][a] * ri;
                for b in 0..pf {
                    nt_n[a][b] += nb[i][a] * nb[i][b];
                }
            }
        }
        solve_linear_system(&nt_n, &nt_r).unwrap_or_else(|_| vec![0.0; pf])
    } else {
        u_tied
    }
}

/// Evaluate marginal log-likelihood, per-obs log-likelihood, prior & posterior probs.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn eval_marginal_ll(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
) -> (f64, Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let n = weights.len();
    let g = components.len();
    let up = unpack_free_to_scaled(v, components, params, map, lcbase);
    let mut obs_ll = vec![0.0; n];
    let mut prior = vec![vec![0.0; g]; n];
    let mut post = vec![vec![0.0; g]; n];
    let mut lgs = vec![0.0; g];
    let mut lcomps = vec![0.0; g];
    let mut etas = Vec::with_capacity(4);
    let mut total = 0.0;

    for i in 0..n {
        for c in 0..g {
            if c == lcbase {
                lgs[c] = 0.0;
            } else {
                let mut z = 0.0;
                let row = &lc_z_scaled[c][i];
                let gm = &up.lc_gamma[c];
                for (j, &gv) in gm.iter().enumerate() {
                    z += row[j] * gv;
                }
                lgs[c] = z;
            }
        }
        let lse_g = log_sum_exp(&lgs);
        for c in 0..g {
            let lpi = lgs[c] - lse_g;
            prior[i][c] = lpi.exp();
            let comp = &components[c];
            if comp.kind.is_pointmass() {
                lcomps[c] = lpi + component_logpdf_obs(comp, i, &[], &[], map.comp_lnvar_floor[c]);
            } else {
                etas.clear();
                for (eq, beta) in up.comp_beta[c].iter().enumerate() {
                    let row = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                        &iv_z_scaled[c].as_ref().unwrap()[i]
                    } else {
                        &comp_x_scaled[c][i]
                    };
                    let mut eta = if eq == 0 && !matches!(comp.kind, FmmComponentKind::Mlogit { .. }) {
                        comp.offset[i]
                    } else {
                        0.0
                    };
                    for (j, &bv) in beta.iter().enumerate() {
                        eta += row[j] * bv;
                    }
                    etas.push(eta);
                }
                let lf = component_logpdf_obs(
                    comp,
                    i,
                    &etas,
                    &up.comp_aux[c],
                    map.comp_lnvar_floor[c],
                );
                lcomps[c] = lpi + lf;
            }
        }
        let li = log_sum_exp(&lcomps);
        obs_ll[i] = li;
        if li.is_finite() {
            total += weights[i] * li;
            for c in 0..g {
                post[i][c] = (lcomps[c] - li).exp();
            }
        } else {
            total -= 1e12;
            for c in 0..g {
                post[i][c] = 1.0 / g as f64;
            }
        }
    }
    (total, obs_ll, prior, post)
}

/// Fast scalar-only marginal log-likelihood evaluation for numerical derivatives.
#[allow(clippy::too_many_arguments)]
fn eval_marginal_ll_only(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
) -> f64 {
    let n = weights.len();
    let g = components.len();
    let up = unpack_free_to_scaled(v, components, params, map, lcbase);
    let mut lgs = vec![0.0; g];
    let mut lcomps = vec![0.0; g];
    let mut etas = Vec::with_capacity(4);
    let mut total = 0.0;

    for i in 0..n {
        for c in 0..g {
            if c == lcbase {
                lgs[c] = 0.0;
            } else {
                let mut z = 0.0;
                let row = &lc_z_scaled[c][i];
                for (j, &gv) in up.lc_gamma[c].iter().enumerate() {
                    z += row[j] * gv;
                }
                lgs[c] = z;
            }
        }
        let lse_g = log_sum_exp(&lgs);
        for c in 0..g {
            let lpi = lgs[c] - lse_g;
            let comp = &components[c];
            if comp.kind.is_pointmass() {
                lcomps[c] = lpi + component_logpdf_obs(comp, i, &[], &[], map.comp_lnvar_floor[c]);
            } else {
                etas.clear();
                for (eq, beta) in up.comp_beta[c].iter().enumerate() {
                    let row = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                        &iv_z_scaled[c].as_ref().unwrap()[i]
                    } else {
                        &comp_x_scaled[c][i]
                    };
                    let mut eta = if eq == 0 && !matches!(comp.kind, FmmComponentKind::Mlogit { .. }) {
                        comp.offset[i]
                    } else {
                        0.0
                    };
                    for (j, &bv) in beta.iter().enumerate() {
                        eta += row[j] * bv;
                    }
                    etas.push(eta);
                }
                lcomps[c] = lpi
                    + component_logpdf_obs(
                        comp,
                        i,
                        &etas,
                        &up.comp_aux[c],
                        map.comp_lnvar_floor[c],
                    );
            }
        }
        let li = log_sum_exp(&lcomps);
        if li.is_finite() {
            total += weights[i] * li;
        } else {
            return -1e30;
        }
    }
    total
}

/// Single-pass analytical Louis-identity gradient and/or per-observation unweighted scores
/// in free optimization coordinates. Uses a local 1D scalar finite difference only for
/// `Streg { dist: Gamma }` where censored `gammaptail` has no closed-form shape derivative.
struct LouisEval {
    ll: f64,
    grad_free: Vec<f64>,
    scores_free: Vec<Vec<f64>>,
    g_u_total: Vec<f64>,
    scores_u_full: Vec<Vec<f64>>,
}

#[allow(clippy::too_many_arguments)]
fn eval_louis_grad_or_scores(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
    need_scores: bool,
) -> LouisEval {
    let n = weights.len();
    let g = components.len();
    let k_full = map.k_full;
    let pf = v.len();

    let u_tied = expand_free_to_tied(v, map);
    let mut u_full = vec![0.0; k_full];
    for (j, &tg) in map.full_to_tied.iter().enumerate() {
        u_full[j] = u_tied[tg];
    }
    let up = unpack_free_to_scaled(v, components, params, map, lcbase);

    let mut total_ll = 0.0;
    let mut g_u_total = vec![0.0; k_full];
    let mut g_u_obs = if need_scores {
        vec![0.0; k_full]
    } else {
        Vec::new()
    };
    let mut scores_out = if need_scores {
        Vec::with_capacity(n)
    } else {
        Vec::new()
    };
    let mut scores_u_full = if need_scores {
        Vec::with_capacity(n)
    } else {
        Vec::new()
    };

    let mut lgs = vec![0.0; g];
    let mut pis = vec![0.0; g];
    let mut lcomps = vec![0.0; g];
    let mut ws = vec![0.0; g];
    let mut etas_all: Vec<Vec<f64>> = (0..g).map(|_| Vec::with_capacity(4)).collect();
    let mut g_tied_buf = vec![0.0; map.p_tied];

    for i in 0..n {
        if need_scores {
            g_u_obs.fill(0.0);
        }
        for c in 0..g {
            if c == lcbase {
                lgs[c] = 0.0;
            } else {
                let mut z = 0.0;
                let row = &lc_z_scaled[c][i];
                for (j, &gv) in up.lc_gamma[c].iter().enumerate() {
                    z += row[j] * gv;
                }
                lgs[c] = z;
            }
        }
        let lse_g = log_sum_exp(&lgs);
        for c in 0..g {
            let lpi = lgs[c] - lse_g;
            pis[c] = lpi.exp();
            let comp = &components[c];
            if comp.kind.is_pointmass() {
                lcomps[c] = lpi + component_logpdf_obs(comp, i, &[], &[], map.comp_lnvar_floor[c]);
            } else {
                let etas = &mut etas_all[c];
                etas.clear();
                for (eq, beta) in up.comp_beta[c].iter().enumerate() {
                    let row = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                        &iv_z_scaled[c].as_ref().unwrap()[i]
                    } else {
                        &comp_x_scaled[c][i]
                    };
                    let mut eta =
                        if eq == 0 && !matches!(comp.kind, FmmComponentKind::Mlogit { .. }) {
                            comp.offset[i]
                        } else {
                            0.0
                        };
                    for (j, &bv) in beta.iter().enumerate() {
                        eta += row[j] * bv;
                    }
                    etas.push(eta);
                }
                lcomps[c] = lpi
                    + component_logpdf_obs(
                        comp,
                        i,
                        etas,
                        &up.comp_aux[c],
                        map.comp_lnvar_floor[c],
                    );
            }
        }
        let li = log_sum_exp(&lcomps);
        if !li.is_finite() {
            total_ll -= 1e12;
            if need_scores {
                scores_out.push(vec![0.0; pf]);
                scores_u_full.push(vec![0.0; k_full]);
            }
            continue;
        }
        let wi_obs = weights[i];
        total_ll += wi_obs * li;
        for c in 0..g {
            ws[c] = (lcomps[c] - li).exp();
        }
        let g_target = if need_scores {
            &mut g_u_obs
        } else {
            &mut g_u_total
        };
        let scale = if need_scores { 1.0 } else { wi_obs };

        // Latent-class logit contributions
        for c in 0..g {
            if c == lcbase {
                continue;
            }
            let diff = scale * (ws[c] - pis[c]);
            let row = &lc_z_scaled[c][i];
            for (p, &idx) in map.lc_full_idx[c].iter().enumerate() {
                g_target[idx] += diff * row[p];
            }
        }

        // Component contributions
        for c in 0..g {
            let comp = &components[c];
            if comp.kind.is_pointmass() || ws[c] <= 0.0 {
                continue;
            }
            let wc = scale * ws[c];
            let etas = &etas_all[c];
            let aux = &up.comp_aux[c];
            let floor = map.comp_lnvar_floor[c];
            let (d_etas, d_aux) =
                match component_logpdf_grad_obs(comp, i, etas, aux, floor) {
                    Some(pair) => pair,
                    None => {
                        // Local scalar central difference (only Streg::Gamma)
                        let mut de = vec![0.0; etas.len()];
                        let mut ep = etas.clone();
                        for e_i in 0..etas.len() {
                            let h = 1e-6 * (1.0 + etas[e_i].abs());
                            ep[e_i] = etas[e_i] + h;
                            let fp = component_logpdf_obs(comp, i, &ep, aux, floor);
                            ep[e_i] = etas[e_i] - h;
                            let fm = component_logpdf_obs(comp, i, &ep, aux, floor);
                            ep[e_i] = etas[e_i];
                            if fp.is_finite() && fm.is_finite() && fp > -1e11 && fm > -1e11 {
                                de[e_i] = (fp - fm) / (2.0 * h);
                            }
                        }
                        let mut da = vec![0.0; aux.len()];
                        let mut ap = aux.clone();
                        for a_i in 0..aux.len() {
                            let h = 1e-6 * (1.0 + aux[a_i].abs());
                            ap[a_i] = aux[a_i] + h;
                            let fp = component_logpdf_obs(comp, i, etas, &ap, floor);
                            ap[a_i] = aux[a_i] - h;
                            let fm = component_logpdf_obs(comp, i, etas, &ap, floor);
                            ap[a_i] = aux[a_i];
                            if fp.is_finite() && fm.is_finite() && fp > -1e11 && fm > -1e11 {
                                da[a_i] = (fp - fm) / (2.0 * h);
                            }
                        }
                        (de, da)
                    }
                };
            for (eq, idxs) in map.comp_coef_idx[c].iter().enumerate() {
                let d_e = wc * d_etas[eq];
                let row = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                    &iv_z_scaled[c].as_ref().unwrap()[i]
                } else {
                    &comp_x_scaled[c][i]
                };
                for (p, &idx) in idxs.iter().enumerate() {
                    g_target[idx] += d_e * row[p];
                }
            }
            let aidxs = &map.comp_aux_idx[c];
            if !aidxs.is_empty() {
                match &comp.kind {
                    FmmComponentKind::Ologit { .. } | FmmComponentKind::Oprobit { .. } => {
                        let m = aidxs.len();
                        let mut suf = 0.0;
                        for a in (0..m).rev() {
                            suf += d_aux[a];
                            let j = aidxs[a];
                            if a == 0 {
                                g_target[j] += wc * suf;
                            } else {
                                let raw = u_full[j];
                                if raw.abs() < 15.0 {
                                    g_target[j] += wc * suf * raw.exp();
                                }
                            }
                        }
                    }
                    FmmComponentKind::Ivregress { endog_names, .. } => {
                        let d = 1 + endog_names.len();
                        let mut l_raw = vec![vec![0.0; d]; d];
                        let mut l_mat = vec![vec![0.0; d]; d];
                        let mut g_sym = vec![vec![0.0; d]; d];
                        let mut p = 0;
                        for r in 0..d {
                            for cc in 0..=r {
                                let raw = u_full[aidxs[p]];
                                l_raw[r][cc] = raw;
                                l_mat[r][cc] = if r == cc {
                                    raw.clamp(-12.0, 12.0).exp()
                                } else {
                                    raw
                                };
                                if r == cc {
                                    g_sym[r][r] = d_aux[p];
                                } else {
                                    g_sym[r][cc] = 0.5 * d_aux[p];
                                    g_sym[cc][r] = 0.5 * d_aux[p];
                                }
                                p += 1;
                            }
                        }
                        let mut p2 = 0;
                        for r in 0..d {
                            for cc in 0..=r {
                                let mut d_l = 0.0;
                                for kk in cc..d {
                                    d_l += g_sym[r][kk] * l_mat[kk][cc];
                                }
                                d_l *= 2.0 * wc;
                                let raw = l_raw[r][cc];
                                if r == cc {
                                    if raw.abs() < 12.0 {
                                        g_target[aidxs[p2]] += l_mat[r][cc] * d_l;
                                    }
                                } else {
                                    g_target[aidxs[p2]] += d_l;
                                }
                                p2 += 1;
                            }
                        }
                    }
                    _ => {
                        for (a, &j) in aidxs.iter().enumerate() {
                            if params[j].transform == ParamTransform::ExpVariance {
                                let raw = u_full[j];
                                if raw > floor && raw < 35.0 {
                                    g_target[j] += wc * d_aux[a] * aux[a];
                                }
                            } else {
                                g_target[j] += wc * d_aux[a];
                            }
                        }
                    }
                }
            }
        }

        if need_scores {
            g_tied_buf.fill(0.0);
            for (j, &tg) in map.full_to_tied.iter().enumerate() {
                g_tied_buf[tg] += g_u_obs[j];
                g_u_total[j] += wi_obs * g_u_obs[j];
            }
            let sf = if let Some(ref nb) = map.null_basis {
                let mut out = vec![0.0; pf];
                for t in 0..map.p_tied {
                    let gt = g_tied_buf[t];
                    if gt == 0.0 {
                        continue;
                    }
                    for (col, ov) in out.iter_mut().enumerate() {
                        *ov += nb[t][col] * gt;
                    }
                }
                out
            } else {
                g_tied_buf.clone()
            };
            scores_out.push(sf);
            scores_u_full.push(g_u_obs.clone());
        }
    }

    g_tied_buf.fill(0.0);
    for (j, &tg) in map.full_to_tied.iter().enumerate() {
        g_tied_buf[tg] += g_u_total[j];
    }
    let grad_free = if let Some(ref nb) = map.null_basis {
        let mut out = vec![0.0; pf];
        for t in 0..map.p_tied {
            let gt = g_tied_buf[t];
            if gt == 0.0 {
                continue;
            }
            for (col, ov) in out.iter_mut().enumerate() {
                *ov += nb[t][col] * gt;
            }
        }
        out
    } else {
        g_tied_buf
    };
    LouisEval {
        ll: total_ll,
        grad_free,
        scores_free: scores_out,
        g_u_total,
        scores_u_full,
    }
}

/// Fast weighted total gradient and current marginal LL in free scaled coordinates.
#[allow(clippy::too_many_arguments)]
fn eval_grad_and_ll(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
) -> (f64, Vec<f64>) {
    let ev = eval_louis_grad_or_scores(
        v,
        components,
        params,
        map,
        lcbase,
        comp_x_scaled,
        iv_z_scaled,
        lc_z_scaled,
        weights,
        false,
    );
    (ev.ll, ev.grad_free)
}

/// Exact Hessian via central differences of analytical gradients when available (`2*p` passes),
/// falling back to 4-point central-difference Hessian of LL when `Streg::Gamma` is present.
#[allow(clippy::too_many_arguments)]
fn eval_hessian(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
) -> Vec<Vec<f64>> {
    let all_analytical = components
        .iter()
        .all(|c| !matches!(c.kind, FmmComponentKind::Streg { dist: FmmSurvivalDist::Gamma, .. }));
    let pf = v.len();
    if all_analytical {
        let mut hmat = vec![vec![0.0; pf]; pf];
        let mut vp = v.to_vec();
        for j in 0..pf {
            let h = 1e-6 * (1.0 + v[j].abs());
            vp[j] = v[j] + h;
            let (lp, gp) = eval_grad_and_ll(
                &vp,
                components,
                params,
                map,
                lcbase,
                comp_x_scaled,
                iv_z_scaled,
                lc_z_scaled,
                weights,
            );
            vp[j] = v[j] - h;
            let (lm, gm) = eval_grad_and_ll(
                &vp,
                components,
                params,
                map,
                lcbase,
                comp_x_scaled,
                iv_z_scaled,
                lc_z_scaled,
                weights,
            );
            vp[j] = v[j];
            if lp.is_finite() && lm.is_finite() && lp > -1e11 * weights.len().max(1) as f64 && lm > -1e11 * weights.len().max(1) as f64 {
                let inv2h = 0.5 / h;
                for i in 0..pf {
                    hmat[i][j] = (gp[i] - gm[i]) * inv2h;
                }
            }
        }
        for i in 0..pf {
            for j in (i + 1)..pf {
                let avg = 0.5 * (hmat[i][j] + hmat[j][i]);
                hmat[i][j] = avg;
                hmat[j][i] = avg;
            }
        }
        return hmat;
    }

    let f0 = eval_marginal_ll_only(v, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
    let mut hmat = vec![vec![0.0; pf]; pf];
    let hs: Vec<f64> = v.iter().map(|vj| 2e-4 * (1.0 + vj.abs())).collect();
    let mut vp = v.to_vec();
    for i in 0..pf {
        let hi = hs[i];
        vp[i] = v[i] + hi;
        let fp = eval_marginal_ll_only(&vp, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
        vp[i] = v[i] - hi;
        let fm = eval_marginal_ll_only(&vp, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
        vp[i] = v[i];
        if fp.is_finite() && fm.is_finite() && fp > -1e29 && fm > -1e29 {
            hmat[i][i] = (fp - 2.0 * f0 + fm) / (hi * hi);
        }
    }
    for i in 0..pf {
        let hi = hs[i];
        for j in (i + 1)..pf {
            let hj = hs[j];
            vp[i] = v[i] + hi;
            vp[j] = v[j] + hj;
            let fpp = eval_marginal_ll_only(&vp, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
            vp[j] = v[j] - hj;
            let fpm = eval_marginal_ll_only(&vp, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
            vp[i] = v[i] - hi;
            let fmm = eval_marginal_ll_only(&vp, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
            vp[j] = v[j] + hj;
            let fmp = eval_marginal_ll_only(&vp, components, params, map, lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
            vp[i] = v[i];
            vp[j] = v[j];
            if fpp.is_finite() && fpm.is_finite() && fmp.is_finite() && fmm.is_finite()
                && fpp > -1e29 && fpm > -1e29 && fmp > -1e29 && fmm > -1e29
            {
                let hij = (fpp - fpm - fmp + fmm) / (4.0 * hi * hj);
                hmat[i][j] = hij;
                hmat[j][i] = hij;
            }
        }
    }
    hmat
}

/// Exact block-inverse covector transform mapping unconstrained scaled partial derivatives
/// `g_u_full` (`k_full`) directly to posted Stata coordinates `g_post` (`k_full`).
/// Because it operates on `g_u_full` before tying or constraint projection, `predict, scores`
/// and `e(gradient)` match Stata's unconstrained partials even under `lcinvariant()`/`constraints()`.
type Matrix2D = Vec<Vec<f64>>;

struct UnscaledToPostedCovector {
    /// Precomputed inverse of local Cholesky Jacobian transpose for each `Ivregress` component.
    mvn_t_inv: Vec<Option<Matrix2D>>,
    u_full: Vec<f64>,
}

impl UnscaledToPostedCovector {
    fn new(
        u_hat: &[f64],
        components: &[FmmComponentSpec],
        map: &FmmParamMap,
    ) -> Self {
        let k_full = map.k_full;
        let u_tied = expand_free_to_tied(u_hat, map);
        let mut u_full = vec![0.0; k_full];
        for (j, &tg) in map.full_to_tied.iter().enumerate() {
            u_full[j] = u_tied[tg];
        }
        let mvn_t_inv: Vec<Option<Matrix2D>> = components
            .iter()
            .enumerate()
            .map(|(c, comp)| {
                let FmmComponentKind::Ivregress { endog_names, .. } = &comp.kind else {
                    return None;
                };
                let d = 1 + endog_names.len();
                let aidxs = &map.comp_aux_idx[c];
                let m = aidxs.len();
                let mut l_raw = vec![vec![0.0; d]; d];
                let mut l = vec![vec![0.0; d]; d];
                let mut p = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        let raw = u_full[aidxs[p]];
                        l_raw[r][cc] = raw;
                        l[r][cc] = if r == cc {
                            raw.clamp(-12.0, 12.0).exp()
                        } else {
                            raw
                        };
                        p += 1;
                    }
                }
                // Build J_loc_t[p_in][p_out] = d(Sigma[r_out, c_out]) / d(u[r_in, c_in])
                let mut jt = vec![vec![0.0; m]; m];
                let mut p_in = 0;
                for r_in in 0..d {
                    for c_in in 0..=r_in {
                        let scale_l = if r_in == c_in {
                            if l_raw[r_in][c_in].abs() < 12.0 {
                                l[r_in][c_in]
                            } else {
                                0.0
                            }
                        } else {
                            1.0
                        };
                        let mut p_out = 0;
                        for r_out in 0..d {
                            for c_out in 0..=r_out {
                                let mut deriv = 0.0;
                                if r_out == r_in && c_in <= c_out {
                                    deriv += scale_l * l[c_out][c_in];
                                }
                                if c_out == r_in && c_in <= r_out {
                                    deriv += scale_l * l[r_out][c_in];
                                }
                                jt[p_in][p_out] = deriv;
                                p_out += 1;
                            }
                        }
                        p_in += 1;
                    }
                }
                invert_matrix(&jt).ok()
            })
            .collect();
        Self { mvn_t_inv, u_full }
    }

    fn apply_u_full(
        &self,
        g_u: &[f64],
        components: &[FmmComponentSpec],
        params: &[FmmParamMeta],
        map: &FmmParamMap,
        lcbase: usize,
    ) -> Vec<f64> {
        let mut g_post = g_u.to_vec();
        // Latent class probability linear blocks
        for (c, idxs) in map.lc_full_idx.iter().enumerate() {
            if c == lcbase || idxs.is_empty() {
                continue;
            }
            let has_cons = params[*idxs.last().unwrap()].is_intercept;
            let k_var = if has_cons { idxs.len() - 1 } else { idxs.len() };
            let g_cons = if has_cons { g_u[*idxs.last().unwrap()] } else { 0.0 };
            for p in 0..k_var {
                let j = idxs[p];
                let sd = map.lc_z_sds[c].get(p).copied().unwrap_or(1.0);
                let mn = map.lc_z_means[c].get(p).copied().unwrap_or(0.0);
                g_post[j] = sd * g_u[j] + mn * g_cons;
            }
            if has_cons {
                g_post[*idxs.last().unwrap()] = g_cons;
            }
        }
        // Component structural & auxiliary blocks
        for (c, comp) in components.iter().enumerate() {
            if comp.kind.is_pointmass() {
                continue;
            }
            for (eq, idxs) in map.comp_coef_idx[c].iter().enumerate() {
                if idxs.is_empty() {
                    continue;
                }
                let has_cons = params[*idxs.last().unwrap()].is_intercept;
                let k_var = if has_cons { idxs.len() - 1 } else { idxs.len() };
                let g_cons = if has_cons { g_u[*idxs.last().unwrap()] } else { 0.0 };
                let (mns, sds) = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                    (&map.iv_z_means[c], &map.iv_z_sds[c])
                } else {
                    (&map.comp_x_means[c], &map.comp_x_sds[c])
                };
                for p in 0..k_var {
                    let j = idxs[p];
                    let sd = sds.get(p).copied().unwrap_or(1.0);
                    let mn = mns.get(p).copied().unwrap_or(0.0);
                    g_post[j] = sd * g_u[j] + mn * g_cons;
                }
                if has_cons {
                    g_post[*idxs.last().unwrap()] = g_cons;
                }
            }
            let aidxs = &map.comp_aux_idx[c];
            if aidxs.is_empty() {
                continue;
            }
            match &comp.kind {
                FmmComponentKind::Ologit { .. } | FmmComponentKind::Oprobit { .. } => {
                    let m = aidxs.len();
                    let mut suf = vec![0.0; m];
                    for a in 0..m {
                        let j = aidxs[a];
                        suf[a] = if a == 0 {
                            g_u[j]
                        } else {
                            let raw = self.u_full[j];
                            if raw.abs() < 15.0 {
                                g_u[j] / raw.exp()
                            } else {
                                0.0
                            }
                        };
                    }
                    for a in 0..m {
                        g_post[aidxs[a]] = if a + 1 < m { suf[a] - suf[a + 1] } else { suf[a] };
                    }
                }
                FmmComponentKind::Ivregress { .. } => {
                    if let Some(ref inv) = self.mvn_t_inv[c] {
                        let m = aidxs.len();
                        for r in 0..m {
                            let mut s = 0.0;
                            for col in 0..m {
                                s += inv[r][col] * g_u[aidxs[col]];
                            }
                            g_post[aidxs[r]] = s;
                        }
                    }
                }
                _ => {
                    let floor = map.comp_lnvar_floor[c];
                    for &j in aidxs {
                        if params[j].transform == ParamTransform::ExpVariance {
                            let var = self.u_full[j].clamp(floor, 35.0).exp();
                            g_post[j] = if var > 0.0 { g_u[j] / var } else { 0.0 };
                        } else {
                            g_post[j] = g_u[j];
                        }
                    }
                }
            }
        }
        g_post
    }
}

/// Compute Jacobian `J = d(theta_posted)/d(v_free)` (`k_full x p_free`).
fn eval_posted_jacobian(
    v: &[f64],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
) -> Vec<Vec<f64>> {
    let k = map.k_full;
    let pf = v.len();
    let mut jac = vec![vec![0.0; pf]; k];
    let mut vp = v.to_vec();
    for j in 0..pf {
        let h = 5e-6 * (1.0 + v[j].abs());
        vp[j] = v[j] + h;
        let tp = unpack_free_to_posted(&vp, components, params, map, lcbase);
        vp[j] = v[j] - h;
        let tm = unpack_free_to_posted(&vp, components, params, map, lcbase);
        vp[j] = v[j];
        let inv2h = 0.5 / h;
        for i in 0..k {
            jac[i][j] = (tp[i] - tm[i]) * inv2h;
        }
    }
    jac
}

// ============================================================================
// Starting values & EM refinement
// ============================================================================

/// Compute leading principal component score of standardized observed model variables,
/// oriented positively with the first non-pointmass outcome variable.
fn factor_initial_classes(
    components: &[FmmComponentSpec],
    lcprob_z: &[Vec<f64>],
    weights: &[f64],
) -> Vec<Vec<f64>> {
    let n = weights.len();
    let g = components.len();
    let non_pm: Vec<usize> = components
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.kind.is_pointmass())
        .map(|(i, _)| i)
        .collect();
    if non_pm.is_empty() {
        return vec![vec![1.0 / g as f64; g]; n];
    }

    // Gather non-constant columns: primary outcome + X vars + Z vars
    let primary = non_pm[0];
    let y0 = &components[primary].y;
    let mut cols: Vec<Vec<f64>> = vec![y0.clone()];
    for j in 0..components[primary].x[0].len() {
        if components[primary].has_cons && j + 1 == components[primary].x[0].len() {
            continue;
        }
        cols.push(components[primary].x.iter().map(|r| r[j]).collect());
    }
    if !lcprob_z.is_empty() {
        for j in 0..lcprob_z[0].len() {
            if j + 1 == lcprob_z[0].len() {
                continue;
            }
            cols.push(lcprob_z.iter().map(|r| r[j]).collect());
        }
    }
    // Standardize columns and drop constants
    let wsum: f64 = weights.iter().sum::<f64>().max(1e-12);
    let mut zcols: Vec<Vec<f64>> = Vec::new();
    for col in cols {
        let mut m = 0.0;
        let mut cnt = 0.0;
        for i in 0..n {
            if col[i].is_finite() {
                m += weights[i] * col[i];
                cnt += weights[i];
            }
        }
        if cnt <= 0.0 {
            continue;
        }
        m /= cnt;
        let mut v = 0.0;
        for i in 0..n {
            if col[i].is_finite() {
                v += weights[i] * (col[i] - m).powi(2);
            }
        }
        let sd = (v / cnt).sqrt();
        if sd > 1e-12 {
            zcols.push(
                col.iter()
                    .map(|&x| if x.is_finite() { (x - m) / sd } else { 0.0 })
                    .collect(),
            );
        }
    }
    let m = zcols.len();
    let score: Vec<f64> = if m == 0 {
        (0..n).map(|i| i as f64).collect()
    } else if m == 1 {
        zcols[0].clone()
    } else {
        // Correlation matrix + leading eigenvector
        let mut corr = vec![vec![0.0; m]; m];
        for a in 0..m {
            for b in a..m {
                let mut s = 0.0;
                for i in 0..n {
                    s += weights[i] * zcols[a][i] * zcols[b][i];
                }
                let val = s / wsum;
                corr[a][b] = val;
                corr[b][a] = val;
            }
        }
        let (evals, evecs) = jacobi_eigen_symmetric(&corr);
        let best_k = evals
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.partial_cmp(b.1).unwrap_or(std::cmp::Ordering::Equal))
            .map(|(idx, _)| idx)
            .unwrap_or(0);
        let mut sc = vec![0.0; n];
        for i in 0..n {
            for a in 0..m {
                sc[i] += zcols[a][i] * evecs[a][best_k];
            }
        }
        // Orient positively with primary outcome y0
        let mut cov = 0.0;
        for i in 0..n {
            cov += weights[i] * sc[i] * zcols[0][i];
        }
        if cov < 0.0 {
            for s in &mut sc {
                *s = -*s;
            }
        }
        sc
    };

    // Sort indices by score and partition into equal-count quantile bins across non-pointmass classes
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| score[a].partial_cmp(&score[b]).unwrap_or(std::cmp::Ordering::Equal));
    let mut probs = vec![vec![0.0; g]; n];
    let k_np = non_pm.len();
    for (rank, &i) in order.iter().enumerate() {
        let np_bin = ((rank * k_np) / n).min(k_np - 1);
        let target_c = non_pm[np_bin];
        // Handle pointmass components cleanly: observations matching pm value split mass with pm class
        let mut pm_matches = Vec::new();
        for (c, comp) in components.iter().enumerate() {
            if let FmmComponentKind::Pointmass { value } = comp.kind {
                if (comp.y[i] - value as f64).abs() < 1e-12 {
                    pm_matches.push(c);
                }
            }
        }
        if pm_matches.is_empty() {
            probs[i][target_c] = 1.0;
        } else {
            let share = 1.0 / (pm_matches.len() + 1) as f64;
            for pm_c in pm_matches {
                probs[i][pm_c] = share;
            }
            probs[i][target_c] = share;
        }
    }
    probs
}

fn classid_to_probs(classid: &[usize], components: &[FmmComponentSpec]) -> Result<Vec<Vec<f64>>, String> {
    let n = classid.len();
    let g = components.len();
    let mut seen = vec![false; g];
    let mut probs = vec![vec![0.0; g]; n];
    for (i, &cid) in classid.iter().enumerate() {
        if cid == 0 || cid > g {
            return Err(format!("[rc=198] startvalues(classid): invalid class {cid} (expected 1..{g})"));
        }
        seen[cid - 1] = true;
        probs[i][cid - 1] = 1.0;
    }
    if seen.iter().any(|&s| !s) {
        return Err("[rc=459] startvalues(classid): all classes must be represented in the estimation sample".to_string());
    }
    Ok(probs)
}

/// Fit initial unconstrained scaled parameter vector `v` from class responsibility matrix `resp` (`N x G`).
#[allow(clippy::too_many_arguments)]
fn fit_mstep_from_resp(
    resp: &[Vec<f64>],
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    lcbase: usize,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
    init_v: Option<&[f64]>,
) -> Vec<f64> {
    let n = weights.len();
    let g = components.len();
    let mut b_init = init_v
        .map(|v| unpack_free_to_posted(v, components, params, map, lcbase))
        .unwrap_or_else(|| vec![0.0; map.k_full]);

    // 1. Fit weighted class membership logits (fast exact init for intercept-only, short Newton otherwise)
    let all_global_const = components.iter().all(|c| c.lcprob_z.is_none())
        && lc_z_scaled[0].first().is_some_and(|r| r.len() == 1);
    if all_global_const {
        let mut class_w = vec![1e-6; g];
        for i in 0..n {
            for c in 0..g {
                class_w[c] += weights[i] * resp[i][c];
            }
        }
        let base_w = class_w[lcbase].max(1e-8);
        for c in 0..g {
            if c != lcbase && !map.lc_full_idx[c].is_empty() {
                b_init[map.lc_full_idx[c][0]] = (class_w[c] / base_w).ln().clamp(-8.0, 8.0);
            }
        }
    } else {
        // Fit weighted multinomial logit via a few Newton steps
        let mut gammas = vec![Vec::new(); g];
        for c in 0..g {
            if c != lcbase {
                let idxs = &map.lc_full_idx[c];
                let bs = scale_betas(
                    &idxs.iter().map(|&j| b_init[j]).collect::<Vec<_>>(),
                    &map.lc_z_means[c],
                    &map.lc_z_sds[c],
                    params[*idxs.last().unwrap()].is_intercept,
                );
                gammas[c] = bs;
            }
        }
        fit_weighted_mlogit_lc(&mut gammas, resp, lc_z_scaled, weights, lcbase, 12);
        for c in 0..g {
            if c != lcbase {
                let idxs = &map.lc_full_idx[c];
                let has_cons = params[*idxs.last().unwrap()].is_intercept;
                let bu = unscale_betas(&gammas[c], &map.lc_z_means[c], &map.lc_z_sds[c], has_cons);
                for (p, &j) in idxs.iter().enumerate() {
                    b_init[j] = bu[p];
                }
            }
        }
    }

    // 2. Fit weighted component models independently
    for (c, comp) in components.iter().enumerate() {
        if comp.kind.is_pointmass() {
            continue;
        }
        let mut wc = vec![0.0; n];
        for i in 0..n {
            wc[i] = weights[i] * resp[i][c];
        }
        let wsum: f64 = wc.iter().sum();
        if wsum <= 1e-10 {
            continue;
        }
        let xs = &comp_x_scaled[c];
        let kx = xs[0].len();
        match &comp.kind {
            FmmComponentKind::Regress => {
                let (bs, s2) = weighted_ols(xs, &comp.y, &wc);
                let s2_c = s2.max(map.comp_lnvar_floor[c].exp());
                let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                    b_init[j] = bu[p];
                }
                b_init[map.comp_aux_idx[c][0]] = s2_c;
            }
            FmmComponentKind::Glm {
                family: FmmGlmFamily::Gaussian,
                link: FmmLink::Identity,
                ..
            } => {
                let (bs, s2) = weighted_ols(xs, &comp.y, &wc);
                let s2_c = s2.max(map.comp_lnvar_floor[c].exp());
                let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                    b_init[j] = bu[p];
                }
                b_init[map.comp_aux_idx[c][0]] = s2_c;
            }
            FmmComponentKind::Glm {
                family: FmmGlmFamily::Lognormal,
                ..
            } => {
                let ly: Vec<f64> = comp.y.iter().map(|&y| y.max(1e-300).ln()).collect();
                let (bs, s2) = weighted_ols(xs, &ly, &wc);
                let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                    b_init[j] = bu[p];
                }
                b_init[map.comp_aux_idx[c][0]] = s2.max(1e-10).sqrt().ln();
            }
            FmmComponentKind::Poisson | FmmComponentKind::Glm { family: FmmGlmFamily::Poisson, .. } => {
                let mut bs = scale_betas(
                    &map.comp_coef_idx[c][0].iter().map(|&j| b_init[j]).collect::<Vec<_>>(),
                    &map.comp_x_means[c],
                    &map.comp_x_sds[c],
                    comp.has_cons,
                );
                if init_v.is_none() && comp.has_cons {
                    let ybar = comp.y.iter().zip(&wc).map(|(y, w)| y * w).sum::<f64>() / wsum;
                    bs.fill(0.0);
                    bs[kx - 1] = ybar.max(1e-4).ln();
                }
                fit_weighted_poisson(&mut bs, xs, &comp.y, &comp.offset, &wc, 10);
                let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                    b_init[j] = bu[p];
                }
            }
            FmmComponentKind::Logit | FmmComponentKind::Glm { family: FmmGlmFamily::Bernoulli, link: FmmLink::Logit, .. } => {
                let mut bs = scale_betas(
                    &map.comp_coef_idx[c][0].iter().map(|&j| b_init[j]).collect::<Vec<_>>(),
                    &map.comp_x_means[c],
                    &map.comp_x_sds[c],
                    comp.has_cons,
                );
                if init_v.is_none() && comp.has_cons {
                    let pbar = (comp.y.iter().zip(&wc).map(|(&y, &w)| (if y != 0.0 { 1.0 } else { 0.0 }) * w).sum::<f64>() / wsum).clamp(0.02, 0.98);
                    bs.fill(0.0);
                    bs[kx - 1] = (pbar / (1.0 - pbar)).ln();
                }
                fit_weighted_logit(&mut bs, xs, &comp.y, &comp.offset, &wc, 10);
                let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                    b_init[j] = bu[p];
                }
            }
            FmmComponentKind::Ivregress { endog_y, .. } => {
                let zs = iv_z_scaled[c].as_ref().unwrap();
                let (bs, _) = weighted_ols(xs, &comp.y, &wc);
                let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                    b_init[j] = bu[p];
                }
                let mut resids = vec![vec![0.0; n]; 1 + endog_y.len()];
                for i in 0..n {
                    let mut eta = 0.0;
                    for j in 0..kx {
                        eta += xs[i][j] * bs[j];
                    }
                    resids[0][i] = comp.y[i] - eta;
                }
                for (ek, ey) in endog_y.iter().enumerate() {
                    let (pis, _) = weighted_ols(zs, ey, &wc);
                    let piu = unscale_betas(&pis, &map.iv_z_means[c], &map.iv_z_sds[c], true);
                    for (p, &j) in map.comp_coef_idx[c][1 + ek].iter().enumerate() {
                        b_init[j] = piu[p];
                    }
                    for i in 0..n {
                        let mut eta = 0.0;
                        for j in 0..zs[0].len() {
                            eta += zs[i][j] * pis[j];
                        }
                        resids[1 + ek][i] = ey[i] - eta;
                    }
                }
                let d = 1 + endog_y.len();
                let mut p = 0;
                for r in 0..d {
                    for cc in 0..=r {
                        let mut cov = 0.0;
                        for i in 0..n {
                            cov += wc[i] * resids[r][i] * resids[cc][i];
                        }
                        cov /= wsum;
                        if r == cc {
                            cov = cov.max(1e-6);
                        }
                        b_init[map.comp_aux_idx[c][p]] = cov;
                        p += 1;
                    }
                }
            }
            _ => {
                // Use sensible closed-form initializers when init_v is None
                if init_v.is_none() {
                    let mut bs = vec![0.0; kx];
                    let mut aux = vec![0.0; map.comp_aux_idx[c].len()];
                    init_generic_component(comp, xs, &wc, wsum, &mut bs, &mut aux);
                    let bu = unscale_betas(&bs, &map.comp_x_means[c], &map.comp_x_sds[c], comp.has_cons);
                    for (p, &j) in map.comp_coef_idx[c][0].iter().enumerate() {
                        b_init[j] = bu[p];
                    }
                    for (p, &j) in map.comp_aux_idx[c].iter().enumerate() {
                        b_init[j] = aux[p];
                    }
                }
            }
        }
    }

    pack_posted_to_free(&b_init, components, params, map, lcbase)
}

fn init_generic_component(
    comp: &FmmComponentSpec,
    xs: &[Vec<f64>],
    wc: &[f64],
    wsum: f64,
    bs: &mut [f64],
    aux: &mut [f64],
) {
    let n = wc.len();
    let ybar = comp.y.iter().zip(wc).map(|(y, w)| y * w).sum::<f64>() / wsum;
    let yvar = (comp.y.iter().zip(wc).map(|(y, w)| w * (y - ybar).powi(2)).sum::<f64>() / wsum).max(1e-6);
    let kx = xs[0].len();
    let set_cons = |b: &mut [f64], val: f64| {
        if comp.has_cons && kx > 0 {
            b[kx - 1] = val;
        }
    };
    match &comp.kind {
        FmmComponentKind::Betareg { link } => {
            let p = ybar.clamp(0.05, 0.95);
            let eta0 = match link {
                FmmLink::Logit => (p / (1.0 - p)).ln(),
                FmmLink::Probit => crate::regression::normal_inv_cdf(p),
                FmmLink::Cloglog => (-(1.0 - p).ln()).max(1e-6).ln(),
                _ => p,
            };
            set_cons(bs, eta0);
            let s = ((p * (1.0 - p) / yvar) - 1.0).clamp(1.0, 50.0);
            aux[0] = s.ln();
        }
        FmmComponentKind::Probit => {
            let p = ybar.clamp(0.05, 0.95);
            set_cons(bs, crate::regression::normal_inv_cdf(p));
        }
        FmmComponentKind::Cloglog => {
            let p = ybar.clamp(0.05, 0.95);
            set_cons(bs, (-(1.0 - p).ln()).max(1e-6).ln());
        }
        FmmComponentKind::Nbreg { const_disp } => {
            set_cons(bs, ybar.max(1e-3).ln());
            aux[0] = if *const_disp {
                ((yvar / ybar.max(1e-3)) - 1.0).clamp(0.1, 10.0).ln()
            } else {
                ((yvar - ybar) / (ybar * ybar).max(1e-3)).clamp(0.05, 5.0).ln()
            };
        }
        FmmComponentKind::Tpoisson { .. } => {
            set_cons(bs, (ybar - 0.5).max(0.2).ln());
        }
        FmmComponentKind::Tobit { .. } | FmmComponentKind::Intreg { .. } | FmmComponentKind::Truncreg { .. } => {
            let (obs_b, s2) = weighted_ols(xs, &comp.y, wc);
            bs.copy_from_slice(&obs_b);
            aux[0] = s2.max(1e-6);
        }
        FmmComponentKind::Ologit { categories } | FmmComponentKind::Oprobit { categories } => {
            let k = categories.len();
            let mut cum = 0.0;
            for a in 0..k.saturating_sub(1) {
                let cnt: f64 = comp.y.iter().zip(wc).filter(|(&y, _)| (y - categories[a]).abs() < 1e-12).map(|(_, &w)| w).sum();
                cum = (cum + cnt / wsum).clamp(0.05, 0.95);
                aux[a] = if matches!(comp.kind, FmmComponentKind::Ologit { .. }) {
                    (cum / (1.0 - cum)).ln()
                } else {
                    crate::regression::normal_inv_cdf(cum)
                };
            }
            for a in 1..aux.len() {
                if aux[a] <= aux[a - 1] + 0.1 {
                    aux[a] = aux[a - 1] + 0.5;
                }
            }
        }
        FmmComponentKind::Streg { dist, aft, d, .. } => {
            let fails: f64 = d.iter().zip(wc).map(|(di, wi)| di * wi).sum::<f64>().max(1.0);
            let tsum: f64 = comp.y.iter().zip(wc).map(|(ti, wi)| ti.max(1e-6) * wi).sum::<f64>().max(1e-6);
            let rate = (fails / tsum).max(1e-6);
            match dist {
                FmmSurvivalDist::Exponential => set_cons(bs, if *aft { -rate.ln() } else { rate.ln() }),
                FmmSurvivalDist::Weibull => {
                    set_cons(bs, if *aft { -rate.ln() } else { rate.ln() });
                    aux[0] = 0.0;
                }
                FmmSurvivalDist::Gamma => {
                    set_cons(bs, ybar.max(1e-6).ln());
                    aux[0] = (yvar / (ybar * ybar).max(1e-6)).sqrt().clamp(0.1, 5.0).ln();
                }
                FmmSurvivalDist::Loglogistic | FmmSurvivalDist::Lognormal => {
                    let ly_m = comp.y.iter().zip(wc).map(|(t, w)| t.max(1e-6).ln() * w).sum::<f64>() / wsum;
                    let ly_v = (comp.y.iter().zip(wc).map(|(t, w)| w * (t.max(1e-6).ln() - ly_m).powi(2)).sum::<f64>() / wsum).max(0.01);
                    set_cons(bs, ly_m);
                    aux[0] = ly_v.sqrt().clamp(0.05, 5.0).ln();
                }
            }
        }
        FmmComponentKind::Glm { family, link, binom_trials, .. } => match family {
            FmmGlmFamily::Gaussian => {
                let (obs_b, s2) = weighted_ols(xs, &comp.y, wc);
                if *link == FmmLink::Log {
                    set_cons(bs, ybar.max(1e-4).ln());
                } else {
                    bs.copy_from_slice(&obs_b);
                }
                aux[0] = s2.max(1e-6);
            }
            FmmGlmFamily::Bernoulli => {
                let p = ybar.clamp(0.05, 0.95);
                let eta0 = match link {
                    FmmLink::Logit => (p / (1.0 - p)).ln(),
                    FmmLink::Probit => crate::regression::normal_inv_cdf(p),
                    FmmLink::Cloglog => (-(1.0 - p).ln()).max(1e-6).ln(),
                    _ => p,
                };
                set_cons(bs, eta0);
            }
            FmmGlmFamily::Binomial => {
                let kbar = binom_trials
                    .as_ref()
                    .map(|v| v.iter().zip(wc).map(|(k, w)| k * w).sum::<f64>() / wsum)
                    .unwrap_or(1.0)
                    .max(1.0);
                let p = (ybar / kbar).clamp(0.05, 0.95);
                set_cons(bs, (p / (1.0 - p)).ln());
            }
            FmmGlmFamily::Beta => {
                let p = ybar.clamp(0.05, 0.95);
                set_cons(bs, (p / (1.0 - p)).ln());
                aux[0] = ((p * (1.0 - p) / yvar) - 1.0).clamp(1.0, 50.0).ln();
            }
            FmmGlmFamily::NBinomial => {
                set_cons(bs, ybar.max(1e-3).ln());
                aux[0] = ((yvar - ybar) / (ybar * ybar).max(1e-3)).clamp(0.05, 5.0).ln();
            }
            FmmGlmFamily::Exponential => set_cons(bs, ybar.max(1e-6).ln()),
            FmmGlmFamily::Gamma => {
                set_cons(bs, ybar.max(1e-6).ln());
                aux[0] = (yvar / (ybar * ybar).max(1e-6)).sqrt().clamp(0.1, 5.0).ln();
            }
            FmmGlmFamily::Loglogistic | FmmGlmFamily::Lognormal => {
                let ly_m = comp.y.iter().zip(wc).map(|(t, w)| t.max(1e-6).ln() * w).sum::<f64>() / wsum;
                let ly_v = (comp.y.iter().zip(wc).map(|(t, w)| w * (t.max(1e-6).ln() - ly_m).powi(2)).sum::<f64>() / wsum).max(0.01);
                set_cons(bs, ly_m);
                aux[0] = ly_v.sqrt().clamp(0.05, 5.0).ln();
            }
            FmmGlmFamily::Weibull => {
                set_cons(bs, ybar.max(1e-6).ln());
                aux[0] = 0.0;
            }
            FmmGlmFamily::Poisson => set_cons(bs, ybar.max(1e-4).ln()),
        },
        _ => {
            let _ = n;
        }
    }
}

fn weighted_ols(x: &[Vec<f64>], y: &[f64], w: &[f64]) -> (Vec<f64>, f64) {
    let n = x.len();
    let k = x[0].len();
    let mut ax = Vec::with_capacity(n);
    let mut ay = Vec::with_capacity(n);
    let mut wsum = 0.0;
    for i in 0..n {
        if w[i] <= 1e-15 || !y[i].is_finite() {
            continue;
        }
        let sw = w[i].sqrt();
        ax.push(x[i].iter().map(|&v| v * sw).collect());
        ay.push(y[i] * sw);
        wsum += w[i];
    }
    if ax.len() <= k || wsum <= 1e-12 {
        let m = if wsum > 0.0 {
            y.iter().zip(w).filter(|(yi, _)| yi.is_finite()).map(|(yi, wi)| yi * wi).sum::<f64>() / wsum
        } else {
            0.0
        };
        let mut b = vec![0.0; k];
        if k > 0 {
            b[k - 1] = m;
        }
        return (b, 1.0);
    }
    let (beta, _, _) = solve_ols_qr(ax, ay);
    let mut rss = 0.0;
    for i in 0..n {
        if w[i] <= 1e-15 || !y[i].is_finite() {
            continue;
        }
        let mut pred = 0.0;
        for j in 0..k {
            pred += x[i][j] * beta[j];
        }
        rss += w[i] * (y[i] - pred).powi(2);
    }
    (beta, rss / wsum)
}

fn fit_weighted_poisson(
    beta: &mut [f64],
    x: &[Vec<f64>],
    y: &[f64],
    off: &[f64],
    w: &[f64],
    max_iter: usize,
) {
    let n = x.len();
    let k = beta.len();
    for _ in 0..max_iter {
        let mut g = vec![0.0; k];
        let mut h = vec![vec![0.0; k]; k];
        for i in 0..n {
            if w[i] <= 1e-15 {
                continue;
            }
            let mut eta = off[i];
            for j in 0..k {
                eta += x[i][j] * beta[j];
            }
            let mu = eta.clamp(-30.0, 30.0).exp();
            let diff = w[i] * (y[i] - mu);
            let wm = w[i] * mu;
            for j in 0..k {
                g[j] += diff * x[i][j];
                for l in j..k {
                    h[j][l] += wm * x[i][j] * x[i][l];
                }
            }
        }
        for j in 0..k {
            h[j][j] += 1e-8;
            for l in 0..j {
                h[j][l] = h[l][j];
            }
        }
        let Ok(step) = solve_linear_system(&h, &g) else { break };
        let max_s = step.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let alpha = if max_s > 5.0 { 5.0 / max_s } else { 1.0 };
        for j in 0..k {
            beta[j] += alpha * step[j];
        }
        if max_s < 1e-5 {
            break;
        }
    }
}

fn fit_weighted_logit(
    beta: &mut [f64],
    x: &[Vec<f64>],
    y: &[f64],
    off: &[f64],
    w: &[f64],
    max_iter: usize,
) {
    let n = x.len();
    let k = beta.len();
    for _ in 0..max_iter {
        let mut g = vec![0.0; k];
        let mut h = vec![vec![0.0; k]; k];
        for i in 0..n {
            if w[i] <= 1e-15 {
                continue;
            }
            let mut eta = off[i];
            for j in 0..k {
                eta += x[i][j] * beta[j];
            }
            let p = invlogit(eta.clamp(-30.0, 30.0));
            let yi = if y[i] != 0.0 { 1.0 } else { 0.0 };
            let diff = w[i] * (yi - p);
            let wp = w[i] * p * (1.0 - p);
            for j in 0..k {
                g[j] += diff * x[i][j];
                for l in j..k {
                    h[j][l] += wp * x[i][j] * x[i][l];
                }
            }
        }
        for j in 0..k {
            h[j][j] += 1e-6;
            for l in 0..j {
                h[j][l] = h[l][j];
            }
        }
        let Ok(step) = solve_linear_system(&h, &g) else { break };
        let max_s = step.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let alpha = if max_s > 5.0 { 5.0 / max_s } else { 1.0 };
        for j in 0..k {
            beta[j] += alpha * step[j];
        }
        if max_s < 1e-5 {
            break;
        }
    }
}

fn fit_weighted_mlogit_lc(
    gammas: &mut [Vec<f64>],
    resp: &[Vec<f64>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
    lcbase: usize,
    max_iter: usize,
) {
    let n = weights.len();
    let g = gammas.len();
    let mut offsets = vec![0usize; g];
    let mut total_p = 0usize;
    for c in 0..g {
        if c != lcbase {
            offsets[c] = total_p;
            total_p += gammas[c].len();
        }
    }
    if total_p == 0 {
        return;
    }
    let mut lgs = vec![0.0; g];
    let mut ps = vec![0.0; g];
    for _ in 0..max_iter {
        let mut grad = vec![0.0; total_p];
        let mut info = vec![vec![0.0; total_p]; total_p];
        for i in 0..n {
            let wi = weights[i];
            if wi <= 1e-15 {
                continue;
            }
            for c in 0..g {
                if c == lcbase {
                    lgs[c] = 0.0;
                } else {
                    let row = &lc_z_scaled[c][i];
                    let mut z = 0.0;
                    for (j, &gv) in gammas[c].iter().enumerate() {
                        z += row[j] * gv;
                    }
                    lgs[c] = z;
                }
            }
            let lse = log_sum_exp(&lgs);
            for c in 0..g {
                ps[c] = (lgs[c] - lse).exp();
            }
            for c in 0..g {
                if c == lcbase {
                    continue;
                }
                let oc = offsets[c];
                let rc = &lc_z_scaled[c][i];
                let diff = wi * (resp[i][c] - ps[c]);
                for j in 0..gammas[c].len() {
                    grad[oc + j] += diff * rc[j];
                }
                for c2 in 0..g {
                    if c2 == lcbase {
                        continue;
                    }
                    let oc2 = offsets[c2];
                    let rc2 = &lc_z_scaled[c2][i];
                    let wpc = wi * if c == c2 { ps[c] * (1.0 - ps[c]) } else { -ps[c] * ps[c2] };
                    for j in 0..gammas[c].len() {
                        for l in 0..gammas[c2].len() {
                            info[oc + j][oc2 + l] += wpc * rc[j] * rc2[l];
                        }
                    }
                }
            }
        }
        for j in 0..total_p {
            info[j][j] += 1e-6;
        }
        let Ok(step) = solve_linear_system(&info, &grad) else { break };
        let max_s = step.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let alpha = if max_s > 5.0 { 5.0 / max_s } else { 1.0 };
        for c in 0..g {
            if c == lcbase {
                continue;
            }
            let oc = offsets[c];
            for j in 0..gammas[c].len() {
                gammas[c][j] += alpha * step[oc + j];
            }
        }
        if max_s < 1e-5 {
            break;
        }
    }
}

/// Run EM refinement from initial responsibilities `init_resp` (for `randomid`/`factor`/`classid`/`classpr`)
/// or initial parameter vector `init_v`.
#[allow(clippy::too_many_arguments)]
fn run_em_refinement(
    init_resp: Option<&[Vec<f64>]>,
    init_v: Option<&[f64]>,
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    opts: &FmmOptions,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
    print_log: bool,
) -> (Vec<f64>, f64) {
    let mut v = if let Some(iv) = init_v {
        iv.to_vec()
    } else if let Some(r0) = init_resp {
        fit_mstep_from_resp(r0, components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights, None)
    } else {
        vec![0.0; map.p_free]
    };

    let (mut best_ll, _, _, mut post) = eval_marginal_ll(&v, components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
    let mut best_v = v.clone();

    let can_fast_mstep = opts.constraints.is_empty()
        && !opts.lcinvariant.coef
        && !opts.lcinvariant.cons
        && !opts.lcinvariant.errvar
        && !opts.lcinvariant.scale;

    if can_fast_mstep && opts.em_iterate > 0 {
        if print_log {
            println!("Refining starting values:");
        }
        let mut prev_ll = best_ll;
        for it in 0..opts.em_iterate {
            if print_log {
                println!("Iteration {it}: (EM) log likelihood = {}", fmt_ll(prev_ll));
            }
            let next_v = fit_mstep_from_resp(
                &post,
                components,
                params,
                map,
                opts.lcbase,
                comp_x_scaled,
                iv_z_scaled,
                lc_z_scaled,
                weights,
                Some(&v),
            );
            let (next_ll, _, _, next_post) = eval_marginal_ll(
                &next_v,
                components,
                params,
                map,
                opts.lcbase,
                comp_x_scaled,
                iv_z_scaled,
                lc_z_scaled,
                weights,
            );
            if !next_ll.is_finite() {
                break;
            }
            if next_ll > best_ll {
                best_ll = next_ll;
                best_v = next_v.clone();
            }
            let dv = v.iter().zip(&next_v).map(|(a, b)| (a - b).abs()).fold(0.0_f64, f64::max);
            let dl = (next_ll - prev_ll).abs();
            v = next_v;
            post = next_post;
            prev_ll = next_ll;
            if dv <= opts.em_tol && dl <= opts.em_ltol * (1.0 + prev_ll.abs()) {
                break;
            }
        }
    }
    (best_v, best_ll)
}

/// Optimize marginal log-likelihood via modified Newton-Raphson with BFGS fallback.
#[allow(clippy::too_many_arguments)]
fn optimize_marginal_ml(
    start_v: Vec<f64>,
    components: &[FmmComponentSpec],
    params: &[FmmParamMeta],
    map: &FmmParamMap,
    opts: &FmmOptions,
    comp_x_scaled: &[Vec<Vec<f64>>],
    iv_z_scaled: &[Option<Vec<Vec<f64>>>],
    lc_z_scaled: &[Vec<Vec<f64>>],
    weights: &[f64],
    print_log: bool,
) -> (Vec<f64>, f64, Vec<f64>, Vec<f64>, usize, bool) {
    let pf = start_v.len();
    if pf == 0 {
        let ll = eval_marginal_ll_only(&[], components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
        return (Vec::new(), ll, Vec::new(), vec![ll], 0, true);
    }
    let mut v = start_v;
    let (mut ll, mut grad) = eval_grad_and_ll(&v, components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
    let mut ilog = Vec::new();
    let mut converged = false;
    let mut iter = 0usize;
    let use_bfgs = opts.technique.eq_ignore_ascii_case("bfgs");

    if print_log {
        println!("Fitting full model:");
    }

    // BFGS inverse negative-Hessian approximation (for technique(bfgs) or fallback)
    let mut h_inv = vec![vec![0.0; pf]; pf];
    for (i, row) in h_inv.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let mut bfgs_mode = use_bfgs;

    for it in 0..opts.iterate {
        iter = it;
        if ilog.len() < 20 {
            ilog.push(ll);
        }
        let gnorm = grad.iter().fold(0.0_f64, |m, &g| m.max(g.abs()));
        let mut not_concave = false;

        let dir = if !bfgs_mode {
            let hmat = eval_hessian(&v, components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
            // Negate so we want positive-definite `-H`
            let mut neg_h = vec![vec![0.0; pf]; pf];
            for i in 0..pf {
                for j in 0..pf {
                    neg_h[i][j] = -hmat[i][j];
                }
            }
            let (evals, evecs) = jacobi_eigen_symmetric(&neg_h);
            let min_ev = evals.iter().cloned().fold(f64::INFINITY, f64::min);
            let max_ev = evals.iter().cloned().fold(1e-8_f64, |m, e| m.max(e.abs()));
            if min_ev <= 1e-11 * max_ev {
                not_concave = true;
            }
            let floor = (1e-10 * max_ev).max(1e-10);
            let mut d = vec![0.0; pf];
            for (k, &ev) in evals.iter().enumerate() {
                let adj = if not_concave { ev.abs().max(floor) } else { ev.max(floor) };
                let mut proj = 0.0;
                for i in 0..pf {
                    proj += evecs[i][k] * grad[i];
                }
                let coeff = proj / adj;
                for i in 0..pf {
                    d[i] += coeff * evecs[i][k];
                }
            }
            // Check NR convergence statistic g' (-H)^{-1} g
            let nr_stat: f64 = grad.iter().zip(&d).map(|(g, di)| g * di).sum();
            if print_log {
                if not_concave {
                    println!("Iteration {it}:   Log likelihood = {}  (not concave)", fmt_ll(ll));
                } else {
                    println!("Iteration {it}:   Log likelihood = {}", fmt_ll(ll));
                }
            }
            if !not_concave && (nr_stat.abs() <= opts.nrtol || opts.nonrtol) && gnorm <= 1e-3 * (1.0 + ll.abs()) {
                converged = true;
                break;
            }
            d
        } else {
            if print_log {
                println!("Iteration {it}:   Log likelihood = {}", fmt_ll(ll));
            }
            let mut d = vec![0.0; pf];
            for i in 0..pf {
                for j in 0..pf {
                    d[i] += h_inv[i][j] * grad[j];
                }
            }
            if gnorm <= 1e-4 * (1.0 + ll.abs()) {
                converged = true;
                break;
            }
            d
        };

        let slope: f64 = grad.iter().zip(&dir).map(|(g, d)| g * d).sum();
        let search_dir = if slope <= 0.0 || !slope.is_finite() {
            // Fall back to steepest ascent
            grad.clone()
        } else {
            dir
        };
        let s_slope: f64 = grad.iter().zip(&search_dir).map(|(g, d)| g * d).sum();
        let max_step = search_dir.iter().fold(0.0_f64, |m, d| m.max(d.abs()));
        let mut step = if max_step > 10.0 { 10.0 / max_step } else { 1.0 };

        let mut accepted = false;
        let mut best_new_ll = ll;
        let mut best_new_v = v.clone();
        for _ in 0..30 {
            let cand: Vec<f64> = v.iter().zip(&search_dir).map(|(vi, di)| vi + step * di).collect();
            let cll = eval_marginal_ll_only(&cand, components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
            if cll.is_finite() && cll > -1e29 && (cll >= ll + 1e-4 * step * s_slope || cll > ll + 1e-12) {
                best_new_ll = cll;
                best_new_v = cand;
                accepted = true;
                break;
            }
            if cll.is_finite() && cll > best_new_ll {
                best_new_ll = cll;
                best_new_v = cand;
            }
            step *= 0.5;
        }
        if !accepted {
            if best_new_ll > ll + 1e-12 {
                accepted = true;
            } else if !bfgs_mode {
                bfgs_mode = true;
                h_inv = vec![vec![0.0; pf]; pf];
                for (i, row) in h_inv.iter_mut().enumerate() {
                    row[i] = 1.0;
                }
                continue;
            } else {
                converged = gnorm <= 1e-2 * (1.0 + ll.abs());
                break;
            }
        }
        let s_vec: Vec<f64> = best_new_v.iter().zip(&v).map(|(a, b)| a - b).collect();
        let dv = s_vec.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        let dll = (best_new_ll - ll).abs();
        let old_grad = grad;
        v = best_new_v;
        let (new_ll_check, new_grad) = eval_grad_and_ll(&v, components, params, map, opts.lcbase, comp_x_scaled, iv_z_scaled, lc_z_scaled, weights);
        ll = new_ll_check.max(best_new_ll);
        grad = new_grad;

        if bfgs_mode {
            // Standard BFGS update for `-H^{-1}` where `y = -(g_new - g_old)`
            let y_vec: Vec<f64> = grad.iter().zip(&old_grad).map(|(gn, go)| -(gn - go)).collect();
            let sy: f64 = s_vec.iter().zip(&y_vec).map(|(a, b)| a * b).sum();
            if sy > 1e-12 {
                let mut hy = vec![0.0; pf];
                for i in 0..pf {
                    for j in 0..pf {
                        hy[i] += h_inv[i][j] * y_vec[j];
                    }
                }
                let yhy: f64 = y_vec.iter().zip(&hy).map(|(a, b)| a * b).sum();
                let coef1 = (sy + yhy) / (sy * sy);
                let inv_sy = 1.0 / sy;
                for i in 0..pf {
                    for j in 0..pf {
                        h_inv[i][j] += coef1 * s_vec[i] * s_vec[j] - inv_sy * (hy[i] * s_vec[j] + s_vec[i] * hy[j]);
                    }
                }
            }
        }

        let vmax = v.iter().fold(0.0_f64, |m, &x| m.max(x.abs()));
        let gtol_eff = opts.ltol.min(1e-12);
        let dtol_eff = opts.tol.min(1e-8);
        if accepted && (dll <= gtol_eff * (1.0 + ll.abs()) && dv <= dtol_eff * (1.0 + vmax)) {
            if ilog.len() < 20 {
                ilog.push(ll);
            }
            if print_log {
                println!("Iteration {}:   Log likelihood = {}", it + 1, fmt_ll(ll));
            }
            converged = true;
            iter = it + 1;
            break;
        }
        if !not_concave && accepted && dll <= 1e-13 * (1.0 + ll.abs()) && dv <= 1e-7 * (1.0 + vmax) {
            converged = true;
            iter = it + 1;
            break;
        }
    }

    (v, ll, grad, ilog, iter, converged)
}

pub fn fmt_ll(val: f64) -> String {
    let s = format!("{val:.8}");
    // Match Stata ~8 significant digit formatting
    let abs = val.abs();
    if abs >= 1e4 {
        format!("{val:.3}")
    } else if abs >= 1e3 {
        format!("{val:.4}")
    } else if abs >= 1e2 {
        format!("{val:.5}")
    } else {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

// ============================================================================
// Main FMM estimation entry point
// ============================================================================

#[allow(clippy::too_many_arguments)]
pub fn fit_fmm(
    components: Vec<FmmComponentSpec>,
    lcprob_z: Vec<Vec<f64>>,
    lcprob_names: Vec<String>,
    lcprob_has_cons: bool,
    global_lcprob: bool,
    opts: FmmOptions,
    sample_mask: Vec<bool>,
    weights: Vec<f64>,
    weight_kind: Option<String>,
    weight_exp: Option<String>,
    st_failures: Option<f64>,
    st_time_at_risk: Option<f64>,
    is_svy: bool,
    rng_stream: &mut Mt64,
    quiet: bool,
) -> Result<FmmResult, String> {
    let g = components.len();
    let n = weights.len();
    if g < 1 {
        return Err("[rc=198] fmm requires at least 1 component".to_string());
    }
    if n == 0 {
        return Err("[rc=2000] no observations".to_string());
    }
    let print_log = opts.log && !quiet && !opts.noestimate;

    let (params, map, comp_x_scaled, iv_z_scaled, lc_z_scaled, _) = build_params_and_map(
        &components,
        &lcprob_z,
        &lcprob_names,
        lcprob_has_cons,
        global_lcprob,
        &opts,
        &weights,
    )?;

    // Build starting values
    let (start_v, _start_em_ll) = if let Some(ref fb) = opts.from {
        if fb.len() != map.k_full {
            return Err(format!(
                "[rc=503] from() vector length {} does not match parameter count {}",
                fb.len(),
                map.k_full
            ));
        }
        let v0 = pack_posted_to_free(fb, &components, &params, &map, opts.lcbase);
        run_em_refinement(
            None,
            Some(&v0),
            &components,
            &params,
            &map,
            &opts,
            &comp_x_scaled,
            &iv_z_scaled,
            &lc_z_scaled,
            &weights,
            false,
        )
    } else {
        match &opts.startvalues {
            StartValuesSpec::Zero => (vec![0.0; map.p_free], 0.0),
            StartValuesSpec::Factor => {
                let resp = factor_initial_classes(&components, &lcprob_z, &weights);
                run_em_refinement(
                    Some(&resp),
                    None,
                    &components,
                    &params,
                    &map,
                    &opts,
                    &comp_x_scaled,
                    &iv_z_scaled,
                    &lc_z_scaled,
                    &weights,
                    print_log,
                )
            }
            StartValuesSpec::ClassId(cids) => {
                let resp = classid_to_probs(cids, &components)?;
                run_em_refinement(
                    Some(&resp),
                    None,
                    &components,
                    &params,
                    &map,
                    &opts,
                    &comp_x_scaled,
                    &iv_z_scaled,
                    &lc_z_scaled,
                    &weights,
                    print_log,
                )
            }
            StartValuesSpec::ClassPr(prs) => {
                if prs.len() != n {
                    return Err("[rc=198] startvalues(classpr): row count mismatch".to_string());
                }
                let mut norm = vec![vec![0.0; g]; n];
                for i in 0..n {
                    let s: f64 = prs[i].iter().sum();
                    if s <= 0.0 {
                        for c in 0..g {
                            norm[i][c] = 1.0 / g as f64;
                        }
                    } else {
                        for c in 0..g {
                            norm[i][c] = prs[i][c] / s;
                        }
                    }
                }
                run_em_refinement(
                    Some(&norm),
                    None,
                    &components,
                    &params,
                    &map,
                    &opts,
                    &comp_x_scaled,
                    &iv_z_scaled,
                    &lc_z_scaled,
                    &weights,
                    print_log,
                )
            }
            StartValuesSpec::RandomId { draws, seed } => {
                let mut local_rng;
                let rng: &mut Mt64 = if let Some(s) = seed {
                    local_rng = Mt64::new(*s);
                    &mut local_rng
                } else {
                    rng_stream
                };
                let mut best_v = vec![0.0; map.p_free];
                let mut best_ll = f64::NEG_INFINITY;
                let n_draws = (*draws).max(1);
                for _d in 0..n_draws {
                    let mut resp = vec![vec![0.0; g]; n];
                    for i in 0..n {
                        let u = (rng.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
                        let c = ((u * g as f64).floor() as usize).min(g - 1);
                        resp[i][c] = 1.0;
                    }
                    let (cand_v, cand_ll) = run_em_refinement(
                        Some(&resp),
                        None,
                        &components,
                        &params,
                        &map,
                        &opts,
                        &comp_x_scaled,
                        &iv_z_scaled,
                        &lc_z_scaled,
                        &weights,
                        print_log && n_draws == 1,
                    );
                    if cand_ll > best_ll {
                        best_ll = cand_ll;
                        best_v = cand_v;
                    }
                }
                (best_v, best_ll)
            }
            StartValuesSpec::RandomPr { draws, seed } => {
                let mut local_rng;
                let rng: &mut Mt64 = if let Some(s) = seed {
                    local_rng = Mt64::new(*s);
                    &mut local_rng
                } else {
                    rng_stream
                };
                let mut best_v = vec![0.0; map.p_free];
                let mut best_ll = f64::NEG_INFINITY;
                let n_draws = (*draws).max(1);
                for _d in 0..n_draws {
                    let mut resp = vec![vec![0.0; g]; n];
                    for i in 0..n {
                        let mut s = 0.0;
                        for c in 0..g {
                            let u = (rng.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
                            let v = -(u.max(1e-12)).ln();
                            resp[i][c] = v;
                            s += v;
                        }
                        for c in 0..g {
                            resp[i][c] /= s;
                        }
                    }
                    let (cand_v, cand_ll) = run_em_refinement(
                        Some(&resp),
                        None,
                        &components,
                        &params,
                        &map,
                        &opts,
                        &comp_x_scaled,
                        &iv_z_scaled,
                        &lc_z_scaled,
                        &weights,
                        print_log && n_draws == 1,
                    );
                    if cand_ll > best_ll {
                        best_ll = cand_ll;
                        best_v = cand_v;
                    }
                }
                (best_v, best_ll)
            }
            StartValuesSpec::Jitter { c_mag, v_mag, draws, seed } => {
                let mut local_rng;
                let rng: &mut Mt64 = if let Some(s) = seed {
                    local_rng = Mt64::new(*s);
                    &mut local_rng
                } else {
                    rng_stream
                };
                let base_resp = vec![vec![1.0 / g as f64; g]; n];
                let base_v = fit_mstep_from_resp(
                    &base_resp,
                    &components,
                    &params,
                    &map,
                    opts.lcbase,
                    &comp_x_scaled,
                    &iv_z_scaled,
                    &lc_z_scaled,
                    &weights,
                    None,
                );
                let mut best_v = base_v.clone();
                let mut best_ll = f64::NEG_INFINITY;
                let n_draws = (*draws).max(1);
                let mut next_norm = || -> f64 {
                    let u1 = ((rng.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))).max(1e-12);
                    let u2 = (rng.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
                    (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
                };
                for _d in 0..n_draws {
                    let mut pert = base_v.clone();
                    for (j, pv) in pert.iter_mut().enumerate() {
                        let is_var = j < map.p_tied
                            && params.iter().enumerate().any(|(fi, pm)| {
                                map.full_to_tied[fi] == j && pm.pclass == ParamClass::ErrVar
                            });
                        let mag = if is_var { *v_mag } else { *c_mag };
                        *pv += mag * next_norm() * 0.5;
                    }
                    let (cand_v, cand_ll) = run_em_refinement(
                        None,
                        Some(&pert),
                        &components,
                        &params,
                        &map,
                        &opts,
                        &comp_x_scaled,
                        &iv_z_scaled,
                        &lc_z_scaled,
                        &weights,
                        print_log && n_draws == 1,
                    );
                    if cand_ll > best_ll {
                        best_ll = cand_ll;
                        best_v = cand_v;
                    }
                }
                (best_v, best_ll)
            }
        }
    };

    let (u_hat, ll, grad_free, ilog, ic, converged) = if opts.noestimate {
        let ll0 = eval_marginal_ll_only(&start_v, &components, &params, &map, opts.lcbase, &comp_x_scaled, &iv_z_scaled, &lc_z_scaled, &weights);
        (start_v, ll0, vec![0.0; map.p_free], vec![ll0], 0, true)
    } else {
        optimize_marginal_ml(
            start_v,
            &components,
            &params,
            &map,
            &opts,
            &comp_x_scaled,
            &iv_z_scaled,
            &lc_z_scaled,
            &weights,
            print_log,
        )
    };

    let b = unpack_free_to_posted(&u_hat, &components, &params, &map, opts.lcbase);
    let (_, obs_ll, prior_probs, post_probs) = eval_marginal_ll(
        &u_hat,
        &components,
        &params,
        &map,
        opts.lcbase,
        &comp_x_scaled,
        &iv_z_scaled,
        &lc_z_scaled,
        &weights,
    );

    let k = map.k_full;
    let pf = map.p_free;

    let (vcov, vcov_modelbased, v_free_saved, a_inv_free, obs_scores_free, obs_scores, rank, grad_posted) =
        if opts.noestimate || pf == 0 {
            (
                vec![vec![0.0; k]; k],
                vec![vec![0.0; k]; k],
                vec![vec![0.0; pf]; pf],
                vec![vec![0.0; pf]; pf],
                vec![vec![0.0; pf]; n],
                vec![vec![0.0; k]; n],
                0usize,
                vec![0.0; k],
            )
        } else {
            let is_fweight = weight_kind.as_deref() == Some("fweight");
            let hmat = eval_hessian(&u_hat, &components, &params, &map, opts.lcbase, &comp_x_scaled, &iv_z_scaled, &lc_z_scaled, &weights);
            let mut neg_h = vec![vec![0.0; pf]; pf];
            for i in 0..pf {
                for j in 0..pf {
                    neg_h[i][j] = -hmat[i][j];
                }
            }
            let (a_inv, rank) = sym_pinv_rank(&neg_h);
            let louis = eval_louis_grad_or_scores(
                &u_hat,
                &components,
                &params,
                &map,
                opts.lcbase,
                &comp_x_scaled,
                &iv_z_scaled,
                &lc_z_scaled,
                &weights,
                true,
            );
            let scores_free = louis.scores_free;

            let v_free = match &opts.vce {
                VceMode::Oim | VceMode::Ols => a_inv.clone(),
                VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => {
                    let mut meat = vec![vec![0.0; pf]; pf];
                    for i in 0..n {
                        let w_meat = if is_fweight {
                            weights[i]
                        } else {
                            weights[i] * weights[i]
                        };
                        for a in 0..pf {
                            for b_i in a..pf {
                                meat[a][b_i] += w_meat * scores_free[i][a] * scores_free[i][b_i];
                            }
                        }
                    }
                    for a in 0..pf {
                        for b_i in 0..a {
                            meat[a][b_i] = meat[b_i][a];
                        }
                    }
                    let scale = if is_fweight {
                        let n_eff: f64 = weights.iter().sum();
                        if n_eff > 1.0 { n_eff / (n_eff - 1.0) } else { 1.0 }
                    } else if n > 1 {
                        (n as f64) / ((n - 1) as f64)
                    } else {
                        1.0
                    };
                    let am = mat_mul(&a_inv, &meat);
                    let mut v = mat_mul(&am, &a_inv);
                    for row in &mut v {
                        for x in row {
                            *x *= scale;
                        }
                    }
                    v
                }
                VceMode::Cluster(_) => {
                    if let Some(ref cids) = opts.cluster_ids {
                        let mut groups: HashMap<&str, Vec<f64>> = HashMap::new();
                        for i in 0..n {
                            let entry = groups.entry(cids[i].as_str()).or_insert_with(|| vec![0.0; pf]);
                            for a in 0..pf {
                                entry[a] += weights[i] * scores_free[i][a];
                            }
                        }
                        let m = groups.len();
                        let mut meat = vec![vec![0.0; pf]; pf];
                        for gs in groups.values() {
                            for a in 0..pf {
                                for b_i in a..pf {
                                    meat[a][b_i] += gs[a] * gs[b_i];
                                }
                            }
                        }
                        for a in 0..pf {
                            for b_i in 0..a {
                                meat[a][b_i] = meat[b_i][a];
                            }
                        }
                        let scale = if m > 1 { (m as f64) / ((m - 1) as f64) } else { 1.0 };
                        let am = mat_mul(&a_inv, &meat);
                        let mut v = mat_mul(&am, &a_inv);
                        for row in &mut v {
                            for x in row {
                                *x *= scale;
                            }
                        }
                        v
                    } else {
                        a_inv.clone()
                    }
                }
            };

            let jac = eval_posted_jacobian(&u_hat, &components, &params, &map, opts.lcbase);
            let mut jt = vec![vec![0.0; k]; pf];
            for i in 0..k {
                for j in 0..pf {
                    jt[j][i] = jac[i][j];
                }
            }
            let v_mb = mat_mul(&mat_mul(&jac, &a_inv), &jt);
            let v_post = mat_mul(&mat_mul(&jac, &v_free), &jt);
            let covector = UnscaledToPostedCovector::new(&u_hat, &components, &map);
            let scores_post: Vec<Vec<f64>> = louis
                .scores_u_full
                .iter()
                .map(|gu| covector.apply_u_full(gu, &components, &params, &map, opts.lcbase))
                .collect();
            let g_post = covector.apply_u_full(&louis.g_u_total, &components, &params, &map, opts.lcbase);
            let _ = grad_free;
            (v_post, v_mb, v_free, a_inv, scores_free, scores_post, rank, g_post)
        };

    // OPG override (VceMode doesn't have an Opg variant, passed via weight_kind? Handled in caller via override!)
    let n_obs_eff: f64 = if weight_kind.as_deref() == Some("fweight") {
        weights.iter().sum()
    } else {
        n as f64
    };
    let n_clust = opts.cluster_ids.as_ref().map(|cids| {
        let mut s: std::collections::HashSet<&str> = std::collections::HashSet::new();
        for c in cids {
            s.insert(c.as_str());
        }
        s.len()
    });
    let cns_mat = if opts.constraints.is_empty() {
        None
    } else {
        Some(
            opts.constraints
                .iter()
                .map(|(a, r)| {
                    let mut row = a.clone();
                    row.push(*r);
                    row
                })
                .collect(),
        )
    };
    let depvar_summary = components
        .iter()
        .find(|c| !c.kind.is_pointmass())
        .map(|c| {
            if matches!(c.kind, FmmComponentKind::Streg { .. }) {
                "_t".to_string()
            } else {
                c.depvar_name.clone()
            }
        })
        .unwrap_or_default();

    Ok(FmmResult {
        components,
        n_classes: g,
        lclabel: opts.lclabel,
        lcbase: opts.lcbase,
        lcprob_z,
        lcprob_names,
        lcprob_terms: Vec::new(),
        dataset_col_names: Vec::new(),
        lcprob_has_cons,
        global_lcprob,
        params,
        b,
        vcov,
        vcov_modelbased,
        v_free: v_free_saved,
        u_hat,
        a_inv_free,
        obs_scores_free,
        obs_scores,
        obs_ll,
        post_probs,
        prior_probs,
        cns_mat,
        ll,
        ilog,
        gradient: grad_posted,
        n_obs_eff,
        n_rows: n,
        sample_mask,
        weights,
        weight_kind,
        weight_exp,
        vce_mode: opts.vce,
        n_clust,
        rank,
        ic,
        converged,
        rc: if converged { 0 } else { 430 },
        st_failures,
        st_time_at_risk,
        param_map: map,
        depvar_summary,
        lcinvariant: opts.lcinvariant,
        is_svy,
        svy_n_strata: None,
        svy_n_psu: None,
        svy_df_r: None,
        svy_n_obs: None,
        svy_n_pop: None,
        svy_n_sub: None,
        svy_n_subpop: None,
    })
}

/// Apply OPG variance estimator directly to a fitted `FmmResult`.
pub fn apply_opg_vce(res: &mut FmmResult) {
    let n = res.n_rows;
    let pf = res.param_map.p_free;
    let k = res.param_map.k_full;
    if pf == 0 {
        return;
    }
    let mut bmat = vec![vec![0.0; pf]; pf];
    for i in 0..n {
        let w = res.weights[i];
        for a in 0..pf {
            for b in a..pf {
                bmat[a][b] += w * res.obs_scores_free[i][a] * res.obs_scores_free[i][b];
            }
        }
    }
    for a in 0..pf {
        for b in 0..a {
            bmat[a][b] = bmat[b][a];
        }
    }
    let (opg_free, r) = sym_pinv_rank(&bmat);
    let jac = eval_posted_jacobian(&res.u_hat, &res.components, &res.params, &res.param_map, res.lcbase);
    let mut jt = vec![vec![0.0; k]; pf];
    for i in 0..k {
        for j in 0..pf {
            jt[j][i] = jac[i][j];
        }
    }
    res.vcov = mat_mul(&mat_mul(&jac, &opg_free), &jt);
    res.v_free = opg_free;
    res.rank = r;
}

/// Apply Taylor-linearized survey variance estimator directly to `res`.
///
/// `design_psus` lists every `(stratum, psu)` pair in the full survey design
/// (including PSUs with zero subpopulation observations) so empty-subpop PSUs
/// are retained in stratum PSU counts `m_h`, degrees of freedom, and variance.
pub fn apply_svy_vce(
    res: &mut FmmResult,
    psu_ids: &[String],
    strata_ids: &[String],
    design_psus: &[(String, String)],
) {
    let n = res.n_rows;
    let pf = res.param_map.p_free;
    let k = res.param_map.k_full;
    // Seed all design (stratum, psu) pairs with zero score totals so empty-subpop
    // PSUs remain in m_h, N_strata, N_psu, and df_r.
    let mut by_stratum: HashMap<&str, HashMap<&str, Vec<f64>>> = HashMap::new();
    for (s, p) in design_psus {
        by_stratum
            .entry(s.as_str())
            .or_default()
            .entry(p.as_str())
            .or_insert_with(|| vec![0.0; pf]);
    }
    for i in 0..n {
        let s = strata_ids[i].as_str();
        let p = psu_ids[i].as_str();
        let w = res.weights[i];
        let entry = by_stratum
            .entry(s)
            .or_default()
            .entry(p)
            .or_insert_with(|| vec![0.0; pf]);
        for a in 0..pf {
            entry[a] += w * res.obs_scores_free[i][a];
        }
    }
    let n_strata = by_stratum.len();
    let n_psu: usize = by_stratum.values().map(|psus| psus.len()).sum();
    let df_r = n_psu.saturating_sub(n_strata);
    res.svy_n_strata = Some(n_strata);
    res.svy_n_psu = Some(n_psu);
    res.svy_df_r = Some(df_r);
    res.is_svy = true;
    if pf == 0 {
        return;
    }
    let mut meat = vec![vec![0.0; pf]; pf];
    for psus in by_stratum.values() {
        let m_h = psus.len();
        if m_h < 2 {
            continue;
        }
        let mut mean_h = vec![0.0; pf];
        for g in psus.values() {
            for a in 0..pf {
                mean_h[a] += g[a];
            }
        }
        for v in &mut mean_h {
            *v /= m_h as f64;
        }
        let factor = (m_h as f64) / ((m_h - 1) as f64);
        for g in psus.values() {
            for a in 0..pf {
                let da = g[a] - mean_h[a];
                for b in a..pf {
                    meat[a][b] += factor * da * (g[b] - mean_h[b]);
                }
            }
        }
    }
    for a in 0..pf {
        for b in 0..a {
            meat[a][b] = meat[b][a];
        }
    }
    let v_free = mat_mul(&mat_mul(&res.a_inv_free, &meat), &res.a_inv_free);
    let jac = eval_posted_jacobian(&res.u_hat, &res.components, &res.params, &res.param_map, res.lcbase);
    let mut jt = vec![vec![0.0; k]; pf];
    for i in 0..k {
        for j in 0..pf {
            jt[j][i] = jac[i][j];
        }
    }
    res.vcov = mat_mul(&mat_mul(&jac, &v_free), &jt);
    res.v_free = v_free;
    res.is_svy = true;
}

// ============================================================================
// Predictions and marginal quantities
// ============================================================================

/// Compute class-specific prior probabilities, posterior probabilities, etas, mus, densities, etc.
pub fn predict_component_vectors(
    res: &FmmResult,
    v_free: &[f64],
    c: usize,
    x_override: Option<&[Vec<f64>]>,
    z_override: Option<&[Vec<f64>]>,
    nooffset: bool,
    outcome_idx: usize,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let comp = &res.components[c];
    let n = res.n_rows;
    let up = unpack_free_to_scaled(v_free, &res.components, &res.params, &res.param_map, res.lcbase);
    let (xs, _, _) = if let Some(xo) = x_override {
        let mut s = vec![vec![0.0; xo[0].len()]; n];
        for i in 0..n {
            for j in 0..xo[0].len() {
                s[i][j] = (xo[i][j] - res.param_map.comp_x_means[c][j]) / res.param_map.comp_x_sds[c][j];
            }
        }
        (s, Vec::<f64>::new(), Vec::<f64>::new())
    } else {
        let (s, m, sd) = column_scale_matrix(&comp.x, comp.has_cons, &res.weights);
        (s, m, sd)
    };
    let iv_zs = if let FmmComponentKind::Ivregress { ref z_mat, .. } = comp.kind {
        let src = z_override.unwrap_or(z_mat.as_slice());
        let kz = src[0].len();
        let mut s = vec![vec![0.0; kz]; n];
        for i in 0..n {
            for j in 0..kz {
                s[i][j] = (src[i][j] - res.param_map.iv_z_means[c][j]) / res.param_map.iv_z_sds[c][j];
            }
        }
        Some(s)
    } else {
        None
    };

    let mut etas_out = vec![0.0; n];
    let mut mus_out = vec![0.0; n];
    let mut dens_out = vec![0.0; n];
    let mut etas = Vec::with_capacity(4);
    for i in 0..n {
        if comp.kind.is_pointmass() {
            let v = match comp.kind {
                FmmComponentKind::Pointmass { value } => value as f64,
                _ => 0.0,
            };
            etas_out[i] = v;
            mus_out[i] = v;
            dens_out[i] = component_logpdf_obs(comp, i, &[], &[], res.param_map.comp_lnvar_floor[c]).exp();
            continue;
        }
        etas.clear();
        for (eq, beta) in up.comp_beta[c].iter().enumerate() {
            let row = if matches!(comp.kind, FmmComponentKind::Ivregress { .. }) && eq > 0 {
                &iv_zs.as_ref().unwrap()[i]
            } else {
                &xs[i]
            };
            let mut eta = if !nooffset && eq == 0 && !matches!(comp.kind, FmmComponentKind::Mlogit { .. }) {
                comp.offset[i]
            } else {
                0.0
            };
            for (j, &bv) in beta.iter().enumerate() {
                eta += row[j] * bv;
            }
            etas.push(eta);
        }
        etas_out[i] = if matches!(comp.kind, FmmComponentKind::Mlogit { .. }) {
            let idx = outcome_idx.min(etas.len().saturating_sub(1));
            etas[idx]
        } else {
            etas[0]
        };
        mus_out[i] = component_mu_obs(comp, i, &etas, &up.comp_aux[c], outcome_idx);
        dens_out[i] = component_logpdf_obs(comp, i, &etas, &up.comp_aux[c], res.param_map.comp_lnvar_floor[c]).exp();
    }
    (etas_out, mus_out, dens_out)
}

/// Observation-level prior class probabilities (`N x G`) evaluated dynamically at `v_free`,
/// optionally overriding per-class latent-class design matrices `lc_z_overrides`.
pub fn predict_prior_probs(
    res: &FmmResult,
    v_free: &[f64],
    lc_z_overrides: Option<&[Vec<Vec<f64>>]>,
) -> Vec<Vec<f64>> {
    let g = res.n_classes;
    let n = res.n_rows;
    let up = unpack_free_to_scaled(v_free, &res.components, &res.params, &res.param_map, res.lcbase);
    let mut priors = vec![vec![0.0; g]; n];
    let mut lgs = vec![0.0; g];
    for i in 0..n {
        for c in 0..g {
            if c == res.lcbase {
                lgs[c] = 0.0;
            } else {
                let z_src = lc_z_overrides
                    .and_then(|ov| ov.get(c))
                    .map(|m| m.as_slice())
                    .or_else(|| res.components[c].lcprob_z.as_deref())
                    .unwrap_or(res.lcprob_z.as_slice());
                let row = &z_src[i];
                let mut z = 0.0;
                for (j, &gv) in up.lc_gamma[c].iter().enumerate() {
                    let scaled = (row[j] - res.param_map.lc_z_means[c][j])
                        / res.param_map.lc_z_sds[c][j];
                    z += scaled * gv;
                }
                lgs[c] = z;
            }
        }
        let lse = log_sum_exp(&lgs);
        for c in 0..g {
            priors[i][c] = (lgs[c] - lse).exp();
        }
    }
    priors
}

/// Marginal prior class probabilities evaluated at free vector `v_free`.
pub fn eval_marginal_class_probs(res: &FmmResult, v_free: &[f64], posterior: bool) -> Vec<f64> {
    let g = res.n_classes;
    let n = res.n_rows;
    let (comp_xs, iv_zs, lc_zs) = build_scaled_caches(res);
    let (_, _, prior, post) = eval_marginal_ll(
        v_free,
        &res.components,
        &res.params,
        &res.param_map,
        res.lcbase,
        &comp_xs,
        &iv_zs,
        &lc_zs,
        &res.weights,
    );
    let src = if posterior { &post } else { &prior };
    let wsum: f64 = res.weights.iter().sum::<f64>().max(1e-12);
    let mut out = vec![0.0; g];
    for i in 0..n {
        for c in 0..g {
            out[c] += res.weights[i] * src[i][c];
        }
    }
    for v in &mut out {
        *v /= wsum;
    }
    out
}

/// Compute delta-method variance-covariance matrix `G * V_free * G'` for any vector function `f(v_free)`.
pub fn delta_method_vcov_free<F>(res: &FmmResult, f: F) -> (Vec<f64>, Vec<Vec<f64>>)
where
    F: Fn(&[f64]) -> Vec<f64>,
{
    let val0 = f(&res.u_hat);
    let m = val0.len();
    let pf = res.u_hat.len();
    if pf == 0 {
        return (val0, vec![vec![0.0; m]; m]);
    }
    let v_free = if res.v_free.len() == pf {
        &res.v_free
    } else {
        &res.a_inv_free
    };
    let mut grad = vec![vec![0.0; pf]; m];
    let mut vp = res.u_hat.clone();
    for j in 0..pf {
        let h = 1e-6 * (1.0 + res.u_hat[j].abs());
        vp[j] = res.u_hat[j] + h;
        let fp = f(&vp);
        vp[j] = res.u_hat[j] - h;
        let fm = f(&vp);
        vp[j] = res.u_hat[j];
        let inv2h = 0.5 / h;
        for i in 0..m {
            grad[i][j] = (fp[i] - fm[i]) * inv2h;
        }
    }
    let mut gt = vec![vec![0.0; m]; pf];
    for i in 0..m {
        for j in 0..pf {
            gt[j][i] = grad[i][j];
        }
    }
    let v_out = mat_mul(&mat_mul(&grad, v_free), &gt);
    (val0, v_out)
}

#[allow(clippy::type_complexity)]
fn build_scaled_caches(
    res: &FmmResult,
) -> (Vec<Vec<Vec<f64>>>, Vec<Option<Vec<Vec<f64>>>>, Vec<Vec<Vec<f64>>>) {
    let mut comp_xs = Vec::with_capacity(res.n_classes);
    let mut iv_zs = Vec::with_capacity(res.n_classes);
    let mut lc_zs = Vec::with_capacity(res.n_classes);
    for c in 0..res.n_classes {
        let comp = &res.components[c];
        let n = comp.x.len();
        let kx = comp.x[0].len();
        let mut xs = vec![vec![0.0; kx]; n];
        for i in 0..n {
            for j in 0..kx {
                xs[i][j] = (comp.x[i][j] - res.param_map.comp_x_means[c][j]) / res.param_map.comp_x_sds[c][j];
            }
        }
        comp_xs.push(xs);
        if let FmmComponentKind::Ivregress { ref z_mat, .. } = comp.kind {
            let kz = z_mat[0].len();
            let mut zs = vec![vec![0.0; kz]; n];
            for i in 0..n {
                for j in 0..kz {
                    zs[i][j] = (z_mat[i][j] - res.param_map.iv_z_means[c][j]) / res.param_map.iv_z_sds[c][j];
                }
            }
            iv_zs.push(Some(zs));
        } else {
            iv_zs.push(None);
        }
        let z_src = comp.lcprob_z.as_deref().unwrap_or(res.lcprob_z.as_slice());
        let klz = z_src[0].len();
        let mut lzs = vec![vec![0.0; klz]; n];
        for i in 0..n {
            for j in 0..klz {
                lzs[i][j] = (z_src[i][j] - res.param_map.lc_z_means[c][j]) / res.param_map.lc_z_sds[c][j];
            }
        }
        lc_zs.push(lzs);
    }
    (comp_xs, iv_zs, lc_zs)
}

/// Ramaswamy et al. (1993) entropy in `[0, 1]`. Returns `None` for 1-class models.
pub fn compute_entropy(res: &FmmResult) -> Option<f64> {
    if res.n_classes < 2 || res.n_rows == 0 {
        return None;
    }
    let wsum: f64 = res.weights.iter().sum::<f64>().max(1e-12);
    let mut sum_p_lnp = 0.0;
    for i in 0..res.n_rows {
        let wi = res.weights[i];
        for c in 0..res.n_classes {
            let p = res.post_probs[i][c];
            if p > 1e-300 {
                sum_p_lnp += wi * p * p.ln();
            }
        }
    }
    let ent = 1.0 + sum_p_lnp / (wsum * (res.n_classes as f64).ln());
    Some(ent.clamp(0.0, 1.0))
}

// ============================================================================
// Vuong-Lo-Mendell-Rubin & Imhof (1961) weighted chi^2_1 tail probability
// ============================================================================

/// Compute `(df, vlmr, p_vlmr, lmr, p_lmr)` comparing `m1` (`C-1` classes) vs `m2` (`C` classes).
pub fn compute_vlmr_lmr(m1: &FmmResult, m2: &FmmResult) -> Option<(f64, f64, f64, f64, f64)> {
    if m2.n_classes != m1.n_classes + 1
        || m1.n_rows != m2.n_rows
        || m1.n_rows == 0
        || m1.sample_mask != m2.sample_mask
        || !m1.depvar_summary.eq_ignore_ascii_case(&m2.depvar_summary)
        || m1.weights.len() != m2.weights.len()
        || m1
            .weights
            .iter()
            .zip(&m2.weights)
            .any(|(a, b)| (a - b).abs() > 1e-12 * (1.0 + a.abs()))
        || m2.rank <= m1.rank
    {
        return None;
    }
    compute_vlmr_lmr_from_scores(
        m2.n_obs_eff,
        m1.ll,
        m2.ll,
        m1.rank,
        m2.rank,
        &m2.weights,
        &m1.obs_scores_free,
        &m1.a_inv_free,
        &m2.obs_scores_free,
        &m2.a_inv_free,
    )
}

/// Core Imhof (1961) VLMR/LMR computation shared between `fmm` and `gsem` latent-class models.
#[allow(clippy::too_many_arguments)]
pub fn compute_vlmr_lmr_from_scores(
    n_obs_eff: f64,
    ll1: f64,
    ll2: f64,
    rank1: usize,
    rank2: usize,
    weights: &[f64],
    scores1: &[Vec<f64>],
    a_inv1: &[Vec<f64>],
    scores2: &[Vec<f64>],
    a_inv2: &[Vec<f64>],
) -> Option<(f64, f64, f64, f64, f64)> {
    if rank2 <= rank1 || scores1.is_empty() || scores1.len() != scores2.len() {
        return None;
    }
    let df = (rank2 - rank1) as f64;
    let n = n_obs_eff.max(2.0);
    let vlmr = (2.0 * (ll2 - ll1)).max(0.0);
    let lmr = vlmr / (1.0 + 1.0 / (df * n.ln()));

    let p1 = a_inv1.len();
    let p2 = a_inv2.len();
    let m = p2 + p1;
    if m == 0 {
        return Some((df, vlmr, f64::NAN, lmr, f64::NAN));
    }
    if scores1[0].len() != p1 || scores2[0].len() != p2 {
        return None;
    }

    let n_rows = scores2.len();
    let a2_inv_sqrt = sym_sqrt(a_inv2, false);
    let a1_inv_sqrt = sym_sqrt(a_inv1, false);
    let mut gmat = vec![vec![0.0; m]; m];
    let mut u2 = vec![0.0; p2];
    let mut u1 = vec![0.0; p1];
    for i in 0..n_rows {
        let wi = weights.get(i).copied().unwrap_or(1.0);
        let s2 = &scores2[i];
        let s1 = &scores1[i];
        for a in 0..p2 {
            let mut acc = 0.0;
            for b in 0..p2 {
                acc += s2[b] * a2_inv_sqrt[b][a];
            }
            u2[a] = acc;
        }
        for a in 0..p1 {
            let mut acc = 0.0;
            for b in 0..p1 {
                acc += s1[b] * a1_inv_sqrt[b][a];
            }
            u1[a] = acc;
        }
        for a in 0..p2 {
            let wa = wi * u2[a];
            for b in a..p2 {
                gmat[a][b] += wa * u2[b];
            }
            for b in 0..p1 {
                gmat[a][p2 + b] += wa * u1[b];
            }
        }
        for a in 0..p1 {
            let wa = wi * u1[a];
            for b in a..p1 {
                gmat[p2 + a][p2 + b] += wa * u1[b];
            }
        }
    }
    for a in 0..m {
        for b in 0..a {
            gmat[a][b] = gmat[b][a];
        }
    }
    let g_sqrt = sym_sqrt(&gmat, false);
    let mut wmat = vec![vec![0.0; m]; m];
    for i in 0..m {
        for j in i..m {
            let mut s = 0.0;
            for k in 0..p2 {
                s += g_sqrt[i][k] * g_sqrt[j][k];
            }
            for k in p2..m {
                s -= g_sqrt[i][k] * g_sqrt[j][k];
            }
            wmat[i][j] = s;
            wmat[j][i] = s;
        }
    }
    let (evals, _) = jacobi_eigen_symmetric(&wmat);
    let weights_chi: Vec<f64> = evals.into_iter().filter(|&e| e.abs() > 1e-6).collect();
    let p_vlmr = imhof_tail_prob(&weights_chi, vlmr);
    let p_lmr = imhof_tail_prob(&weights_chi, lmr);
    Some((df, vlmr, p_vlmr, lmr, p_lmr))
}

/// Imhof (1961) upper-tail probability `Pr(sum_j lambda_j * chi2_1_j > x)`.
pub fn imhof_tail_prob(lambdas: &[f64], x: f64) -> f64 {
    let max_abs = lambdas.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
    if max_abs <= 1e-15 {
        return if x < 0.0 { 1.0 } else { 0.0 };
    }
    let active: Vec<f64> = lambdas
        .iter()
        .copied()
        .filter(|v| v.abs() > 1e-12 * max_abs)
        .collect();
    if active.is_empty() {
        return if x < 0.0 { 1.0 } else { 0.0 };
    }
    let integrand = |u: f64| -> f64 {
        if u <= 0.0 {
            return 0.5 * (active.iter().sum::<f64>() - x);
        }
        let mut theta = -0.5 * u * x;
        let mut rho_ln = 0.0;
        for &l in &active {
            let ul = u * l;
            theta += 0.5 * ul.atan();
            rho_ln += 0.25 * (ul * ul).ln_1p();
        }
        if rho_ln > 700.0 {
            return 0.0;
        }
        theta.sin() / (u * rho_ln.exp())
    };

    #[allow(clippy::excessive_precision)]
    const GL_X: [f64; 8] = [
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
        0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363,
    ];
    #[allow(clippy::excessive_precision)]
    const GL_W: [f64; 8] = [
        0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
        0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
    ];
    let gl8 = |a: f64, b: f64| -> f64 {
        let mid = 0.5 * (a + b);
        let half = 0.5 * (b - a);
        let mut s = 0.0;
        for j in 0..8 {
            s += GL_W[j] * integrand(mid + half * GL_X[j]);
        }
        half * s
    };

    let sum_l2: f64 = active.iter().map(|&l| l * l).sum();
    let u_scale = 1.0 / sum_l2.max(1e-24).sqrt();

    if x.abs() <= 1e-8 * max_abs {
        // Non-oscillatory tail: map u = u_scale * (t / (1 - t))^2 for t in (0, 1)
        let n_panels = 64usize;
        let mut integral = 0.0;
        for k in 0..n_panels {
            let a = k as f64 / n_panels as f64;
            let b = (k + 1) as f64 / n_panels as f64;
            let mid = 0.5 * (a + b);
            let half = 0.5 * (b - a);
            let mut sub = 0.0;
            for j in 0..8 {
                let t = mid + half * GL_X[j];
                let om = 1.0 - t;
                let r = t / om;
                let u = u_scale * r * r;
                let du_dt = u_scale * 2.0 * r / (om * om);
                sub += GL_W[j] * integrand(u) * du_dt;
            }
            integral += half * sub;
        }
        return (0.5 + integral / PI).clamp(0.0, 1.0);
    }

    // Oscillatory tail with asymptotic half-period H = 2*pi/|x|.
    // Integrate [0, u_base] with bounded panel width, then accelerate the alternating
    // half-period tail via van Wijngaarden's Euler transformation.
    let half_period = 2.0 * PI / x.abs();
    let min_abs = active.iter().map(|v| v.abs()).fold(f64::INFINITY, f64::min);
    let u_knee = (20.0 / min_abs.max(1e-12 * max_abs)).min(200.0 * u_scale);
    let n_base_hp = ((u_knee / half_period).ceil() as usize).clamp(4, 256);
    let u_base = n_base_hp as f64 * half_period;

    let mut integral = 0.0;
    // Resolve [0, u_base] with GL-8 sub-panels capped by min(0.5 * half_period, 0.5 * u_scale)
    let target_h = (0.5 * half_period).min(0.5 * u_scale);
    // Extra resolution near 0 where atan(u * l) bends fastest
    let near = (2.0 * u_scale).min(u_base);
    let n_near = ((near / (target_h * 0.5)).ceil() as usize).clamp(8, 256);
    for k in 0..n_near {
        let a = near * (k as f64) / (n_near as f64);
        let b = near * ((k + 1) as f64) / (n_near as f64);
        integral += gl8(a, b);
    }
    let mut cur = near;
    while cur < u_base - 1e-12 * half_period {
        let next = (cur + target_h).min(u_base);
        integral += gl8(cur, next);
        cur = next;
    }

    // Collect alternating half-period tail integrals and apply Euler transformation
    let mut terms = Vec::with_capacity(48);
    let mut all_tiny = true;
    for k in 0..48 {
        let a = u_base + (k as f64) * half_period;
        let b = a + half_period;
        // Subdivide into 2 GL-8 panels to guarantee precision on each half-period
        let mid = 0.5 * (a + b);
        let t = gl8(a, mid) + gl8(mid, b);
        if t.abs() > 1e-13 {
            all_tiny = false;
        }
        terms.push(t);
        if k >= 8 && t.abs() < 1e-12 {
            break;
        }
    }
    if all_tiny {
        integral += terms.iter().sum::<f64>();
    } else {
        // Compute forward differences of `terms` for Euler series acceleration
        let mut diffs = terms.clone();
        let mut tail = 0.0;
        let mut pow2 = 0.5_f64;
        for m in 0..diffs.len() {
            tail += pow2 * diffs[0];
            if m + 1 < diffs.len() {
                for i in 0..(diffs.len() - 1 - m) {
                    diffs[i] += diffs[i + 1];
                }
                pow2 *= 0.5;
            }
            if pow2 * diffs[0].abs() < 1e-14 && m >= 12 {
                break;
            }
        }
        integral += tail;
    }
    (0.5 + integral / PI).clamp(0.0, 1.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn imhof_matches_chi2_tail() {
        // Single weight lambda = 1 => chi2(1)
        let p = imhof_tail_prob(&[1.0], 3.841459);
        assert!((p - 0.05).abs() < 1e-5, "chi2(1) got {p}");
        // Equal weights => chi2(3)
        let p3 = imhof_tail_prob(&[1.0, 1.0, 1.0], 7.814728);
        assert!((p3 - 0.05).abs() < 1e-5, "chi2(3) got {p3}");
        // Mixed positive/negative weights at x = 0: P(Z1^2 > 0.5 Z2^2) = (2/pi)*atan(sqrt(2))
        let pm = imhof_tail_prob(&[1.0, -0.5], 0.0);
        let exp_pm = (2.0 / PI) * 2.0_f64.sqrt().atan();
        assert!((pm - exp_pm).abs() < 1e-5, "mixed x=0 got {pm}, exp {exp_pm}");
    }

    #[test]
    fn log_sum_exp_stable() {
        let v = [-1000.0, -1001.0];
        let lse = log_sum_exp(&v);
        assert!((lse - (-1000.0 + (1.0 + (-1.0_f64).exp()).ln())).abs() < 1e-12);
    }

    #[test]
    fn component_logpdf_obs_matches_closed_form() {
        let mk = |kind: FmmComponentKind, y: f64| FmmComponentSpec {
            class_idx: 0,
            kind,
            depvar_name: "y".to_string(),
            y: vec![y],
            x: vec![vec![1.0]],
            x_names: vec!["_cons".to_string()],
            x_terms: Vec::new(),
            has_cons: true,
            offset: vec![0.0],
            offset_name: None,
            lcprob_z: None,
            lcprob_names: None,
            lcprob_terms: None,
            lcprob_has_cons: true,
            asis: false,
        };
        let g = mk(FmmComponentKind::Regress, 2.0);
        let lg = component_logpdf_obs(&g, 0, &[1.5], &[0.5], -50.0);
        let exp_g = -0.5 * (LN_2PI + 0.5_f64.ln() + (0.5_f64 * 0.5) / 0.5);
        assert!((lg - exp_g).abs() < 1e-10, "gauss got {lg} exp {exp_g}");

        let p = mk(FmmComponentKind::Poisson, 3.0);
        let lp = component_logpdf_obs(&p, 0, &[2.0_f64.ln()], &[], -50.0);
        let exp_p = -2.0 + 3.0 * 2.0_f64.ln() - ln_gamma(4.0);
        assert!((lp - exp_p).abs() < 1e-10, "pois got {lp} exp {exp_p}");

        let pm0 = mk(FmmComponentKind::Pointmass { value: 0 }, 0.0);
        let pm1 = mk(FmmComponentKind::Pointmass { value: 0 }, 1.0);
        assert_eq!(component_logpdf_obs(&pm0, 0, &[], &[], -50.0), 0.0);
        assert!(component_logpdf_obs(&pm1, 0, &[], &[], -50.0) < -1e10);

        let w_aft = mk(
            FmmComponentKind::Streg {
                dist: FmmSurvivalDist::Weibull,
                aft: true,
                d: vec![1.0],
                t0: vec![0.0],
            },
            2.0,
        );
        let lw = component_logpdf_obs(&w_aft, 0, &[0.5], &[0.2_f64], -50.0);
        let p_s = 0.2_f64.exp();
        let lam = (-p_s * 0.5).exp();
        let exp_w = (p_s * lam * 2.0_f64.powf(p_s - 1.0)).ln() - lam * 2.0_f64.powf(p_s);
        assert!((lw - exp_w).abs() < 1e-9, "weib aft got {lw} exp {exp_w}");
    }

    #[test]
    fn fit_fmm_gaussian_lcinvariant_and_vlmr() {
        let mut rng = Mt64::new(2026);
        let n = 120usize;
        let mut y = Vec::with_capacity(n);
        let mut x = Vec::with_capacity(n);
        for i in 0..n {
            let mu = if i < n / 2 { -3.0 } else { 3.0 };
            let u1 = ((rng.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).max(1e-12);
            let u2 = (rng.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
            let z = (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos();
            y.push(mu + 0.5 * z);
            x.push(vec![1.0]);
        }
        let mk_comp = |ci| FmmComponentSpec {
            class_idx: ci,
            kind: FmmComponentKind::Regress,
            depvar_name: "y".to_string(),
            y: y.clone(),
            x: x.clone(),
            x_names: vec!["_cons".to_string()],
            x_terms: Vec::new(),
            has_cons: true,
            offset: vec![0.0; n],
            offset_name: None,
            lcprob_z: None,
            lcprob_names: None,
            lcprob_terms: None,
            lcprob_has_cons: true,
            asis: false,
        };
        let mk_opts = |errvar| FmmOptions {
            lclabel: "Class".to_string(),
            lcbase: 0,
            lcinvariant: LcInvariant { errvar, ..LcInvariant::default() },
            vce: VceMode::Oim,
            cluster_ids: None,
            startvalues: StartValuesSpec::Factor,
            em_iterate: 20,
            em_tol: 1e-4,
            em_ltol: 1e-6,
            iterate: 200,
            tol: 1e-6,
            ltol: 1e-7,
            nrtol: 1e-5,
            nonrtol: false,
            difficult: false,
            technique: "nr".to_string(),
            log: false,
            trace: false,
            noestimate: false,
            from: None,
            constraints: Vec::new(),
        };
        let w = vec![1.0; n];
        let mask = vec![true; n];
        let zmat = vec![vec![1.0]; n];
        let znames = vec!["_cons".to_string()];

        let r1 = fit_fmm(vec![mk_comp(0)], zmat.clone(), znames.clone(), true, false, mk_opts(false), mask.clone(), w.clone(), None, None, None, None, false, &mut rng, true).unwrap();
        let r2 = fit_fmm(vec![mk_comp(0), mk_comp(1)], zmat.clone(), znames.clone(), true, false, mk_opts(false), mask.clone(), w.clone(), None, None, None, None, false, &mut rng, true).unwrap();
        let r2_inv = fit_fmm(vec![mk_comp(0), mk_comp(1)], zmat, znames, true, false, mk_opts(true), mask, w, None, None, None, None, false, &mut rng, true).unwrap();

        assert!(r2.ll > r1.ll + 50.0, "expected large LL gain: {} vs {}", r2.ll, r1.ll);
        assert_eq!(r2_inv.b.len(), 5);
        assert_eq!(r2_inv.rank, 4);
        assert!((r2_inv.b[2] - r2_inv.b[4]).abs() < 1e-8, "shared variance should match");
        let ent = compute_entropy(&r2).unwrap();
        assert!(ent > 0.95, "expected sharp separation entropy > 0.95, got {ent}");
        let (df, vlmr, pv, lmr, pl) = compute_vlmr_lmr(&r1, &r2).unwrap();
        assert_eq!(df, 3.0);
        assert!(vlmr > 100.0 && lmr > 90.0);
        assert!(pv < 1e-3 && pl < 1e-3, "expected tiny p-values, got pv={pv} pl={pl}");
    }

    fn mk_test_comp(
        ci: usize,
        kind: FmmComponentKind,
        y: Vec<f64>,
        x: Vec<Vec<f64>>,
        x_names: Vec<String>,
        has_cons: bool,
    ) -> FmmComponentSpec {
        let n = y.len();
        FmmComponentSpec {
            class_idx: ci,
            kind,
            depvar_name: "y".to_string(),
            y,
            x,
            x_names,
            x_terms: Vec::new(),
            has_cons,
            offset: vec![0.0; n],
            offset_name: None,
            lcprob_z: None,
            lcprob_names: None,
            lcprob_terms: None,
            lcprob_has_cons: true,
            asis: false,
        }
    }

    fn mk_test_opts(lcinvariant: LcInvariant, vce: VceMode, constraints: Vec<(Vec<f64>, f64)>) -> FmmOptions {
        FmmOptions {
            lclabel: "Class".to_string(),
            lcbase: 0,
            lcinvariant,
            vce,
            cluster_ids: None,
            startvalues: StartValuesSpec::Factor,
            em_iterate: 20,
            em_tol: 1e-5,
            em_ltol: 1e-7,
            iterate: 250,
            tol: 1e-7,
            ltol: 1e-8,
            nrtol: 1e-6,
            nonrtol: false,
            difficult: false,
            technique: "nr".to_string(),
            log: false,
            trace: false,
            noestimate: false,
            from: None,
            constraints,
        }
    }

    fn test_norm_draw(rng: &mut Mt64) -> f64 {
        let u1 = ((rng.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).max(1e-12);
        let u2 = (rng.next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }

    #[test]
    fn obs_scores_and_gradient_match_posted_fd() {
        let mut rng = Mt64::new(77);
        let n = 80usize;
        let mut y = Vec::with_capacity(n);
        let mut x = Vec::with_capacity(n);
        for i in 0..n {
            let x1 = 10.0 + 0.5 * test_norm_draw(&mut rng);
            let mu = if i < n / 2 { 1.0 + 0.01 * x1 } else { 1.005 + 0.02 * x1 };
            y.push(mu + 0.0013 * test_norm_draw(&mut rng));
            x.push(vec![x1, 1.0]);
        }
        let zmat = vec![vec![1.0]; n];
        let znames = vec!["_cons".to_string()];
        let w = vec![1.0; n];
        let mask = vec![true; n];
        let r = fit_fmm(
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["x1".into(), "_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["x1".into(), "_cons".into()], true),
            ],
            zmat,
            znames,
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, Vec::new()),
            mask,
            w.clone(),
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();

        // Sum of posted observation scores equals posted gradient
        let k = r.b.len();
        for j in 0..k {
            let s_sum: f64 = r.obs_scores.iter().map(|row| row[j]).sum();
            assert!((s_sum - r.gradient[j]).abs() < 1e-6 * (1.0 + r.gradient[j].abs()), "j={j}: {s_sum} vs {}", r.gradient[j]);
        }

        // Direct posted-space finite difference check on every parameter (including tiny ExpVariance!)
        let eval_obs_ll_posted = |theta: &[f64]| -> f64 {
            let mut total = 0.0;
            let gamma = theta[0];
            let p1 = invlogit(-gamma);
            let p2 = 1.0 - p1;
            for i in 0..n {
                let eta1 = theta[1] * x[i][0] + theta[2];
                let eta2 = theta[4] * x[i][0] + theta[5];
                let lf1 = component_logpdf_obs(&r.components[0], i, &[eta1], &[theta[3]], -40.0);
                let lf2 = component_logpdf_obs(&r.components[1], i, &[eta2], &[theta[6]], -40.0);
                total += log_sum_exp(&[p1.ln() + lf1, p2.ln() + lf2]);
            }
            total
        };
        for j in 0..k {
            let h = if r.params[j].transform == ParamTransform::ExpVariance {
                1e-5 * r.b[j].abs().max(1e-8)
            } else {
                1e-5 * (1.0 + r.b[j].abs())
            };
            let mut tp = r.b.clone();
            let mut tm = r.b.clone();
            tp[j] += h;
            tm[j] -= h;
            let fd = (eval_obs_ll_posted(&tp) - eval_obs_ll_posted(&tm)) / (2.0 * h);
            let tol = 1e-2 * (1.0 + fd.abs()) + 1e-4;
            assert!((r.gradient[j] - fd).abs() < tol, "param {j} ({}): grad={} fd={}", r.params[j].legend, r.gradient[j], fd);
        }
    }

    #[test]
    fn lcinvariant_cons_and_constraints_in_posted_space() {
        let mut rng = Mt64::new(101);
        let n = 120usize;
        let mut y = Vec::with_capacity(n);
        let mut x = Vec::with_capacity(n);
        for i in 0..n {
            let x1 = 10.0 + test_norm_draw(&mut rng);
            let mu = if i < n / 2 { 2.0 + 0.5 * x1 } else { 2.0 + 1.5 * x1 };
            y.push(mu + 0.5 * test_norm_draw(&mut rng));
            x.push(vec![x1, 1.0]);
        }
        let zmat = vec![vec![1.0]; n];
        let znames = vec!["_cons".to_string()];
        let w = vec![1.0; n];
        let mask = vec![true; n];
        let comps = || {
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["x1".into(), "_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["x1".into(), "_cons".into()], true),
            ]
        };

        let r_inv = fit_fmm(
            comps(),
            zmat.clone(),
            znames.clone(),
            true,
            false,
            mk_test_opts(LcInvariant { cons: true, ..LcInvariant::default() }, VceMode::Oim, Vec::new()),
            mask.clone(),
            w.clone(),
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        assert!((r_inv.b[2] - r_inv.b[5]).abs() < 1e-10, "posted intercepts must match: {} vs {}", r_inv.b[2], r_inv.b[5]);
        assert!((r_inv.b[1] - r_inv.b[4]).abs() > 0.3, "slopes should remain distinct");

        // User linear constraint on posted _cons: theta[2] = 5.0, plus var constraint theta[3] = 0.8
        let mut a_c = vec![0.0; 7];
        a_c[2] = 1.0;
        let mut a_v = vec![0.0; 7];
        a_v[3] = 1.0;
        let r_cns = fit_fmm(
            comps(),
            zmat.clone(),
            znames.clone(),
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, vec![(a_c, 5.0), (a_v, 0.8)]),
            mask.clone(),
            w.clone(),
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        assert!((r_cns.b[2] - 5.0).abs() < 1e-10, "intercept constraint violated: {}", r_cns.b[2]);
        assert!((r_cns.b[3] - 0.8).abs() < 1e-10, "variance constraint violated: {}", r_cns.b[3]);

        // Variance equality constraint: theta[3] - theta[6] = 0
        let mut a_veq = vec![0.0; 7];
        a_veq[3] = 1.0;
        a_veq[6] = -1.0;
        let r_veq = fit_fmm(
            comps(),
            zmat.clone(),
            znames.clone(),
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, vec![(a_veq, 0.0)]),
            mask.clone(),
            w.clone(),
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        assert!((r_veq.b[3] - r_veq.b[6]).abs() < 1e-10, "var equality failed: {} vs {}", r_veq.b[3], r_veq.b[6]);

        // Unsupported nonlinear aux constraint (var1 + var2 = 1) must return Err
        let mut a_bad = vec![0.0; 7];
        a_bad[3] = 1.0;
        a_bad[6] = 1.0;
        let err = fit_fmm(
            comps(),
            zmat,
            znames,
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, vec![(a_bad, 1.0)]),
            mask,
            w,
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        );
        assert!(err.is_err(), "var1 + var2 = 1 should be rejected");
    }

    #[test]
    fn delta_method_small_scale_robust_opg_preserves_se() {
        let mut rng = Mt64::new(303);
        let n = 120usize;
        let mut y = Vec::with_capacity(n);
        let x = vec![vec![1.0]; n];
        for i in 0..n {
            let mu = if i < n / 2 { 0.072 } else { 0.080 };
            y.push(mu + 0.0013 * test_norm_draw(&mut rng));
        }
        let zmat = vec![vec![1.0]; n];
        let znames = vec!["_cons".to_string()];
        let w = vec![1.0; n];
        let mask = vec![true; n];
        let mut r = fit_fmm(
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y, x, vec!["_cons".into()], true),
            ],
            zmat,
            znames,
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Robust, Vec::new()),
            mask,
            w,
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        let (_, v_rob) = delta_method_vcov_free(&r, |v| {
            let t = unpack_free_to_posted(v, &r.components, &r.params, &r.param_map, r.lcbase);
            vec![t[2], t[4]]
        });
        assert!(v_rob[0][0] > 0.0 && v_rob[1][1] > 0.0, "robust small-scale variance SEs must be > 0: {v_rob:?}");
        apply_opg_vce(&mut r);
        let (_, v_opg) = delta_method_vcov_free(&r, |v| {
            let t = unpack_free_to_posted(v, &r.components, &r.params, &r.param_map, r.lcbase);
            vec![t[2], t[4]]
        });
        assert!(v_opg[0][0] > 0.0 && v_opg[1][1] > 0.0, "OPG small-scale variance SEs must be > 0: {v_opg:?}");
    }

    #[test]
    fn fweight_robust_matches_expanded_data() {
        let mut rng = Mt64::new(404);
        let n = 50usize;
        let mut y = Vec::new();
        let mut x = Vec::new();
        let mut fw = Vec::new();
        let mut y_exp = Vec::new();
        let mut x_exp = Vec::new();
        for i in 0..n {
            let yi = if i < n / 2 { -2.0 } else { 2.0 } + 0.5 * test_norm_draw(&mut rng);
            let wi = 1 + (i % 3);
            y.push(yi);
            x.push(vec![1.0]);
            fw.push(wi as f64);
            for _ in 0..wi {
                y_exp.push(yi);
                x_exp.push(vec![1.0]);
            }
        }
        let r_fw = fit_fmm(
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y, x, vec!["_cons".into()], true),
            ],
            vec![vec![1.0]; n],
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Robust, Vec::new()),
            vec![true; n],
            fw,
            Some("fweight".into()),
            Some("= fw".into()),
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        let ne = y_exp.len();
        let r_exp = fit_fmm(
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y_exp.clone(), x_exp.clone(), vec!["_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y_exp, x_exp, vec!["_cons".into()], true),
            ],
            vec![vec![1.0]; ne],
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Robust, Vec::new()),
            vec![true; ne],
            vec![1.0; ne],
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        for i in 0..r_fw.b.len() {
            for j in 0..r_fw.b.len() {
                assert!(
                    (r_fw.vcov[i][j] - r_exp.vcov[i][j]).abs() < 1e-6,
                    "vcov[{i}][{j}]: fw={} exp={}",
                    r_fw.vcov[i][j],
                    r_exp.vcov[i][j]
                );
            }
        }
    }

    #[test]
    fn ologit_and_gamma_tail_stability() {
        let ol = mk_test_comp(0, FmmComponentKind::Ologit { categories: vec![1.0, 2.0, 3.0] }, vec![2.0], vec![vec![1.0]], vec!["x".into()], false);
        let lp1 = component_logpdf_obs(&ol, 0, &[-50.0], &[0.0, 1.0], -30.0);
        let lp2 = component_logpdf_obs(&ol, 0, &[-51.0], &[0.0, 1.0], -30.0);
        assert!(lp1.is_finite() && lp1 > -100.0 && (lp1 - lp2).abs() > 0.5, "ologit tail collapsed: {lp1} vs {lp2}");
        let (de, da) = component_logpdf_grad_obs(&ol, 0, &[-50.0], &[0.0, 1.0], -30.0).unwrap();
        assert!((de[0] - (lp1 - lp2)).abs() < 0.05 || (de[0] - 1.0).abs() < 1e-6, "ologit grad: {de:?} {da:?}");

        let (_, ls1, _) = survival_terms(FmmSurvivalDist::Gamma, true, 1000.0, 0.0, 0.0, &[0.0]);
        let (_, ls2, _) = survival_terms(FmmSurvivalDist::Gamma, true, 1010.0, 0.0, 0.0, &[0.0]);
        assert!(ls1 < -900.0 && ls2 < ls1 - 5.0, "gamma far tail should decrease smoothly: {ls1} vs {ls2}");
    }

    #[test]
    fn vlmr_rejects_mismatched_sample_or_nonpositive_df() {
        let mut rng = Mt64::new(505);
        let n = 60usize;
        let y: Vec<f64> = (0..n).map(|i| if i < 30 { -2.0 } else { 2.0 } + 0.4 * test_norm_draw(&mut rng)).collect();
        let x = vec![vec![1.0]; n];
        let z = vec![vec![1.0]; n];
        let r1 = fit_fmm(
            vec![mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["_cons".into()], true)],
            z.clone(),
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, Vec::new()),
            vec![true; n],
            vec![1.0; n],
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        let mut r2 = fit_fmm(
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y, x, vec!["_cons".into()], true),
            ],
            z,
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, Vec::new()),
            vec![true; n],
            vec![1.0; n],
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        assert!(compute_vlmr_lmr(&r1, &r2).is_some());
        let saved_mask = r2.sample_mask.clone();
        r2.sample_mask[0] = false;
        assert!(compute_vlmr_lmr(&r1, &r2).is_none(), "must reject mismatched sample_mask");
        r2.sample_mask = saved_mask;
        r2.rank = r1.rank;
        assert!(compute_vlmr_lmr(&r1, &r2).is_none(), "must reject nonpositive df");
    }

    #[test]
    fn analytical_louis_grad_matches_fd_all_models() {
        type GradTestCase = (&'static str, FmmComponentKind, f64, Vec<f64>, Vec<f64>);
        let cases: Vec<GradTestCase> = vec![
            ("regress", FmmComponentKind::Regress, 1.3, vec![0.4], vec![0.7]),
            ("betareg", FmmComponentKind::Betareg { link: FmmLink::Logit }, 0.35, vec![-0.2], vec![1.1]),
            ("logit", FmmComponentKind::Logit, 1.0, vec![0.3], vec![]),
            ("probit", FmmComponentKind::Probit, 0.0, vec![0.5], vec![]),
            ("cloglog", FmmComponentKind::Cloglog, 1.0, vec![-0.4], vec![]),
            ("poisson", FmmComponentKind::Poisson, 3.0, vec![0.8], vec![]),
            ("nbreg_mean", FmmComponentKind::Nbreg { const_disp: false }, 4.0, vec![1.0], vec![-0.5]),
            ("nbreg_const", FmmComponentKind::Nbreg { const_disp: true }, 4.0, vec![1.0], vec![-0.3]),
            ("tpoisson_0", FmmComponentKind::Tpoisson { ll: vec![0.0] }, 3.0, vec![0.9], vec![]),
            ("tpoisson_2", FmmComponentKind::Tpoisson { ll: vec![2.0] }, 5.0, vec![1.2], vec![]),
            ("tobit_mid", FmmComponentKind::Tobit { ll: vec![Some(0.0)], ul: vec![Some(5.0)] }, 2.1, vec![1.5], vec![0.9]),
            ("tobit_lo", FmmComponentKind::Tobit { ll: vec![Some(0.0)], ul: vec![Some(5.0)] }, 0.0, vec![1.5], vec![0.9]),
            ("tobit_hi", FmmComponentKind::Tobit { ll: vec![Some(0.0)], ul: vec![Some(5.0)] }, 5.0, vec![1.5], vec![0.9]),
            ("intreg_iv", FmmComponentKind::Intreg { y_upper: vec![2.5] }, 1.0, vec![1.4], vec![0.8]),
            ("truncreg", FmmComponentKind::Truncreg { ll: vec![Some(0.0)], ul: vec![Some(6.0)] }, 2.2, vec![1.8], vec![1.2]),
            ("ologit_mid", FmmComponentKind::Ologit { categories: vec![1.0, 2.0, 3.0] }, 2.0, vec![0.3], vec![-0.5, 0.8]),
            ("oprobit_mid", FmmComponentKind::Oprobit { categories: vec![1.0, 2.0, 3.0] }, 2.0, vec![0.3], vec![-0.5, 0.8]),
            ("mlogit", FmmComponentKind::Mlogit { outcomes: vec![1.0, 2.0, 3.0], base_outcome: 1.0 }, 2.0, vec![0.4, -0.3], vec![]),
            ("ivregress", FmmComponentKind::Ivregress { endog_names: vec!["x2".into()], endog_y: vec![vec![0.7]], z_mat: vec![vec![1.0]], z_names: vec!["_cons".into()], z_has_cons: true, z_terms: Vec::new() }, 1.3, vec![0.5, 0.2], vec![1.2, 0.3, 0.9]),
            ("glm_gauss_log", FmmComponentKind::Glm { family: FmmGlmFamily::Gaussian, link: FmmLink::Log, binom_trials: None, nb_const_disp: false }, 2.3, vec![0.7], vec![0.6]),
            ("glm_bern_prob", FmmComponentKind::Glm { family: FmmGlmFamily::Bernoulli, link: FmmLink::Probit, binom_trials: None, nb_const_disp: false }, 1.0, vec![0.2], vec![]),
            ("glm_binom", FmmComponentKind::Glm { family: FmmGlmFamily::Binomial, link: FmmLink::Logit, binom_trials: Some(vec![5.0]), nb_const_disp: false }, 3.0, vec![0.4], vec![]),
            ("glm_exp", FmmComponentKind::Glm { family: FmmGlmFamily::Exponential, link: FmmLink::Log, binom_trials: None, nb_const_disp: false }, 1.8, vec![0.5], vec![]),
            ("glm_gamma", FmmComponentKind::Glm { family: FmmGlmFamily::Gamma, link: FmmLink::Log, binom_trials: None, nb_const_disp: false }, 2.1, vec![0.6], vec![-0.3]),
            ("glm_lnorm", FmmComponentKind::Glm { family: FmmGlmFamily::Lognormal, link: FmmLink::Log, binom_trials: None, nb_const_disp: false }, 2.1, vec![0.5], vec![-0.2]),
            ("glm_llog", FmmComponentKind::Glm { family: FmmGlmFamily::Loglogistic, link: FmmLink::Log, binom_trials: None, nb_const_disp: false }, 2.1, vec![0.5], vec![-0.2]),
            ("glm_weib", FmmComponentKind::Glm { family: FmmGlmFamily::Weibull, link: FmmLink::Log, binom_trials: None, nb_const_disp: false }, 2.1, vec![0.5], vec![0.2]),
            ("streg_exp_aft", FmmComponentKind::Streg { dist: FmmSurvivalDist::Exponential, aft: true, t0: vec![0.2], d: vec![1.0] }, 1.5, vec![0.4], vec![]),
            ("streg_weib_aft", FmmComponentKind::Streg { dist: FmmSurvivalDist::Weibull, aft: true, t0: vec![0.2], d: vec![1.0] }, 1.5, vec![0.4], vec![0.25]),
            ("streg_weib_ph", FmmComponentKind::Streg { dist: FmmSurvivalDist::Weibull, aft: false, t0: vec![0.2], d: vec![0.0] }, 1.5, vec![0.4], vec![0.25]),
            ("streg_llog", FmmComponentKind::Streg { dist: FmmSurvivalDist::Loglogistic, aft: true, t0: vec![0.2], d: vec![1.0] }, 1.5, vec![0.4], vec![-0.2]),
            ("streg_lnorm", FmmComponentKind::Streg { dist: FmmSurvivalDist::Lognormal, aft: true, t0: vec![0.2], d: vec![0.0] }, 1.5, vec![0.4], vec![-0.2]),
        ];
        for (name, kind, y, etas, aux) in cases {
            let comp = mk_test_comp(0, kind, vec![y], vec![vec![1.0]], vec!["_cons".into()], true);
            let (de, da) = component_logpdf_grad_obs(&comp, 0, &etas, &aux, -30.0)
                .unwrap_or_else(|| panic!("{name} returned None"));
            for j in 0..etas.len() {
                let h = 1e-6 * (1.0 + etas[j].abs());
                let mut ep = etas.clone();
                let mut em = etas.clone();
                ep[j] += h;
                em[j] -= h;
                let fd = (component_logpdf_obs(&comp, 0, &ep, &aux, -30.0)
                    - component_logpdf_obs(&comp, 0, &em, &aux, -30.0))
                    / (2.0 * h);
                assert!((de[j] - fd).abs() < 1e-5 * (1.0 + fd.abs()), "{name} eta[{j}]: got {} fd {fd}", de[j]);
            }
            for j in 0..aux.len() {
                let h = 1e-6 * (1.0 + aux[j].abs());
                let mut ap = aux.clone();
                let mut am = aux.clone();
                ap[j] += h;
                am[j] -= h;
                let fd = (component_logpdf_obs(&comp, 0, &etas, &ap, -30.0)
                    - component_logpdf_obs(&comp, 0, &etas, &am, -30.0))
                    / (2.0 * h);
                assert!((da[j] - fd).abs() < 1e-5 * (1.0 + fd.abs()), "{name} aux[{j}]: got {} fd {fd}", da[j]);
            }
        }
    }

    #[test]
    fn fmm_result_toml_roundtrip_with_nonfinite() {
        let mut rng = Mt64::new(606);
        let y = vec![f64::NEG_INFINITY, 0.5, 1.0, 2.0, 3.0, 1.5, 2.5, 0.8];
        let yu = vec![0.0, 1.0, 1.5, f64::INFINITY, 3.5, 1.5, 3.0, 1.2];
        let x: Vec<Vec<f64>> = (0..y.len()).map(|_| vec![1.0]).collect();
        let r = fit_fmm(
            vec![mk_test_comp(0, FmmComponentKind::Intreg { y_upper: yu }, y, x, vec!["_cons".into()], true)],
            vec![vec![1.0]; 8],
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, Vec::new()),
            vec![true; 8],
            vec![1.0; 8],
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();
        let tv = toml::Value::try_from(&r).expect("toml Value::try_from failed");
        let s = toml::to_string(&tv).expect("toml::to_string failed");
        let back: FmmResult = toml::from_str(&s).expect("toml::from_str failed");
        assert!((back.ll - r.ll).abs() < 1e-12);
        assert!(back.components[0].y[0].is_infinite() && back.components[0].y[0].is_sign_negative());
        if let FmmComponentKind::Intreg { ref y_upper } = back.components[0].kind {
            assert!(y_upper[3].is_infinite() && y_upper[3].is_sign_positive());
        } else {
            panic!("expected Intreg");
        }
        assert!(back.components[0].x_terms.is_empty());
        assert!(back.lcprob_terms.is_empty());
        assert!(back.dataset_col_names.is_empty());
    }

    #[test]
    fn out_of_support_returns_neg_inf_and_zero_weight() {
        let tp = mk_test_comp(0, FmmComponentKind::Tpoisson { ll: vec![0.0] }, vec![0.0], vec![vec![1.0]], vec!["_cons".into()], true);
        assert_eq!(component_logpdf_obs(&tp, 0, &[0.5], &[], -30.0), f64::NEG_INFINITY);

        let tr = mk_test_comp(0, FmmComponentKind::Truncreg { ll: vec![Some(0.0); 2], ul: vec![Some(5.0); 2] }, vec![0.0, 5.0], vec![vec![1.0]; 2], vec!["_cons".into()], true);
        assert_eq!(component_logpdf_obs(&tr, 0, &[2.0], &[1.0], -30.0), f64::NEG_INFINITY);
        assert_eq!(component_logpdf_obs(&tr, 1, &[2.0], &[1.0], -30.0), f64::NEG_INFINITY);

        let br = mk_test_comp(0, FmmComponentKind::Betareg { link: FmmLink::Logit }, vec![0.0, 1.0], vec![vec![1.0]; 2], vec!["_cons".into()], true);
        assert_eq!(component_logpdf_obs(&br, 0, &[0.0], &[1.0], -30.0), f64::NEG_INFINITY);
        assert_eq!(component_logpdf_obs(&br, 1, &[0.0], &[1.0], -30.0), f64::NEG_INFINITY);

        let gb = mk_test_comp(0, FmmComponentKind::Glm { family: FmmGlmFamily::Beta, link: FmmLink::Logit, binom_trials: None, nb_const_disp: false }, vec![0.0, 1.0], vec![vec![1.0]; 2], vec!["_cons".into()], true);
        assert_eq!(component_logpdf_obs(&gb, 0, &[0.0], &[1.0], -30.0), f64::NEG_INFINITY);
        assert_eq!(component_logpdf_obs(&gb, 1, &[0.0], &[1.0], -30.0), f64::NEG_INFINITY);

        // Uncovered y = 0 in (pointmass, value(1)) + (tpoisson, ll(0)) must give obs_ll = -Inf, not -1e12
        let comps = vec![
            mk_test_comp(0, FmmComponentKind::Pointmass { value: 1 }, vec![0.0], vec![vec![]], vec![], false),
            mk_test_comp(1, FmmComponentKind::Tpoisson { ll: vec![0.0] }, vec![0.0], vec![vec![1.0]], vec!["_cons".into()], true),
        ];
        let opts = mk_test_opts(LcInvariant::default(), VceMode::Oim, Vec::new());
        let zmat = vec![vec![1.0]];
        let znames = vec!["_cons".to_string()];
        let w = vec![1.0];
        let (params, map, cxs, izs, lzs, _) =
            build_params_and_map(&comps, &zmat, &znames, true, false, &opts, &w).unwrap();
        let (_, obs_ll, _, _) = eval_marginal_ll(&vec![0.0; map.p_free], &comps, &params, &map, 0, &cxs, &izs, &lzs, &w);
        assert!(obs_ll[0].is_infinite() && obs_ll[0].is_sign_negative(), "expected -Inf, got {}", obs_ll[0]);
    }

    #[test]
    fn scores_and_gradient_under_lcinvariant_are_unconstrained_partials() {
        let mut rng = Mt64::new(808);
        let n = 120usize;
        let mut y = Vec::with_capacity(n);
        let mut x = Vec::with_capacity(n);
        for i in 0..n {
            let x1 = test_norm_draw(&mut rng);
            let mu = if i < n / 2 { -3.0 + 0.3 * x1 } else { 3.0 + 1.8 * x1 };
            y.push(mu + 0.5 * test_norm_draw(&mut rng));
            x.push(vec![x1, 1.0]);
        }
        let r = fit_fmm(
            vec![
                mk_test_comp(0, FmmComponentKind::Regress, y.clone(), x.clone(), vec!["x1".into(), "_cons".into()], true),
                mk_test_comp(1, FmmComponentKind::Regress, y, x.clone(), vec!["x1".into(), "_cons".into()], true),
            ],
            vec![vec![1.0]; n],
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant { coef: true, ..LcInvariant::default() }, VceMode::Oim, Vec::new()),
            vec![true; n],
            vec![1.0; n],
            None,
            None,
            None,
            None,
            false,
            &mut rng,
            true,
        )
        .unwrap();

        // Class 1 slope = index 1, Class 2 slope = index 4 (both tied at MLE)
        assert!((r.b[1] - r.b[4]).abs() < 1e-10, "slopes must be tied");
        // Sum of unconstrained obs_scores equals posted gradient
        for j in 0..r.b.len() {
            let s: f64 = r.obs_scores.iter().map(|row| row[j]).sum();
            assert!((s - r.gradient[j]).abs() < 1e-6 * (1.0 + r.gradient[j].abs()), "j={j}: {s} vs {}", r.gradient[j]);
        }
        // Individual observation scores for tied slope MUST differ by posterior class responsibility
        let max_diff = r
            .obs_scores
            .iter()
            .map(|row| (row[1] - row[4]).abs())
            .fold(0.0_f64, f64::max);
        assert!(max_diff > 0.1, "expected distinct per-class slope scores, got max_diff={max_diff}");
        // Sum of class-1 and class-2 slope gradients vanishes at the constrained MLE (up to optimizer nrtol)
        assert!((r.gradient[1] + r.gradient[4]).abs() < 1e-3 * (1.0 + r.gradient[1].abs()), "sum of tied gradients should be ~0: {} + {}", r.gradient[1], r.gradient[4]);
        // Individually, gradient[1] is nonzero and matches direct posted-space FD wrt theta[1]
        let eval_posted = |theta: &[f64]| -> f64 {
            let p1 = invlogit(-theta[0]);
            let p2 = 1.0 - p1;
            let mut tot = 0.0;
            for i in 0..n {
                let lf1 = component_logpdf_obs(&r.components[0], i, &[theta[1] * x[i][0] + theta[2]], &[theta[3]], -40.0);
                let lf2 = component_logpdf_obs(&r.components[1], i, &[theta[4] * x[i][0] + theta[5]], &[theta[6]], -40.0);
                tot += log_sum_exp(&[p1.ln() + lf1, p2.ln() + lf2]);
            }
            tot
        };
        let h = 1e-6;
        let mut tp = r.b.clone();
        let mut tm = r.b.clone();
        tp[1] += h;
        tm[1] -= h;
        let fd1 = (eval_posted(&tp) - eval_posted(&tm)) / (2.0 * h);
        assert!(fd1.abs() > 1.0, "expected substantial unconstrained partial at constrained MLE, got {fd1}");
        assert!((r.gradient[1] - fd1).abs() < 1e-3 * (1.0 + fd1.abs()), "grad[1]={} fd={fd1}", r.gradient[1]);
    }

    #[test]
    fn svy_subpop_retains_empty_psus_in_strata_df_and_variance() {
        let mut rng = Mt64::new(909);
        let n = 40usize;
        let mut y = Vec::with_capacity(n);
        let mut x = Vec::with_capacity(n);
        let mut psu_ids = Vec::with_capacity(n);
        let mut strata_ids = Vec::with_capacity(n);
        for i in 0..n {
            let x1 = test_norm_draw(&mut rng);
            y.push(1.5 + 0.8 * x1 + 0.4 * test_norm_draw(&mut rng));
            x.push(vec![x1, 1.0]);
            // Only 2 active PSUs per stratum (s1: p1/p2, s2: p5/p6)
            if i < n / 2 {
                strata_ids.push("1".to_string());
                psu_ids.push(if i < n / 4 { "1".to_string() } else { "2".to_string() });
            } else {
                strata_ids.push("2".to_string());
                psu_ids.push(if i < 3 * n / 4 { "5".to_string() } else { "6".to_string() });
            }
        }
        let base_res = fit_fmm(
            vec![mk_test_comp(
                0,
                FmmComponentKind::Regress,
                y,
                x,
                vec!["x1".into(), "_cons".into()],
                true,
            )],
            vec![vec![1.0]; n],
            vec!["_cons".into()],
            true,
            false,
            mk_test_opts(LcInvariant::default(), VceMode::Oim, Vec::new()),
            vec![true; n],
            vec![1.0; n],
            None,
            None,
            None,
            None,
            true,
            &mut rng,
            true,
        )
        .unwrap();

        let mut res_dropped = base_res.clone();
        apply_svy_vce(&mut res_dropped, &psu_ids, &strata_ids, &[]);
        assert_eq!(res_dropped.svy_n_strata, Some(2));
        assert_eq!(res_dropped.svy_n_psu, Some(4));
        assert_eq!(res_dropped.svy_df_r, Some(2));

        // Add 2 empty-subpop PSUs to each stratum (total 8 PSUs, 2 strata, df_r = 6)
        let design_psus = vec![
            ("1".to_string(), "1".to_string()),
            ("1".to_string(), "2".to_string()),
            ("1".to_string(), "3".to_string()),
            ("1".to_string(), "4".to_string()),
            ("2".to_string(), "5".to_string()),
            ("2".to_string(), "6".to_string()),
            ("2".to_string(), "7".to_string()),
            ("2".to_string(), "8".to_string()),
        ];
        let mut res_full = base_res.clone();
        apply_svy_vce(&mut res_full, &psu_ids, &strata_ids, &design_psus);
        assert_eq!(res_full.svy_n_strata, Some(2));
        assert_eq!(res_full.svy_n_psu, Some(8));
        assert_eq!(res_full.svy_df_r, Some(6));

        // Verify exact closed-form Taylor meat with zero-score empty PSUs
        let pf = res_full.param_map.p_free;
        let mut g_map: HashMap<(&str, &str), Vec<f64>> = HashMap::new();
        for (s, p) in &design_psus {
            g_map.insert((s.as_str(), p.as_str()), vec![0.0; pf]);
        }
        for i in 0..n {
            let entry = g_map
                .get_mut(&(strata_ids[i].as_str(), psu_ids[i].as_str()))
                .unwrap();
            for a in 0..pf {
                entry[a] += res_full.weights[i] * res_full.obs_scores_free[i][a];
            }
        }
        let mut meat = vec![vec![0.0; pf]; pf];
        for s in ["1", "2"] {
            let ps: Vec<&Vec<f64>> = g_map
                .iter()
                .filter(|((st, _), _)| *st == s)
                .map(|(_, v)| v)
                .collect();
            let mh = ps.len() as f64;
            let mut mean = vec![0.0; pf];
            for g in &ps {
                for a in 0..pf {
                    mean[a] += g[a] / mh;
                }
            }
            let fac = mh / (mh - 1.0);
            for g in &ps {
                for a in 0..pf {
                    for b in 0..pf {
                        meat[a][b] += fac * (g[a] - mean[a]) * (g[b] - mean[b]);
                    }
                }
            }
        }
        let expected_v_free = mat_mul(&mat_mul(&res_full.a_inv_free, &meat), &res_full.a_inv_free);
        let mut max_err = 0.0_f64;
        for a in 0..pf {
            for b in 0..pf {
                max_err = max_err.max((res_full.v_free[a][b] - expected_v_free[a][b]).abs());
            }
        }
        assert!(max_err < 1e-12, "max v_free error = {max_err}");
        // Retaining empty PSUs must change the variance vs dropping them
        let diff_diag = (res_full.vcov[0][0] - res_dropped.vcov[0][0]).abs();
        assert!(diff_diag > 1e-8, "expected empty PSUs to affect variance, got diff={diff_diag}");
    }
}
