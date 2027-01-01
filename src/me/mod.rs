//! Stata 19 Multilevel Mixed-Effects (`[ME]`) engine.
#![allow(
    clippy::needless_range_loop,
    clippy::too_many_arguments,
    clippy::type_complexity
)]
//!
//! Covers:
//! - Linear mixed-effects models: `mixed` / `xtmixed` (ML & REML, arbitrary nesting,
//!   crossed effects, RE & residual covariance structures including StataNow spatial
//!   residual covariance, small-sample DF methods including Kenward-Roger & Satterthwaite)
//! - Generalized linear mixed-effects models: `meglm`, `melogit`, `meprobit`, `mecloglog`,
//!   `meologit`, `meoprobit`, `mepoisson`, `menbreg`
//! - Censored, interval, and parametric survival mixed-effects models: `metobit`,
//!   `meintreg`, `mestreg`
//! - Nonlinear mixed-effects models: `menl`
//! - Postestimation: `estat df`, `estat group`, `estat icc`, `estat recovariance`,
//!   `estat sd`, `estat wcorrelation`, `predict`, `margins`, `contrast`, `pwcompare`,
//!   `test`, `testnl`, `lincom`, `nlcom`, `lrtest`, `svy:`.

pub mod display;
pub mod estat;
pub mod glmm;
pub mod menl;
pub mod mixed;
pub mod parser;

use std::collections::HashMap;

use crate::dataset::Cell;
use crate::matrix::StataMatrix as Matrix;
use crate::regression::DesignTerm;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MeCommand {
    Mixed,
    Meglm,
    Melogit,
    Meprobit,
    Mecloglog,
    Meologit,
    Meoprobit,
    Mepoisson,
    Menbreg,
    Metobit,
    Meintreg,
    Mestreg,
    Menl,
}

impl MeCommand {
    pub fn as_str(self) -> &'static str {
        match self {
            MeCommand::Mixed => "mixed",
            MeCommand::Meglm => "meglm",
            MeCommand::Melogit => "melogit",
            MeCommand::Meprobit => "meprobit",
            MeCommand::Mecloglog => "mecloglog",
            MeCommand::Meologit => "meologit",
            MeCommand::Meoprobit => "meoprobit",
            MeCommand::Mepoisson => "mepoisson",
            MeCommand::Menbreg => "menbreg",
            MeCommand::Metobit => "metobit",
            MeCommand::Meintreg => "meintreg",
            MeCommand::Mestreg => "mestreg",
            MeCommand::Menl => "menl",
        }
    }

    pub fn e_cmd(self) -> &'static str {
        match self {
            MeCommand::Mixed => "mixed",
            MeCommand::Mestreg => "gsem",
            MeCommand::Menl => "menl",
            _ => "meglm",
        }
    }

    pub fn e_cmd2(self) -> Option<&'static str> {
        match self {
            MeCommand::Mixed | MeCommand::Meglm | MeCommand::Menl => None,
            other => Some(other.as_str()),
        }
    }

    pub fn is_glmm_family(self) -> bool {
        !matches!(self, MeCommand::Mixed | MeCommand::Menl)
    }

    pub fn is_ordinal(self) -> bool {
        matches!(self, MeCommand::Meologit | MeCommand::Meoprobit)
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum ReCovType {
    Independent,
    Exchangeable,
    Identity,
    Unstructured,
    Fixed(String),
    Pattern(String),
}

impl ReCovType {
    pub fn label(&self) -> &'static str {
        match self {
            ReCovType::Independent => "Independent",
            ReCovType::Exchangeable => "Exchangeable",
            ReCovType::Identity => "Identity",
            ReCovType::Unstructured => "Unstructured",
            ReCovType::Fixed(_) => "Fixed",
            ReCovType::Pattern(_) => "Pattern",
        }
    }

}

#[allow(dead_code)]
#[derive(Debug, Clone, PartialEq)]
pub enum SpatialMetric {
    Euclidean,
    EuclideanSquared,
    L1,
    L2,
    L2Squared,
    GreatCircle,
    Maximum,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ResidualCovType {
    Independent,
    Exchangeable,
    Ar(usize),
    Ma(usize),
    Unstructured,
    Banded(Option<usize>),
    Toeplitz(Option<usize>),
    Exponential,
    /// StataNow spatial residual covariance structures
    SpExponential,
    SpPower,
    SpGaussian,
    SpSpherical,
}

impl ResidualCovType {
    pub fn is_spatial(&self) -> bool {
        matches!(
            self,
            ResidualCovType::SpExponential
                | ResidualCovType::SpPower
                | ResidualCovType::SpGaussian
                | ResidualCovType::SpSpherical
        )
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct ResidualCovSpec {
    pub cov_type: ResidualCovType,
    pub t_var: Option<String>,
    pub by_var: Option<String>,
    pub coordinates: Vec<String>,
    pub nugget: bool,
    pub metric: SpatialMetric,
    pub init_range: Option<f64>,
    pub init_nugget: Option<f64>,
    pub phi0: Option<f64>,
    pub distptile0: Option<f64>,
    pub nugget0: Option<f64>,
}

impl Default for ResidualCovSpec {
    fn default() -> Self {
        Self {
            cov_type: ResidualCovType::Independent,
            t_var: None,
            by_var: None,
            coordinates: Vec::new(),
            nugget: false,
            metric: SpatialMetric::Euclidean,
            init_range: None,
            init_nugget: None,
            phi0: None,
            distptile0: None,
            nugget0: None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DfMethod {
    Residual,
    Repeated,
    Anova,
    Satterthwaite,
    Kroger,
}

impl DfMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            DfMethod::Residual => "residual",
            DfMethod::Repeated => "repeated",
            DfMethod::Anova => "anova",
            DfMethod::Satterthwaite => "satterthwaite",
            DfMethod::Kroger => "kroger",
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            DfMethod::Residual => "Residual",
            DfMethod::Repeated => "Repeated",
            DfMethod::Anova => "ANOVA",
            DfMethod::Satterthwaite => "Satterthwaite",
            DfMethod::Kroger => "Kenward-Roger",
        }
    }

    pub fn from_name(s: &str) -> Option<Self> {
        let low = s.trim().to_ascii_lowercase();
        if "residual".starts_with(&low) && low.len() >= 3 {
            Some(DfMethod::Residual)
        } else if "repeated".starts_with(&low) && low.len() >= 3 {
            Some(DfMethod::Repeated)
        } else if "anova".starts_with(&low) && low.len() >= 3 {
            Some(DfMethod::Anova)
        } else if "satterthwaite".starts_with(&low) && low.len() >= 3 {
            Some(DfMethod::Satterthwaite)
        } else if "kroger".starts_with(&low) && low.len() >= 2
            || low == "kenward-roger"
            || low == "kenwardroger"
        {
            Some(DfMethod::Kroger)
        } else {
            None
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeFamily {
    Gaussian,
    Bernoulli,
    Binomial,
    Gamma,
    NbinomialMean,
    NbinomialConstant,
    Ordinal,
    Poisson,
    Tobit,
    Intreg,
    Survival,
}

impl MeFamily {
    pub fn label(self) -> &'static str {
        match self {
            MeFamily::Gaussian => "Gaussian",
            MeFamily::Bernoulli => "Bernoulli",
            MeFamily::Binomial => "Binomial",
            MeFamily::Gamma => "Gamma",
            MeFamily::NbinomialMean => "Negative binomial",
            MeFamily::NbinomialConstant => "Negative binomial",
            MeFamily::Ordinal => "Ordinal",
            MeFamily::Poisson => "Poisson",
            MeFamily::Tobit => "Tobit",
            MeFamily::Intreg => "Interval",
            MeFamily::Survival => "Survival",
        }
    }

    pub fn lower(self) -> &'static str {
        match self {
            MeFamily::Gaussian => "gaussian",
            MeFamily::Bernoulli => "bernoulli",
            MeFamily::Binomial => "binomial",
            MeFamily::Gamma => "gamma",
            MeFamily::NbinomialMean | MeFamily::NbinomialConstant => "nbinomial",
            MeFamily::Ordinal => "ordinal",
            MeFamily::Poisson => "poisson",
            MeFamily::Tobit => "tobit",
            MeFamily::Intreg => "intreg",
            MeFamily::Survival => "survival",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeLink {
    Identity,
    Log,
    Logit,
    Probit,
    Cloglog,
}

impl MeLink {
    pub fn label(self) -> &'static str {
        match self {
            MeLink::Identity => "Identity",
            MeLink::Log => "Log",
            MeLink::Logit => "Logit",
            MeLink::Probit => "Probit",
            MeLink::Cloglog => "Cloglog",
        }
    }

    pub fn lower(self) -> &'static str {
        match self {
            MeLink::Identity => "identity",
            MeLink::Log => "log",
            MeLink::Logit => "logit",
            MeLink::Probit => "probit",
            MeLink::Cloglog => "cloglog",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeSurvDist {
    Exponential,
    Weibull,
    Lognormal,
    Loglogistic,
    Gamma,
}

impl MeSurvDist {
    pub fn label(self) -> &'static str {
        match self {
            MeSurvDist::Exponential => "Exponential",
            MeSurvDist::Weibull => "Weibull",
            MeSurvDist::Lognormal => "Lognormal",
            MeSurvDist::Loglogistic => "Loglogistic",
            MeSurvDist::Gamma => "gamma",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IntMethod {
    Mvaghermite,
    Mcaghermite,
    Pcaghermite,
    Ghermite,
    Laplace,
    Pclaplace,
}

impl IntMethod {
    pub fn as_str(self) -> &'static str {
        match self {
            IntMethod::Mvaghermite => "mvaghermite",
            IntMethod::Mcaghermite => "mcaghermite",
            IntMethod::Pcaghermite => "pcaghermite",
            IntMethod::Ghermite => "ghermite",
            IntMethod::Laplace => "laplace",
            IntMethod::Pclaplace => "pclaplace",
        }
    }

    pub fn is_laplace(self) -> bool {
        matches!(self, IntMethod::Laplace | IntMethod::Pclaplace)
    }

    pub fn from_name(s: &str) -> Option<Self> {
        let low = s.trim().to_ascii_lowercase();
        match low.as_str() {
            "mvaghermite" | "mvagh" | "mva" => Some(IntMethod::Mvaghermite),
            "mcaghermite" | "mcagh" | "mca" => Some(IntMethod::Mcaghermite),
            "pcaghermite" | "pcagh" | "pca" => Some(IntMethod::Pcaghermite),
            "ghermite" | "gh" | "gherm" => Some(IntMethod::Ghermite),
            "laplace" | "lap" => Some(IntMethod::Laplace),
            "pclaplace" | "pclap" => Some(IntMethod::Pclaplace),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PwScale {
    Size,
    Effective,
    Gk,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MeVce {
    Oim,
    #[allow(dead_code)]
    Opg,
    Robust,
    Cluster,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct ReLevelSpec {
    pub level_var: String,
    pub is_all: bool,
    pub r_var: Option<String>,
    pub re_vars: Vec<String>,
    pub noconstant: bool,
    pub cov_type: ReCovType,
    pub fweight: Option<String>,
    pub iweight: Option<String>,
    pub pweight: Option<String>,
    pub collinear: bool,
}

#[derive(Debug, Clone)]
pub struct MeGroupSummary {
    pub name: String,
    pub n_groups: usize,
    pub min: usize,
    pub avg: f64,
    pub max: usize,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct ReCovResult {
    /// Display path label (e.g., `id`, `region`, `region>state`, `_all>sid`)
    pub label: String,
    /// Raw grouping variable name (e.g., `id`, `state`, `_all`)
    pub level_var: String,
    pub r_var: Option<String>,
    pub cov_type: ReCovType,
    /// Term labels (e.g., `["week", "_cons"]` or `["_cons"]`)
    pub term_names: Vec<String>,
    /// Estimated covariance matrix `q x q`
    pub cov_mat: Vec<Vec<f64>>,
    /// Standard errors / CIs on variance-covariance parameters (displayed order)
    pub param_labels: Vec<String>,
    pub param_ests: Vec<f64>,
    pub param_ses: Vec<f64>,
    pub param_ci_lo: Vec<f64>,
    pub param_ci_hi: Vec<f64>,
    /// Indices into `MeFittedModel::b` (estimation metric, e.g., lnsig / atr)
    pub b_indices: Vec<usize>,
    /// True if this block is the scalar random effect generated by `R.var`
    pub is_r_factor: bool,
    /// Level index within `e(ivars)` unique nesting hierarchy (0 = topmost)
    pub hierarchy_idx: usize,
    /// Does this level include a random intercept `_cons`?
    pub has_intercept: bool,
}

#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct MeResidualResult {
    pub spec: ResidualCovSpec,
    pub by_labels: Vec<String>,
    /// Parameter labels (e.g. `var(Residual)`, `ar1`, `phi`, etc.)
    pub param_labels: Vec<String>,
    pub param_ests: Vec<f64>,
    pub param_ses: Vec<f64>,
    pub param_ci_lo: Vec<f64>,
    pub param_ci_hi: Vec<f64>,
    /// Scalar residual variance(s) (by-group indexed when `by()` is specified)
    pub sigma2: Vec<f64>,
    /// Residual correlation / spatial parameters
    pub corr_params: Vec<f64>,
    /// Full residual covariance matrix when `unstructured`/`banded`/`toeplitz`
    pub full_cov: Option<Vec<Vec<f64>>>,
    /// Time values / levels corresponding to `full_cov`
    pub t_levels: Vec<f64>,
    /// Per-level estimation-metric indices into `b`
    pub b_indices: Vec<usize>,
}

/// Fitted state for any `[ME]` model. Stored in `Interpreter::last_me` and `StoredEstimate::me`.
#[allow(dead_code)]
#[derive(Debug, Clone)]
pub struct MeFittedModel {
    pub cmd: MeCommand,
    pub title: String,
    pub cmdline: String,
    pub depvars: Vec<String>,
    pub depvar_cols: Vec<usize>,
    pub family: MeFamily,
    pub link: MeLink,
    pub surv_dist: Option<MeSurvDist>,
    pub surv_aft: bool,
    pub reml: bool,
    pub noconstant: bool,
    pub has_intercept: bool,
    pub offset_var: Option<String>,
    pub offset_col: Option<usize>,
    pub offset_is_log: bool,
    pub binomial_var: Option<String>,
    pub binomial_const: Option<f64>,
    pub categories: Vec<f64>,
    pub n_cuts: usize,
    pub ll_limit: Option<String>,
    pub ul_limit: Option<String>,
    pub ll_const: Option<f64>,
    pub ul_const: Option<f64>,
    pub n_unc: usize,
    pub n_lc: usize,
    pub n_rc: usize,
    pub n_int: usize,
    pub n_obs: usize,
    pub sample_mask: Vec<bool>,
    pub sample_rows: Vec<usize>,
    pub x_term_names: Vec<String>,
    pub x_terms: Vec<DesignTerm>,
    /// Indices of omitted fixed-effect columns (e.g., empty/collinear)
    pub x_omitted: Vec<bool>,
    pub x_omitted_reasons: Vec<Option<String>>,
    /// Fixed-effect parameter values aligned with `x_term_names` (plus `_cons` if `has_intercept`)
    pub beta: Vec<f64>,
    /// Fixed-effect names (including `_cons` if `has_intercept`)
    pub fe_names: Vec<String>,
    pub k_f: usize,
    pub k_aux: usize,
    pub k_r: usize,
    pub k_rs: usize,
    pub k_rc: usize,
    /// Full parameter vector in estimation metric (`b`)
    pub b: Vec<f64>,
    pub b_eqs: Vec<String>,
    pub b_names: Vec<String>,
    /// Variance-covariance matrix in estimation metric (`V`)
    pub vcov: Vec<Vec<f64>>,
    pub vcov_modelbased: Vec<Vec<f64>>,
    /// Hierarchy of unique nesting level variable names (topmost first, e.g., `["region", "state"]`)
    pub ivars: Vec<String>,
    pub ivar_cols: Vec<Option<usize>>,
    /// Group summaries for each nesting level
    pub groups: Vec<MeGroupSummary>,
    /// Per-row group IDs for each level in `ivars` (length `n_obs`, aligned with `sample_rows`)
    pub row_group_ids: Vec<Vec<usize>>,
    /// Raw group key display strings per level
    pub group_keys: Vec<Vec<String>>,
    /// Original RE equation specs (in order specified)
    pub re_specs: Vec<ReLevelSpec>,
    /// Expanded RE design terms per equation
    pub re_term_names: Vec<Vec<String>>,
    pub re_terms: Vec<Vec<DesignTerm>>,
    /// Estimated RE covariance blocks (one per RE equation)
    pub re_covs: Vec<ReCovResult>,
    /// Residual covariance result (for `mixed`, `menl`, `meglm gaussian`, `metobit`, `meintreg`)
    pub resid: Option<MeResidualResult>,
    /// Ancillary parameters (e.g., `/lnalpha`, `/ln_p`, `/logs`, `/cut1..K`)
    pub aux_names: Vec<String>,
    pub aux_vals: Vec<f64>,
    pub aux_ses: Vec<f64>,
    pub aux_b_indices: Vec<usize>,
    /// Integration settings
    pub int_method: IntMethod,
    pub int_points: usize,
    pub is_crossed: bool,
    /// Estimation statistics
    pub ll: f64,
    pub ll_0: Option<f64>,
    pub ll_c: Option<f64>,
    pub chi2: Option<f64>,
    pub df_m: f64,
    pub p_model: Option<f64>,
    pub chi2_c: Option<f64>,
    pub df_c: usize,
    pub p_c: Option<f64>,
    pub lr_is_chibar: bool,
    pub c_model_label: String,
    pub converged: bool,
    pub iterations: usize,
    pub vce: MeVce,
    pub clustvar: Option<String>,
    pub n_clust: Option<usize>,
    pub level: f64,
    /// Weight metadata
    pub wtype: Option<String>,
    pub wexp: Option<String>,
    pub higher_weights: Vec<(String, String)>,
    /// Small-sample DF state (for `mixed`)
    pub df_method: Option<DfMethod>,
    pub df_use_oim: bool,
    pub df_vec: Option<Vec<f64>>,
    pub df_min: Option<f64>,
    pub df_avg: Option<f64>,
    pub df_max: Option<f64>,
    pub f_stat: Option<f64>,
    pub ddf_m: Option<f64>,
    pub v_kr: Option<Vec<Vec<f64>>>,
    pub dftable: Option<String>,
    /// Cached BLUPs / EB modes & means (populated on demand or at fit)
    /// Indexed by `[re_eq_idx][group_idx][term_idx]`
    pub eb_means: Option<Vec<Vec<Vec<f64>>>>,
    pub eb_means_ses: Option<Vec<Vec<Vec<f64>>>>,
    pub eb_modes: Option<Vec<Vec<Vec<f64>>>>,
    pub eb_modes_ses: Option<Vec<Vec<Vec<f64>>>>,
    /// For `mixed`: cached per-level `g_idx` mapping for each row in `sample_rows`
    pub re_eq_group_ids: Vec<Vec<usize>>,
    pub re_eq_group_keys: Vec<Vec<String>>,
    /// Display flags
    pub show_eform: bool,
    pub eform_label: Option<String>,
    pub show_variance: bool,
    pub nofvlabel: bool,
    pub nogroup: bool,
    pub noheader: bool,
    pub notable: bool,
    pub nofetable: bool,
    pub noretable: bool,
    pub coeflegend: bool,
    pub noci: bool,
    pub nopvalues: bool,
    pub estmetric: bool,
    pub small_display: bool,
    pub is_svy: bool,
    /// Stored `e()` / `r()` extras
    pub extra_e: HashMap<String, Cell>,
    /// Exact parameter matrices for `estat sd` (variance/SD & correlation)
    pub sd_cov_params: Vec<(String, f64)>,
    /// Optional fitted `menl` nonlinear state
    pub menl_state: Option<menl::MenlState>,
    /// Cached per-group data for `mixed` exact residual/BLUP/DF recalculation
    pub mixed_cache: Option<mixed::MixedCache>,
    /// Cached `glmm` fitted data for fast EB prediction & marginalization
    pub glmm_cache: Option<glmm::GlmmCache>,
}

impl MeFittedModel {
    pub fn b_matrix(&self) -> Matrix {
        Matrix::from_vec_row(self.b.clone(), self.b_eqs.clone(), self.b_names.clone())
    }

    pub fn v_matrix(&self) -> Matrix {
        let mut full_names = Vec::with_capacity(self.b.len());
        for (eq, nm) in self.b_eqs.iter().zip(self.b_names.iter()) {
            if eq.is_empty() {
                full_names.push(nm.clone());
            } else {
                full_names.push(format!("{eq}:{nm}"));
            }
        }
        Matrix {
            rows: self.vcov.len(),
            cols: self.vcov.len(),
            data: self.vcov.iter().flat_map(|r| r.iter().copied()).collect(),
            row_names: full_names.clone(),
            col_names: full_names,
            row_eqs: self.b_eqs.clone(),
            col_eqs: self.b_eqs.clone(),
        }
    }

    pub fn populate_e_results(
        &self,
        e_results: &mut HashMap<String, Cell>,
        e_matrices: &mut HashMap<String, Matrix>,
    ) {
        e_results.clear();
        e_matrices.clear();
        e_results.insert("N".to_string(), Cell::Number(self.n_obs as f64));
        e_results.insert("k".to_string(), Cell::Number(self.b.len() as f64));
        e_results.insert("k_dv".to_string(), Cell::Number(self.depvars.len().max(1) as f64));
        e_results.insert("k_f".to_string(), Cell::Number(self.k_f as f64));
        e_results.insert("k_r".to_string(), Cell::Number(self.k_r as f64));
        e_results.insert("k_rs".to_string(), Cell::Number(self.k_rs as f64));
        e_results.insert("k_rc".to_string(), Cell::Number(self.k_rc as f64));
        e_results.insert("k_aux".to_string(), Cell::Number(self.k_aux as f64));
        e_results.insert("df_m".to_string(), Cell::Number(self.df_m));
        e_results.insert("ll".to_string(), Cell::Number(self.ll));
        if let Some(ll0) = self.ll_0 {
            e_results.insert("ll_0".to_string(), Cell::Number(ll0));
        }
        if let Some(llc) = self.ll_c {
            e_results.insert("ll_c".to_string(), Cell::Number(llc));
        }
        if let Some(c2) = self.chi2 {
            e_results.insert("chi2".to_string(), Cell::Number(c2));
        }
        if let Some(p) = self.p_model {
            e_results.insert("p".to_string(), Cell::Number(p));
        }
        if let Some(c2c) = self.chi2_c {
            e_results.insert("chi2_c".to_string(), Cell::Number(c2c));
            e_results.insert("df_c".to_string(), Cell::Number(self.df_c as f64));
        }
        if let Some(pc) = self.p_c {
            e_results.insert("p_c".to_string(), Cell::Number(pc));
        }
        e_results.insert(
            "converged".to_string(),
            Cell::Number(if self.converged { 1.0 } else { 0.0 }),
        );
        e_results.insert("ic".to_string(), Cell::Number(self.iterations as f64));
        e_results.insert("rc".to_string(), Cell::Number(0.0));
        let rank = self.b.iter().enumerate().filter(|(i, _)| {
            self.vcov.get(*i).and_then(|r| r.get(*i)).copied().unwrap_or(0.0) > 0.0
        }).count();
        e_results.insert("rank".to_string(), Cell::Number(rank as f64));

        // Backwards-compatible scalars used by existing tests
        if !self.groups.is_empty() {
            e_results.insert(
                "N_g".to_string(),
                Cell::Number(self.groups[0].n_groups as f64),
            );
            e_results.insert(
                "N_clust".to_string(),
                Cell::Number(self.n_clust.unwrap_or(self.groups[0].n_groups) as f64),
            );
        }
        if let Some(first_re) = self.re_covs.last() {
            if let Some(vc) = first_re.cov_mat.last().and_then(|r| r.last()).copied() {
                e_results.insert("var_cons".to_string(), Cell::Number(vc));
                e_results.insert("var_u".to_string(), Cell::Number(vc));
            }
            if let Some(se) = first_re.param_ses.first().copied() {
                e_results.insert("se_var_u".to_string(), Cell::Number(se));
            }
        }
        if let Some(ref res) = self.resid {
            if let Some(&vr) = res.sigma2.first() {
                e_results.insert("var_res".to_string(), Cell::Number(vr));
            }
        }
        if self.cmd == MeCommand::Metobit || self.cmd == MeCommand::Meintreg {
            e_results.insert("N_unc".to_string(), Cell::Number(self.n_unc as f64));
            e_results.insert("N_lc".to_string(), Cell::Number(self.n_lc as f64));
            e_results.insert("N_rc".to_string(), Cell::Number(self.n_rc as f64));
            if self.cmd == MeCommand::Meintreg {
                e_results.insert("N_int".to_string(), Cell::Number(self.n_int as f64));
            }
        }
        if self.cmd.is_ordinal() || self.family == MeFamily::Ordinal {
            e_results.insert("k_cat".to_string(), Cell::Number(self.categories.len() as f64));
        }

        // Macros
        e_results.insert("cmd".to_string(), Cell::String(self.cmd.e_cmd().to_string()));
        if let Some(c2) = self.cmd.e_cmd2() {
            e_results.insert("cmd2".to_string(), Cell::String(c2.to_string()));
        }
        e_results.insert("cmdline".to_string(), Cell::String(self.cmdline.clone()));
        e_results.insert("depvar".to_string(), Cell::String(self.depvars.join(" ")));
        e_results.insert("title".to_string(), Cell::String(self.title.clone()));
        e_results.insert("ivars".to_string(), Cell::String(self.ivars.join(" ")));
        e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
        e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        let vce_str = match self.vce {
            MeVce::Oim => "oim",
            MeVce::Opg => "opg",
            MeVce::Robust => "robust",
            MeVce::Cluster => "cluster",
        };
        e_results.insert("vce".to_string(), Cell::String(vce_str.to_string()));
        if self.vce == MeVce::Robust || self.vce == MeVce::Cluster {
            e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        }
        if let Some(ref cv) = self.clustvar {
            e_results.insert("clustvar".to_string(), Cell::String(cv.clone()));
        }
        if self.cmd == MeCommand::Mixed {
            e_results.insert(
                "method".to_string(),
                Cell::String(if self.reml { "REML" } else { "ML" }.to_string()),
            );
            e_results.insert("opt".to_string(), Cell::String("ml".to_string()));
        } else if self.cmd == MeCommand::Menl {
            e_results.insert(
                "method".to_string(),
                Cell::String(if self.reml { "REML" } else { "ML" }.to_string()),
            );
        } else {
            e_results.insert("family".to_string(), Cell::String(self.family.lower().to_string()));
            e_results.insert("link".to_string(), Cell::String(self.link.lower().to_string()));
            e_results.insert("intmethod".to_string(), Cell::String(self.int_method.as_str().to_string()));
            if !self.int_method.is_laplace() {
                e_results.insert("n_quad".to_string(), Cell::String(self.int_points.to_string()));
            }
            if let Some(dist) = self.surv_dist {
                e_results.insert("distribution".to_string(), Cell::String(dist.label().to_ascii_lowercase()));
                e_results.insert(
                    "frm2".to_string(),
                    Cell::String(if self.surv_aft { "time" } else { "hazard" }.to_string()),
                );
            }
        }
        if let Some(ref off) = self.offset_var {
            let s = if self.offset_is_log {
                format!("ln({off})")
            } else {
                off.clone()
            };
            e_results.insert("offset".to_string(), Cell::String(s));
        }
        if let Some(ref wt) = self.wtype {
            e_results.insert("wtype".to_string(), Cell::String(wt.clone()));
        }
        if let Some(ref we) = self.wexp {
            e_results.insert("wexp".to_string(), Cell::String(we.clone()));
        }
        if let Some(dm) = self.df_method {
            e_results.insert("dfmethod".to_string(), Cell::String(dm.as_str().to_string()));
            e_results.insert("dftitle".to_string(), Cell::String(dm.title().to_string()));
            if let Some(v) = self.df_min {
                e_results.insert("df_min".to_string(), Cell::Number(v));
            }
            if let Some(v) = self.df_avg {
                e_results.insert("df_avg".to_string(), Cell::Number(v));
            }
            if let Some(v) = self.df_max {
                e_results.insert("df_max".to_string(), Cell::Number(v));
            }
            if let Some(v) = self.f_stat {
                e_results.insert("F".to_string(), Cell::Number(v));
            }
            if let Some(v) = self.ddf_m {
                e_results.insert("ddf_m".to_string(), Cell::Number(v));
            }
        }

        // Matrices
        let ng = self.groups.len();
        if ng > 0 {
            let cnames: Vec<String> = self.groups.iter().map(|g| g.name.clone()).collect();
            e_matrices.insert(
                "N_g".to_string(),
                Matrix::from_vec_row(
                    self.groups.iter().map(|g| g.n_groups as f64).collect(),
                    vec![String::new(); ng],
                    cnames.clone(),
                ),
            );
            e_matrices.insert(
                "g_min".to_string(),
                Matrix::from_vec_row(
                    self.groups.iter().map(|g| g.min as f64).collect(),
                    vec![String::new(); ng],
                    cnames.clone(),
                ),
            );
            e_matrices.insert(
                "g_avg".to_string(),
                Matrix::from_vec_row(
                    self.groups.iter().map(|g| g.avg).collect(),
                    vec![String::new(); ng],
                    cnames.clone(),
                ),
            );
            e_matrices.insert(
                "g_max".to_string(),
                Matrix::from_vec_row(
                    self.groups.iter().map(|g| g.max as f64).collect(),
                    vec![String::new(); ng],
                    cnames,
                ),
            );
        }
        e_matrices.insert("b".to_string(), self.b_matrix());
        e_matrices.insert("V".to_string(), self.v_matrix());
        let mut vm = self.v_matrix();
        vm.data = self
            .vcov_modelbased
            .iter()
            .flat_map(|r| r.iter().copied())
            .collect();
        e_matrices.insert("V_modelbased".to_string(), vm);
        if let Some(ref dfv) = self.df_vec {
            let active_fe_names: Vec<String> = self
                .fe_names
                .iter()
                .enumerate()
                .filter(|(i, _)| !self.x_omitted.get(*i).copied().unwrap_or(false))
                .map(|(_, s)| s.clone())
                .collect();
            let cnames = if active_fe_names.len() == dfv.len() {
                active_fe_names
            } else {
                self.fe_names.iter().take(dfv.len()).cloned().collect()
            };
            e_matrices.insert(
                "df".to_string(),
                Matrix::from_vec_row(
                    dfv.clone(),
                    vec![String::new(); dfv.len()],
                    cnames,
                ),
            );
        }
        if let Some(ref vkr) = self.v_kr {
            let kf = vkr.len();
            let active_fe_names: Vec<String> = self
                .fe_names
                .iter()
                .enumerate()
                .filter(|(i, _)| !self.x_omitted.get(*i).copied().unwrap_or(false))
                .map(|(_, s)| s.clone())
                .collect();
            let rcnames = if active_fe_names.len() == kf {
                active_fe_names
            } else {
                self.fe_names.iter().take(kf).cloned().collect()
            };
            e_matrices.insert(
                "V_df".to_string(),
                Matrix {
                    rows: kf,
                    cols: kf,
                    data: vkr.iter().flat_map(|r| r.iter().copied()).collect(),
                    row_names: rcnames.clone(),
                    col_names: rcnames,
                    row_eqs: vec![String::new(); kf],
                    col_eqs: vec![String::new(); kf],
                },
            );
        }
        if self.cmd.is_ordinal() || self.family == MeFamily::Ordinal {
            e_matrices.insert(
                "cat".to_string(),
                Matrix::from_vec_row(
                    self.categories.clone(),
                    vec![String::new(); self.categories.len()],
                    (1..=self.categories.len()).map(|i| format!("c{i}")).collect(),
                ),
            );
        }
        for (k, v) in &self.extra_e {
            e_results.insert(k.clone(), v.clone());
        }
    }
}
